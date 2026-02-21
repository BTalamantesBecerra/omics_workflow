#!/usr/bin/env Rscript
# ============================================================
# mixOmics multi-omics integration (Apical + Basal runner)
# - Wraps the original apical working script into run_one()
# - Runs apical, basal, or both, writing into separate run folders
# - Replaces hard-coded SampleType filters with SAMPLE_TYPE
# - Tags outputs via out_file()
# ============================================================

# --------------------------
# 0) USER CONFIG (EDIT ME)
# --------------------------
RUN_WHICH <- c("apical", "basal")   # "apical", "basal", or c("apical","basal")
INSTALL_PACKAGES <- FALSE          # set TRUE only if you need to install deps

SAMPLE_TYPE_MAP <- list(
  apical = list(sample_type = "Apical Wash",  tag = "apical", use_titration = TRUE),
  basal  = list(sample_type = "Basal Medium", tag = "basal",  use_titration = FALSE)
)

base_dir <- "/datasets/work/hb-covid-fda/work/omics_berenice/mixOmics_results"
raw_dir  <- file.path(base_dir, "00_raw")

# One shared run_id so apical+basal runs are paired
run_id <- format(Sys.time(), "run_%Y%m%d_%H%M%S")

# --------------------------
# 0.1) Packages
# --------------------------
if (INSTALL_PACKAGES) {
  dir.create(file.path(Sys.getenv("HOME"), "R", "library"), recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(file.path(Sys.getenv("HOME"), "R", "library"), .libPaths()))

  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }

  # Bioconductor packages
  BiocManager::install(c("mixOmics","clusterProfiler","ReactomePA","org.Hs.eg.db"),
                       ask = FALSE, update = FALSE)

  # CRAN packages
  install.packages(c("readr","dplyr","stringr","tibble","tidyr","ggplot2","cowplot","forcats"),
                   repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(cowplot)
  library(forcats)
  library(mixOmics)
  library(clusterProfiler)
  #library(ReactomePA)
  library(org.Hs.eg.db)
})

# --------------------------
# 0.2) Inputs
# --------------------------
paths <- list(
  titration             = file.path(raw_dir, "titration", "titration.csv"),

  # Proteomics (apical + basal)
  proteome_apical       = file.path(raw_dir, "proteomics", "proteomics_apical_matrix.csv"),
  proteome_meta_apical  = file.path(raw_dir, "proteomics", "proteomics_meta_apical.csv"),
  proteome_basal        = file.path(raw_dir, "proteomics", "proteomics_basal_matrix.csv"),
  proteome_meta_basal   = file.path(raw_dir, "proteomics", "proteomics_meta_basal.csv"),

  lipidomics            = file.path(raw_dir, "lipidomics", "lipids_transposed.csv"),
  metabolomics          = file.path(raw_dir, "metabolomics", "metabolomics_transposed.csv"),

  # transcriptomics folder + flexible filenames (optional)
  transcriptomics_dir   = file.path(raw_dir, "transcriptomics"),
  rna_counts            = "rna_counts.csv",
  rna_metadata          = "rna_sample_meta.csv",
  rna_conditions        = "rna_conditions_map.csv"
)

# --------------------------
# 0.3) Output dir helper
# --------------------------
make_out_dir <- function(tag) {
  out_root <- file.path(base_dir, paste0("02_mixomics_", tag, "_condition_level_runs"))
  out_dir  <- file.path(out_root, run_id)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  message("Outputs (", tag, ") will be written to: ", out_dir)
  out_dir
}

# ============================================================
# 1) Runner for one SampleType (apical OR basal)
# ============================================================
run_one <- function(SAMPLE_TYPE, tag, out_dir, paths, USE_TITRATION = TRUE) {

  # ---- init run-scoped vars (may be unused if titration absent) ----
  virus_baseline <- NA_real_
  resp_thresh    <- NA_real_


  # tagged output helper (keeps names clean + consistent)
  out_file <- function(name) file.path(out_dir, paste0(tag, "_", name))

  # --- choose proteomics inputs for this run ---
  if (identical(tag, "apical")) {
    proteome_path      <- paths$proteome_apical
    proteome_meta_path <- paths$proteome_meta_apical
  } else if (identical(tag, "basal")) {
    proteome_path      <- paths$proteome_basal
    proteome_meta_path <- paths$proteome_meta_basal
  } else {
    stop("Unknown tag: ", tag)
  }

  # --- validate core input files for this run ---
  required <- c(
    titration   = paths$titration,
    proteome    = proteome_path,
    proteome_meta = proteome_meta_path,
    lipidomics  = paths$lipidomics,
    metabolomics = paths$metabolomics
  )
  missing <- names(required)[!vapply(required, file.exists, logical(1))]
  if (length(missing) > 0) {
    stop("Missing core input file(s) for ", tag, ":\n",
         paste(sprintf(" - %s: %s", missing, required[missing]), collapse = "\n"))
  }

  # --- transcriptomics is optional: validate only if folder exists ---
  if (!is.null(paths$transcriptomics_dir) &&
      nzchar(paths$transcriptomics_dir) &&
      dir.exists(paths$transcriptomics_dir)) {

    rna_dir <- paths$transcriptomics_dir
    rna_counts_path <- file.path(rna_dir, paths$rna_counts)
    rna_meta_path   <- file.path(rna_dir, paths$rna_metadata)
    rna_map_path    <- file.path(rna_dir, paths$rna_conditions)

    missing_rna <- c(
      if (!file.exists(rna_counts_path)) paste0("counts: ", rna_counts_path),
      if (!file.exists(rna_meta_path))   paste0("meta:   ", rna_meta_path),
      if (!file.exists(rna_map_path))    paste0("map:    ", rna_map_path)
    )
    missing_rna <- missing_rna[!is.na(missing_rna)]

    if (length(missing_rna) > 0) {
      stop("Transcriptomics folder exists but RNA files are missing:\n",
           paste(" -", missing_rna, collapse = "\n"),
           "\n\nFix by updating paths$rna_counts / paths$rna_metadata / paths$rna_conditions at the top.")
    }

    message("✓ Transcriptomics files detected (", tag, " run):")
    message("  ", rna_counts_path)
    message("  ", rna_meta_path)
    message("  ", rna_map_path)

  } else {
    message("Transcriptomics not provided (", tag, " run) → RNA block will be skipped.")
  }

  # ============================================================
  # ORIGINAL PIPELINE BODY (parameterised)
  # ============================================================

# ---------------------------
# 1) Titration -> condition-level Y (optional)
# ---------------------------
if (USE_TITRATION) {

tit <- readr::read_csv(paths$titration, show_col_types = FALSE)

req_cols <- c("SampleNumber","SampleType","Drug","Concentration","Replicate","Log10_from_sheet","Titre_raw")
missing_cols <- setdiff(req_cols, names(tit))
if (length(missing_cols) > 0) stop("titration.csv missing required columns: ", paste(missing_cols, collapse=", "))

tit_apical <- tit %>%
  dplyr::filter(SampleType == SAMPLE_TYPE) %>%
  dplyr::mutate(
    SampleNumber      = stringr::str_trim(as.character(SampleNumber)),
    Drug              = stringr::str_trim(as.character(Drug)),
    Replicate         = suppressWarnings(as.integer(Replicate)),
    Log10_from_sheet  = suppressWarnings(as.numeric(Log10_from_sheet)),
    Concentration     = suppressWarnings(as.numeric(Concentration))
  )

virus_baseline <- tit_apical %>%
  dplyr::filter(Drug == "None (Virus-Only)") %>%
  dplyr::summarise(virus_log10 = mean(Log10_from_sheet, na.rm = TRUE)) %>%
  dplyr::pull(virus_log10)

if (!is.finite(virus_baseline)) {
  stop(paste0("Could not compute Virus-only baseline log10 from virus-only rows for SampleType=", SAMPLE_TYPE, " (check Log10_from_sheet)."))
}

# Exclude mock + virus-only; requires finite Log10
tit_model <- tit_apical %>%
  dplyr::filter(!Drug %in% c("None (Mock)", "None (Virus-Only)")) %>%
  dplyr::filter(is.finite(Log10_from_sheet)) %>%
  dplyr::mutate(
    log10_reduction = virus_baseline - Log10_from_sheet
  )

# responder threshold
resp_thresh <- 2

tit_condition <- tit_model %>%
  dplyr::mutate(
    Drug          = stringr::str_trim(as.character(Drug)),
    Concentration = suppressWarnings(as.numeric(Concentration)),
    condition_id  = paste(Drug, Concentration, sep = "_")
  ) %>%
  dplyr::group_by(condition_id, Drug, Concentration) %>%
  dplyr::summarise(
    log10_reduction_mean = mean(log10_reduction, na.rm = TRUE),
    log10_reduction_sd   = sd(log10_reduction, na.rm = TRUE),
    n_tit = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    responder = factor(ifelse(log10_reduction_mean >= resp_thresh, "Responder", "NonResponder"),
                       levels = c("NonResponder","Responder"))
  )

write_csv(tit_model,     out_file("titration_sample_level.csv"))
write_csv(tit_condition, out_file("Y_titration_condition_level.csv"))

cat("Titration conditions:", nrow(tit_condition), "\n")
cat("Drugs in tit_condition:\n"); print(sort(unique(tit_condition$Drug)))

# ---------------------------

} else {
  message("No titration data available for this run (", tag, "). Building Y labels from condition_id / Drug only.")
  tit_condition <- tibble::tibble(
    condition_id = character(),
    Drug = character(),
    Concentration = numeric(),
    log10_reduction_mean = numeric(),
    log10_reduction_sd = numeric(),
    n_tit = integer(),
    responder = factor()
  )
}

# 2) Helper: wide lipid/metab CSV -> condition means
#    (Uses Drug + Concentration columns from the file itself; apical only)
# ---------------------------
wide_omics_to_condition_means <- function(path,
                                          keep_sample_type = SAMPLE_TYPE,
                                          meta_cols = c("Metabolomics IDs","Vial position","Sample Number","Sample Name",
                                                        "Sample Type","Drug","Concentration","Replicate"),
                                          sample_pattern = "^\\d{2}-\\d{5}-\\d{4}$") {
  
  x <- readr::read_csv(path, show_col_types = FALSE)
  names(x) <- stringr::str_trim(names(x))
  
  # detect SampleNumber-like column by regex match fraction
  col_scores <- sapply(names(x), function(nm) {
    v <- stringr::str_trim(as.character(x[[nm]]))
    v <- v[!is.na(v) & v != ""]
    if (length(v) == 0) return(0)
    mean(stringr::str_detect(v, sample_pattern))
  })
  sample_col <- names(sort(col_scores, decreasing = TRUE))[1]
  if (is.na(sample_col) || col_scores[[sample_col]] == 0) {
    stop(
      "Could not find SampleNumber-like column in ", basename(path), ".\n",
      "Top column match scores:\n",
      paste(names(sort(col_scores, decreasing = TRUE))[1:min(10, length(col_scores))],
            round(sort(col_scores, decreasing = TRUE)[1:min(10, length(col_scores))], 3),
            sep="=", collapse=", ")
    )
  }
  
  # detect Sample Type column
  type_candidates <- names(x)[stringr::str_detect(names(x), regex("sample\\s*type", ignore_case = TRUE))]
  if (length(type_candidates) == 0) {
    stop("Could not find a 'Sample Type' column in ", basename(path),
         ". Columns include: ", paste(names(x), collapse=", "))
  }
  sample_type_col <- type_candidates[1]
  
  # required columns for condition mapping
  need <- c("Drug", "Concentration")
  miss <- setdiff(need, names(x))
  if (length(miss) > 0) stop(basename(path), " missing columns: ", paste(miss, collapse=", "))
  
  message("Reading ", basename(path), " as condition means using:")
  message("  sample_col = '", sample_col, "' (match=", signif(col_scores[[sample_col]], 3), ")")
  message("  sample_type_col = '", sample_type_col, "'")
  
  x <- x %>%
    dplyr::mutate(
      SampleNumber  = stringr::str_trim(as.character(.data[[sample_col]])),
      SampleType    = stringr::str_trim(as.character(.data[[sample_type_col]])),
      Drug          = stringr::str_trim(as.character(Drug)),
      Concentration = suppressWarnings(as.numeric(Concentration)),
      condition_id  = paste(Drug, Concentration, sep = "_")
    ) %>%
    dplyr::filter(
      stringr::str_detect(SampleNumber, sample_pattern),
      SampleType == keep_sample_type,
      !is.na(Drug), Drug != "",
      is.finite(Concentration)
    )
  
  if (nrow(x) == 0) {
    stop("No rows kept in: ", basename(path),
         "\nLikely Sample Type labels do not match '", keep_sample_type, "'.")
  }
  
  meta_cols_present <- intersect(meta_cols, names(x))
  feature_cols <- setdiff(names(x), c(meta_cols_present, "SampleNumber","SampleType","condition_id"))
  
  x_num <- x %>%
    dplyr::select(condition_id, dplyr::all_of(feature_cols)) %>%
    dplyr::mutate(dplyr::across(-condition_id, ~ suppressWarnings(as.numeric(.x))))
  
  # drop all-NA features
  keep_feat <- feature_cols[colSums(!is.na(as.matrix(x_num[, -1, drop = FALSE]))) > 0]
  x_num <- x_num %>% dplyr::select(condition_id, dplyr::all_of(keep_feat))
  
  X_cond <- x_num %>%
    dplyr::group_by(condition_id) %>%
    dplyr::summarise(dplyr::across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
    tibble::column_to_rownames("condition_id") %>%
    as.matrix()
  
  X_cond
}

# ---------------------------
# 3) Proteomics -> condition means
#    Uses proteomics_meta_apical.csv for Drug + Concentration mapping.
#    Uses HIGH confidence proteins only.
# ---------------------------
proteome_to_condition_means <- function(proteome_matrix_path, proteome_meta_path,
                                        keep_sample_type = SAMPLE_TYPE) {
  
  pm <- readr::read_csv(proteome_meta_path, show_col_types = FALSE)
  names(pm) <- stringr::str_trim(names(pm))
  
  # required columns: Sample Type, proteomics#, Drug, Concentration
  need_pm <- c("Sample Type", "proteomics#", "Drug", "Concentration")
  miss_pm <- setdiff(need_pm, names(pm))
  if (length(miss_pm) > 0) stop("proteomics_meta_apical.csv missing: ", paste(miss_pm, collapse=", "))
  
  pm <- pm %>%
    dplyr::filter(`Sample Type` == keep_sample_type) %>%
    dplyr::mutate(
      proteomics_id = stringr::str_trim(as.character(`proteomics#`)),
      Drug          = stringr::str_trim(as.character(Drug)),
      Concentration = suppressWarnings(as.numeric(Concentration)),
      condition_id  = paste(Drug, Concentration, sep = "_")
    ) %>%
    dplyr::select(proteomics_id, condition_id) %>%
    dplyr::distinct()
  
  if (anyDuplicated(pm$proteomics_id)) {
    stop("Duplicate proteomics# IDs in proteomics metadata (after SampleType filtering).")
  }
  
  pr <- readr::read_csv(proteome_matrix_path, show_col_types = FALSE) %>% as.data.frame(check.names = FALSE)
  
  conf_col <- "Protein FDR Confidence: Combined"
  if (!conf_col %in% names(pr)) stop("Cannot find confidence column: ", conf_col)
  if (!"Accession" %in% names(pr)) stop("Cannot find Accession column in proteomics matrix.")
  
  pr <- pr %>% dplyr::filter(.data[[conf_col]] == "High")
  prot_ids <- stringr::str_trim(as.character(pr$Accession))
  
  abund_cols <- names(pr)[stringr::str_detect(names(pr), "^Abundances \\(Normalized\\): F\\d+")]
  if (length(abund_cols) == 0) stop("No normalized abundance columns detected in proteomics matrix.")
  
  abund <- pr %>% dplyr::select(dplyr::all_of(abund_cols))
  abund[] <- lapply(abund, function(x) suppressWarnings(as.numeric(x)))
  
  prot_mat <- as.matrix(abund)
  rownames(prot_mat) <- prot_ids
  
  # average duplicated protein accessions
  if (any(duplicated(rownames(prot_mat)))) {
    message("Proteomics: duplicated protein accessions → averaging.")
    prot_mat <- rowsum(prot_mat, group = rownames(prot_mat), na.rm = TRUE)
  }
  
  # columns are "Abundances (Normalized): F1: ..." -> extract "F1"
  prot_col_ids <- stringr::str_extract(colnames(prot_mat), "F\\d+")
  colnames(prot_mat) <- prot_col_ids
  
  # keep only columns with metadata mapping
  map_cond <- setNames(pm$condition_id, pm$proteomics_id)
  keep_cols <- intersect(colnames(prot_mat), names(map_cond))
  if (length(keep_cols) == 0) stop("No proteomics F# columns could be mapped to condition_id via metadata.")
  
  prot_mat <- prot_mat[, keep_cols, drop = FALSE]
  cond_ids <- map_cond[colnames(prot_mat)]
  
  # compute condition means across columns (replicates)
  X_cond <- sapply(split(seq_len(ncol(prot_mat)), cond_ids), function(ix) {
    if (length(ix) == 1) prot_mat[, ix]
    else rowMeans(prot_mat[, ix, drop = FALSE], na.rm = TRUE)
  })
  
  X_cond <- t(X_cond)          # condition x protein
  X_cond <- as.matrix(X_cond)
  X_cond
}

# ---------------------------
# 4) Build condition-level X blocks
# ---------------------------
X_lipid_cond <- wide_omics_to_condition_means(paths$lipidomics, keep_sample_type = SAMPLE_TYPE)
X_metab_cond <- wide_omics_to_condition_means(paths$metabolomics, keep_sample_type = SAMPLE_TYPE)
X_prot_cond  <- proteome_to_condition_means(proteome_path, proteome_meta_path, keep_sample_type = SAMPLE_TYPE)

cat("\nCondition counts:\n")
cat("  proteome:",   nrow(X_prot_cond),  "\n")
cat("  metabolome:", nrow(X_metab_cond), "\n")
cat("  lipidome:",   nrow(X_lipid_cond), "\n")

# save stable blocks
write_csv(as.data.frame(X_prot_cond)  %>% tibble::rownames_to_column("condition_id"),
          out_file("X_proteome_condition_level.csv"))
write_csv(as.data.frame(X_metab_cond) %>% tibble::rownames_to_column("condition_id"),
          out_file("X_metabolome_condition_level.csv"))
write_csv(as.data.frame(X_lipid_cond) %>% tibble::rownames_to_column("condition_id"),
          out_file("X_lipidome_condition_level.csv"))

# ---------------------------
# 5) Align condition-level blocks to Y (titration condition table if available)
# ---------------------------
blocks_cond <- list(
  proteome   = X_prot_cond,
  metabolome = X_metab_cond,
  lipidome   = X_lipid_cond
)

if (USE_TITRATION) {

  common_conditions <- Reduce(intersect, c(list(tit_condition$condition_id), lapply(blocks_cond, rownames)))
  common_conditions <- sort(common_conditions)

  cat("\nOverlap with titration (condition_id):\n")
  cat("  common_conditions:", length(common_conditions), "\n")

  if (length(common_conditions) < 5) {
    warning("Very few common conditions. This usually means Drug/Concentration strings differ between titration and omics.")
  }

  # subset and order
  blocks_cond <- lapply(blocks_cond, function(m) m[common_conditions, , drop = FALSE])

  meta_cond <- tit_condition %>%
    dplyr::filter(condition_id %in% common_conditions) %>%
    dplyr::arrange(match(condition_id, common_conditions))

  # outcomes (condition-level)
  Y_cont  <- meta_cond$log10_reduction_mean
  Y_class <- meta_cond$responder
  names(Y_class) <- meta_cond$condition_id

} else {

  # No titration available: align using overlap across omics blocks only
  common_conditions <- Reduce(intersect, lapply(blocks_cond, rownames))
  common_conditions <- sort(common_conditions)

  cat("\nOverlap across omics blocks (condition_id):\n")
  cat("  common_conditions:", length(common_conditions), "\n")

  blocks_cond <- lapply(blocks_cond, function(m) m[common_conditions, , drop = FALSE])

  # Build a minimal condition metadata table from condition_id = "Drug_Concentration"
  meta_cond <- tibble::tibble(
    condition_id = common_conditions,
    Drug = sub("_.*$", "", common_conditions),
    Concentration = suppressWarnings(as.numeric(sub("^.*_", "", common_conditions)))
  )

  # Use Drug as the class label for supervised DIABLO
  meta_cond$responder <- factor(meta_cond$Drug)
  Y_class <- meta_cond$responder
  names(Y_class) <- meta_cond$condition_id

  # No continuous outcome available
  Y_cont <- rep(NA_real_, nrow(meta_cond))
}

# save the final aligned metadata
write_csv(meta_cond, out_file("model_conditions_metadata.csv"))

# ---------------------------
# 6) Filter + impute + scale (condition-level)
# ---------------------------
filter_block <- function(X, max_na_frac = 0.6) {
  keep1 <- colMeans(is.na(X)) <= max_na_frac
  X <- X[, keep1, drop = FALSE]
  
  # median impute
  for (j in seq_len(ncol(X))) {
    v <- X[, j]
    if (anyNA(v)) {
      v[is.na(v)] <- median(v, na.rm = TRUE)
      X[, j] <- v
    }
  }
  
  vvar <- apply(X, 2, var)
  keep2 <- is.finite(vvar) & vvar > 0
  X[, keep2, drop = FALSE]
}

blocks_f <- lapply(blocks_cond, filter_block)
blocks_s <- lapply(blocks_f, scale)

feat_counts <- tibble::tibble(
  block      = names(blocks_s),
  n_samples  = sapply(blocks_s, nrow),
  n_features = sapply(blocks_s, ncol)
)
write_csv(feat_counts, out_file("feature_counts_after_filtering.csv"))
print(feat_counts)

# ---------------------------
# 7) OPTIONAL: DIABLO at condition level (Responder vs NonResponder)
# ---------------------------
# If you ONLY want "backbone lock + export", you can stop here.

design <- matrix(0.1,
                 nrow = length(blocks_s), ncol = length(blocks_s),
                 dimnames = list(names(blocks_s), names(blocks_s)))
diag(design) <- 0

set.seed(1)
fit_diablo <- mixOmics::block.splsda(
  X = blocks_s,
  Y = Y_class,
  ncomp = 2,
  design = design
)

# export selected variables comp1
diablo_sel_comp1 <- dplyr::bind_rows(lapply(names(blocks_s), function(b) {
  tibble::tibble(
    block = b,
    comp  = 1,
    feature = mixOmics::selectVar(fit_diablo, block = b, comp = 1)$name
  )
}))
write_csv(diablo_sel_comp1, out_file("diablo_selected_features_comp1.csv"))

png(out_file("diablo_plotIndiv_condition_level.png"), width = 1200, height = 900, res = 150)
mixOmics::plotIndiv(fit_diablo, legend = TRUE, ind.names = TRUE,
                    title = paste0("DIABLO (condition-level): ", if (USE_TITRATION) "Responder vs NonResponder" else "Drug class", " (", tag, ")"))
dev.off()

png(out_file("diablo_circosPlot_condition_level.png"), width = 1400, height = 1400, res = 150)
mixOmics::circosPlot(fit_diablo, cutoff = 0.6)
dev.off()
# Extra: stricter circos cutoff (easier to interpret)
if (identical(tag, "basal")) {
  png(out_file("diablo_circosPlot_condition_level_cutoff0.85.png"), width = 1400, height = 1400, res = 150)
  mixOmics::circosPlot(fit_diablo, cutoff = 0.85)
  dev.off()
}


sink(out_file("run_summary.txt"))
if (is.finite(virus_baseline)) {
  cat("Virus-only baseline (log10): ", virus_baseline, "
")
} else {
  cat("Virus-only baseline (log10): NA (no titration)
")
}
cat("Responder threshold (log10 reduction): ", resp_thresh, "\n")
cat("Common conditions used: ", length(common_conditions), "\n\n")
print(feat_counts)
sink()

# ============================================================
# Basal/APical host perturbation reports (titration NOT required)
# - Component scores by condition
# - Distance from Mock (condition + per-drug)
# - Block contribution summary (txt)
# ============================================================

# Helper: safe numeric matrix
.safe_mat <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "numeric"
  x
}


# ---- Host-state reports (basal + apical) from DIABLO variates ----
.get_variates_X <- function(fit) {
  if (is.null(fit) || is.null(fit$variates)) return(NULL)
  # Typical DIABLO object: variates$X is a named list of block score matrices
  if (!is.null(fit$variates$X) && is.list(fit$variates$X) && length(fit$variates$X) > 0) {
    Xv <- fit$variates$X
    ok <- vapply(Xv, function(x) is.matrix(x) || is.data.frame(x), logical(1))
    if (all(ok)) {
      vlist <- lapply(Xv, function(x) {
        x <- as.matrix(x)
        storage.mode(x) <- "numeric"
        x
      })
      return(vlist)
    }
  }
  # Some mixOmics versions store blocks directly under variates (no $X wrapper)
  if (is.list(fit$variates) && length(fit$variates) > 0) {
    ok <- vapply(fit$variates, function(x) is.matrix(x) || is.data.frame(x), logical(1))
    if (all(ok)) {
      vlist <- lapply(fit$variates, function(x) {
        x <- as.matrix(x)
        storage.mode(x) <- "numeric"
        x
      })
      return(vlist)
    }
  }
  NULL
}

vlist <- .get_variates_X(fit_diablo)

if (!is.null(vlist)) {

  blocks_v <- names(vlist)

  # ncomp can be scalar or vector; take max
  ncomp_ <- fit_diablo$ncomp
  if (length(ncomp_) > 1) ncomp_ <- max(ncomp_, na.rm = TRUE)
  ncomp_ <- suppressWarnings(as.integer(ncomp_))
  if (!is.finite(ncomp_) || ncomp_ < 1) ncomp_ <- 2L
  comps_use <- seq_len(min(2L, ncomp_))

  # 1) Component scores wide
  scores_wide <- dplyr::bind_rows(lapply(blocks_v, function(b) {
    mat <- vlist[[b]]
    if (ncol(mat) < max(comps_use)) return(NULL)
    out <- data.frame(condition_id = rownames(mat), stringsAsFactors = FALSE)
    for (cc in comps_use) out[[paste0(b, "_comp", cc)]] <- mat[, cc]
    out
  }))

  if (!is.null(scores_wide) && nrow(scores_wide) > 0) {
    scores_wide <- scores_wide %>%
      dplyr::group_by(condition_id) %>%
      dplyr::summarise(dplyr::across(dplyr::everything(), ~ dplyr::first(.x)), .groups = "drop")

    # Add mean across blocks per component (for easy distance calculations)
    for (cc in comps_use) {
      cols_cc <- paste0(blocks_v, "_comp", cc)
      cols_cc <- cols_cc[cols_cc %in% names(scores_wide)]
      if (length(cols_cc) > 0) {
        scores_wide[[paste0("mean_comp", cc)]] <- rowMeans(as.matrix(scores_wide[, cols_cc, drop = FALSE]), na.rm = TRUE)
      }
    }

    # Join metadata if available
    if (exists("meta_cond") && "condition_id" %in% names(meta_cond)) {
      scores_wide <- dplyr::left_join(scores_wide, meta_cond, by = "condition_id")
    }

    readr::write_csv(scores_wide, out_file("component_scores_by_condition.csv"))
    message("✓ Wrote: ", out_file("component_scores_by_condition.csv"))
  } else {
    warning("Could not build component_scores_by_condition.csv (no variates matrices had expected components).")
  }

  # 2) Distance from mock (or centroid fallback)
  if (!is.null(scores_wide) && nrow(scores_wide) > 0) {

    mean_cols <- paste0("mean_comp", comps_use)
    mean_cols <- mean_cols[mean_cols %in% names(scores_wide)]
    if (length(mean_cols) >= 1) {

      # Determine reference point
      ref <- NULL
      ref_label <- "centroid_all"
      if ("Drug" %in% names(scores_wide)) {
        mock_rows <- grepl("mock", as.character(scores_wide$Drug), ignore.case = TRUE)
        if (any(mock_rows, na.rm = TRUE)) {
          ref <- colMeans(as.matrix(scores_wide[mock_rows, mean_cols, drop = FALSE]), na.rm = TRUE)
          ref_label <- "mock_centroid"
        }
      }
      if (is.null(ref)) {
        ref <- colMeans(as.matrix(scores_wide[, mean_cols, drop = FALSE]), na.rm = TRUE)
      }

      # Compute Euclidean distance in mean component space
      dist_vec <- apply(as.matrix(scores_wide[, mean_cols, drop = FALSE]), 1, function(x) {
        sqrt(sum((x - ref)^2, na.rm = TRUE))
      })

      dist_df <- data.frame(
        condition_id = scores_wide$condition_id,
        distance_from_ref = as.numeric(dist_vec),
        ref_type = ref_label,
        stringsAsFactors = FALSE
      )

      # attach minimal metadata
      keep_meta <- intersect(c("Drug","Concentration"), names(scores_wide))
      if (length(keep_meta) > 0) dist_df <- dplyr::left_join(dist_df, scores_wide[, c("condition_id", keep_meta), drop = FALSE], by = "condition_id")

      dist_df <- dist_df %>% dplyr::arrange(dplyr::desc(distance_from_ref))

      readr::write_csv(dist_df, out_file("host_perturbation_ranking.csv"))
      message("✓ Wrote: ", out_file("host_perturbation_ranking.csv"))

      if ("Drug" %in% names(dist_df)) {
        drug_df <- dist_df %>%
          dplyr::group_by(Drug) %>%
          dplyr::summarise(
            mean_distance = mean(distance_from_ref, na.rm = TRUE),
            sd_distance   = sd(distance_from_ref, na.rm = TRUE),
            n_conditions  = dplyr::n(),
            ref_type      = dplyr::first(ref_type),
            .groups = "drop"
          ) %>%
          dplyr::arrange(dplyr::desc(mean_distance))

        readr::write_csv(drug_df, out_file("drug_distance_from_mock.csv"))
        message("✓ Wrote: ", out_file("drug_distance_from_mock.csv"))
      }
    } else {
      warning("No mean_comp columns available; skipping distance-based basal/apical reports.")
    }
  }

  # 3) Block contribution summary (simple, stable)
  if (!is.null(scores_wide) && nrow(scores_wide) > 0) {
    contrib <- data.frame(block = blocks_v, stringsAsFactors = FALSE)
    for (cc in comps_use) {
      cols_cc <- paste0(blocks_v, "_comp", cc)
      cols_cc <- cols_cc[cols_cc %in% names(scores_wide)]
      var_cc <- sapply(seq_along(blocks_v), function(i) {
        col_b <- paste0(blocks_v[i], "_comp", cc)
        if (!col_b %in% names(scores_wide)) return(NA_real_)
        stats::var(scores_wide[[col_b]], na.rm = TRUE)
      })
      contrib[[paste0("var_comp", cc)]] <- var_cc
      tot <- sum(var_cc, na.rm = TRUE)
      if (is.finite(tot) && tot > 0) contrib[[paste0("prop_var_comp", cc)]] <- var_cc / tot
    }

    readr::write_csv(contrib, out_file("block_contribution_summary.csv"))

    txt_path <- out_file("block_contribution_summary.txt")
    con <- file(txt_path, open = "wt")
    writeLines(paste0("Block contribution summary (", tag, ")"), con)
    writeLines(paste0("Components included: ", paste(comps_use, collapse = ", ")), con)
    writeLines("", con)
    utils::capture.output(print(contrib), file = con)
    close(con)
    message("✓ Wrote: ", out_file("block_contribution_summary.txt"))
  }

} else {
  warning("fit_diablo$variates not available in expected format; skipping basal/apical host perturbation reports.")
}

message("DONE")
message("Output directory: ", out_dir)
message("Common conditions used: ", length(common_conditions))
if (is.finite(virus_baseline)) {
  message("Virus-only baseline (log10): ", signif(virus_baseline, 4))
} else {
  message("Virus-only baseline (log10): NA (no titration)")
}


# ============================================================
# DIABLO outputs (condition-level) — saved for BOTH apical + basal
# ============================================================

# 1) Save fit object
saveRDS(fit_diablo, out_file("diablo_fit_condition_level.rds"))

# 2) plotIndiv (comp1/2) already saved above
# 3) circosPlot already saved above

# 4) Loadings plots (all blocks + per-block) + TOP{N} tables/plots
MAX_TOP_N <- 30

# helper to extract top non-zero loadings for a given block+component
get_top_loadings_nonzero <- function(fit, block, comp = 1, max_top_n = 30) {
  L <- fit$loadings$X[[block]]
  if (is.null(L) || ncol(L) < comp) return(NULL)

  v <- L[, comp]
  ok <- is.finite(v) & (abs(v) > 0)
  v_ok <- v[ok]

  if (length(v_ok) == 0) return(NULL)

  top_n <- min(max_top_n, length(v_ok))

  tibble::tibble(
    feature = names(v_ok),
    loading = as.numeric(v_ok),
    abs_loading = abs(as.numeric(v_ok))
  ) %>%
    dplyr::arrange(dplyr::desc(abs_loading)) %>%
    dplyr::slice_head(n = top_n)
}

plot_top_loadings_bar <- function(df_top, title, out_png) {
  if (is.null(df_top) || nrow(df_top) == 0) return(invisible(NULL))
  dfp <- df_top %>% dplyr::mutate(feature = factor(feature, levels = rev(feature)))
  p <- ggplot2::ggplot(dfp, ggplot2::aes(x = loading, y = feature)) +
    ggplot2::geom_col() +
    ggplot2::labs(title = title, x = "Loading", y = NULL) +
    ggplot2::theme_bw(base_size = 14)
  ggplot2::ggsave(out_png, p, width = 14, height = 8, dpi = 200)
}

# Determine how many components exist (some objects store ncomp as a vector)
ncomp_fit <- fit_diablo$ncomp
if (length(ncomp_fit) > 1) ncomp_fit <- max(ncomp_fit, na.rm = TRUE)
ncomp_fit <- as.integer(ncomp_fit)
comps_to_plot <- seq_len(min(2, ncomp_fit))

# --- All-block loadings plots (comp1 + comp2) ---
for (k in comps_to_plot) {
  png(out_file(paste0("diablo_loadings_allblocks_comp", k, ".png")),
      width = 1600, height = 900, res = 150)
  mixOmics::plotLoadings(fit_diablo, comp = k, ndisplay = 25, contrib = "max", method = "mean")
  dev.off()
}

# --- Per-block loadings + TOP{N} outputs (comp1 + comp2) ---
topN_counts <- tibble::tibble()

for (b in names(blocks_s)) {
  for (k in comps_to_plot) {

    # 4a) per-block loadings plot
    png(out_file(paste0("diablo_loadings_", b, "_comp", k, ".png")),
        width = 1600, height = 900, res = 150)
    mixOmics::plotLoadings(fit_diablo, block = b, comp = k, ndisplay = 25, contrib = "max")
    dev.off()

    # 4b) TOP{N} table + plot (N auto = min(MAX_TOP_N, number of non-zero loadings)
    top_tbl <- get_top_loadings_nonzero(fit_diablo, block = b, comp = k, max_top_n = MAX_TOP_N)

    n_avail <- if (is.null(fit_diablo$loadings$X[[b]]) || ncol(fit_diablo$loadings$X[[b]]) < k) {
      0L
    } else {
      vv <- fit_diablo$loadings$X[[b]][, k]
      sum(is.finite(vv) & (abs(vv) > 0))
    }

    n_written <- if (is.null(top_tbl)) 0L else nrow(top_tbl)

    topN_counts <- dplyr::bind_rows(
      topN_counts,
      tibble::tibble(tag = tag, block = b, comp = k, n_nonzero_available = as.integer(n_avail), n_written = as.integer(n_written))
    )

    if (!is.null(top_tbl) && nrow(top_tbl) > 0) {

      readr::write_csv(
        dplyr::mutate(top_tbl, block = b, comp = k),
        out_file(paste0("diablo_top", nrow(top_tbl), "_loadings_", b, "_comp", k, ".csv"))
      )

      plot_top_loadings_bar(
        top_tbl,
        title = paste0("Top ", nrow(top_tbl), " DIABLO loadings — ", b, " (comp ", k, ") [", tag, "]"),
        out_png = out_file(paste0("diablo_top", nrow(top_tbl), "_loadings_", b, "_comp", k, ".png"))
      )
    }
  }
}

# --- Combined TOP table across blocks/components ---
top_all <- dplyr::bind_rows(lapply(names(blocks_s), function(b) {
  dplyr::bind_rows(lapply(comps_to_plot, function(k) {
    tt <- get_top_loadings_nonzero(fit_diablo, block = b, comp = k, max_top_n = MAX_TOP_N)
    if (is.null(tt) || nrow(tt) == 0) return(NULL)
    dplyr::mutate(tt, block = b, comp = k)
  }))
}))

if (!is.null(top_all) && nrow(top_all) > 0) {
  readr::write_csv(top_all, out_file(paste0("diablo_top", MAX_TOP_N, "_loadings_all_blocks_comp1-2.csv")))
}

# --- Summary: how many features were available/written per block/component ---
if (nrow(topN_counts) > 0) {
  # Write a small human-readable txt summary
  txt <- c(
    paste0("Top-N loadings summary [", tag, "]"),
    paste0("MAX_TOP_N = ", MAX_TOP_N),
    "",
    paste(sprintf("%-12s %-10s %-6s %-18s %-10s", "tag", "block", "comp", "n_nonzero_available", "n_written"),
          collapse = "")
  )

  lines <- apply(topN_counts, 1, function(r) {
    sprintf("%-12s %-10s %-6s %-18s %-10s", r[["tag"]], r[["block"]], r[["comp"]], r[["n_nonzero_available"]], r[["n_written"]])
  })

  txt <- c(txt, lines)
  writeLines(txt, con = out_file("diablo_topN_counts.txt"))

  # Also keep CSV for programmatic use
  readr::write_csv(topN_counts, out_file("diablo_topN_counts.csv"))
}

# ---------------------------
# MAPPING STEPS ONWARD
# ---------------------------

# ---------------------------
# Extract selected features per block (comp1 & comp2)
# ---------------------------

extract_selected <- function(fit, block, comp) {
  tibble::tibble(
    block   = block,
    comp    = comp,
    feature = mixOmics::selectVar(fit, block = block, comp = comp)$name
  )
}

selected_features <- dplyr::bind_rows(
  lapply(names(blocks_s), function(b) {
    dplyr::bind_rows(
      extract_selected(fit_diablo, b, 1),
      extract_selected(fit_diablo, b, 2)
    )
  })
)

readr::write_csv(
  selected_features,
  out_file("diablo_selected_features_all_blocks.csv")
)


# ---------------------------
# BULDING BLOCKs
# ---------------------------


prot_feats  <- selected_features %>% dplyr::filter(block == "proteome")
metab_feats <- selected_features %>% dplyr::filter(block == "metabolome")
lipid_feats <- selected_features %>% dplyr::filter(block == "lipidome")


# ---------------------------
# proteome > REactome GO
# ---------------------------

# ============================================================
# PROTEOME → GO BP + Reactome
# Robust extraction:
#   - If DIABLO used keepX/selectVar -> use those
#   - Else -> use TOP loadings (absolute) as "top features"
# ============================================================



# ============================================================
# PROTEOME → GO BP + Reactome
# Robust extraction:
#   - If DIABLO used keepX/selectVar -> use those
#   - Else -> use TOP absolute loadings as "top features"
# ============================================================




suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  #library(ReactomePA)
})

stopifnot(exists("fit_diablo"))
stopifnot(exists("out_dir"))

if (!"proteome" %in% names(fit_diablo$X)) {
  stop("Proteome block not found in fit_diablo$X. Available blocks: ",
       paste(names(fit_diablo$X), collapse = ", "))
}

# ---------------------------
# 1) Extract proteome features
# ---------------------------

get_proteome_features <- function(fit, top_n = 200) {
  ncomp_i <- suppressWarnings(as.integer(fit$ncomp[1]))
  if (!is.finite(ncomp_i) || ncomp_i < 1) ncomp_i <- 1
  
  # ---- Try selectVar first (DIABLO sparse solution)
  feats_sel <- tryCatch({
    lapply(seq_len(ncomp_i), function(k) {
      sv <- mixOmics::selectVar(fit, block = "proteome", comp = k)
      if (is.null(sv) || is.null(sv$name) || length(sv$name) == 0) return(NULL)
      tibble(comp = k, feature = sv$name)
    }) %>% bind_rows()
  }, error = function(e) NULL)
  
  if (!is.null(feats_sel) && nrow(feats_sel) > 0) {
    return(
      feats_sel %>%
        mutate(source = "selectVar") %>%
        distinct(feature, .keep_all = TRUE)
    )
  }
  
  # ---- Fallback: absolute loadings
  if (is.null(fit$loadings$proteome)) {
    stop("No selectVar features AND loadings$proteome missing.")
  }
  
  L <- as.matrix(fit$loadings$proteome)
  if (is.null(colnames(L))) colnames(L) <- paste0("comp", seq_len(ncol(L)))
  
  bind_rows(lapply(seq_len(ncol(L)), function(j) {
    v <- L[, j]
    v <- v[is.finite(v)]
    if (length(v) == 0) return(NULL)
    top <- names(sort(abs(v), decreasing = TRUE))[seq_len(min(top_n, length(v)))]
    tibble(comp = j, feature = top)
  })) %>%
    mutate(source = paste0("top_loadings_top", top_n)) %>%
    distinct(feature, .keep_all = TRUE)
}

prot_feats <- get_proteome_features(fit_diablo, top_n = 200) %>%
  mutate(block = "proteome") %>%
  dplyr::select(block, comp, feature, source)

write_csv(
  prot_feats,
  out_file("proteome_features_for_mapping.csv")
)

prot_ids <- prot_feats$feature %>%
  as.character() %>%
  .[!is.na(.) & . != ""]

cat("Proteome features:", length(prot_ids), "\n")
print(head(prot_ids, 10))

# ---------------------------
# 2) Clean UniProt IDs
# ---------------------------

prot_ids_clean <- prot_ids %>%
  str_trim() %>%
  str_replace("[-\\.]\\d+$", "") %>%  # remove isoform suffix
  unique()

# ---------------------------
# 3) UniProt → Entrez mapping  (FIXED)
# ---------------------------

prot_map <- clusterProfiler::bitr(
  prot_ids_clean,
  fromType = "UNIPROT",   # <<< CORRECT IDENTIFIER
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)

if (nrow(prot_map) == 0) {
  stop(
    "UniProt → Entrez mapping returned 0 rows.\n",
    "Check that feature names are UniProt accessions."
  )
}

write_csv(
  prot_map,
  out_file("proteome_uniprot_to_entrez.csv")
)

entrez_ids <- unique(prot_map$ENTREZID)

# ---------------------------
# 4) GO Biological Process
# ---------------------------

ego_bp <- enrichGO(
  gene          = entrez_ids,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

ego_df <- as.data.frame(ego_bp)
write_csv(ego_df, out_file("proteome_GO_BP.csv"))

# ---------------------------
# 5) Reactome pathways
# ---------------------------
# ---------------------------
# 5) Reactome pathway enrichment
# ---------------------------
# ReactomePA requires reactome.db, which is not available on this HPC system.
# This step is intentionally skipped.
message("Reactome enrichment skipped (reactome.db not available on this system).")







# -------------------------
# METABOLOME
# ---------------------------

write_csv(
  as.data.frame(X_metab_cond) %>% tibble::rownames_to_column("condition_id"),
  out_file("X_metabolome_condition_means.csv")
)

# ============================================================
# Metabolomics 

#============================================================
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

# ---------------------------
# Paths
# ---------------------------
# ---------------------------
# Paths (DO NOT override base_dir/out_dir)
# ---------------------------
# ---------------------------
# Paths (USE GLOBAL out_dir)
# ---------------------------
stopifnot(exists("base_dir"), exists("raw_dir"), exists("out_dir"))

metabo_path <- file.path(raw_dir, "metabolomics", "metabolomics_transposed.csv")
metabo_dir  <- file.path(raw_dir, "metabolomics")

out_map <- out_file("metabolite_feature_to_kegg.csv")

if (!file.exists(metabo_path)) stop("Missing: ", metabo_path)
if (!dir.exists(metabo_dir)) stop("Missing folder: ", metabo_dir)

is_kegg_compound <- function(z) stringr::str_detect(z, "^C\\d{5}$")

message("Metabolomics outputs will be written to:")
message(out_dir)






# ---------------------------
# 1) Read metabolomics matrix to get feature names (compound names)
# ---------------------------
x <- read_csv(metabo_path, show_col_types = FALSE)
names(x) <- str_trim(names(x))

meta_cols <- c("Metabolomics IDs","Vial position","Sample Number","Sample Name",
               "Sample Type","Drug","Concentration","Replicate")
feature_cols <- setdiff(names(x), meta_cols)

if (length(feature_cols) < 10) {
  stop("Detected too few feature columns. Check file layout: ", metabo_path)
}

message("Metabolomics feature columns detected: ", length(feature_cols))
message("Examples: ", paste(head(feature_cols, 12), collapse = ", "))

# ---------------------------
# 2) Look for any annotation file in metabolomics folder
#    that contains KEGG/HMDB and a key column we can join on
# ---------------------------
cand_files <- list.files(metabo_dir, full.names = TRUE, recursive = TRUE)
cand_files <- cand_files[grepl("\\.csv$|\\.tsv$|\\.txt$", cand_files, ignore.case = TRUE)]

if (length(cand_files) == 0) {
  message("No candidate annotation files found in: ", metabo_dir)
}

read_any_table <- function(p) {
  ext <- tolower(tools::file_ext(p))
  if (ext == "csv") return(read_csv(p, show_col_types = FALSE))
  # try tab-delimited fallback
  read_tsv(p, show_col_types = FALSE)
}

score_annotation_file <- function(df) {
  nms <- names(df) %>% str_trim()
  names(df) <- nms
  
  has_kegg <- any(str_detect(nms, regex("kegg", ignore_case = TRUE)))
  has_hmdb <- any(str_detect(nms, regex("hmdb", ignore_case = TRUE)))
  
  # keys we might join on
  has_met_id <- any(str_detect(nms, regex("^metabolomics\\s*ids?$", ignore_case = TRUE)))
  has_name   <- any(str_detect(nms, regex("name|compound", ignore_case = TRUE)))
  
  # score: prefer files that have KEGG and a join key
  score <- 0
  score <- score + ifelse(has_kegg, 10, 0)
  score <- score + ifelse(has_hmdb, 3, 0)
  score <- score + ifelse(has_met_id, 5, 0)
  score <- score + ifelse(has_name, 4, 0)
  
  list(score = score, has_kegg = has_kegg, has_met_id = has_met_id, has_name = has_name, has_hmdb = has_hmdb)
}

best <- NULL

for (p in cand_files) {
  df <- tryCatch(read_any_table(p), error = function(e) NULL)
  if (is.null(df)) next
  s <- score_annotation_file(df)
  if (is.null(best) || s$score > best$score) {
    best <- list(path = p, df = df, meta = s)
  }
}

if (!is.null(best) && best$meta$score >= 10) {
  message("✓ Found a likely annotation file: ", best$path)
  df <- best$df
  names(df) <- str_trim(names(df))
  
  # Identify KEGG column
  kegg_col <- names(df)[str_detect(names(df), regex("kegg", ignore_case = TRUE))][1]
  if (is.na(kegg_col)) stop("Unexpected: scored as KEGG but couldn't detect KEGG column.")
  
  # Identify join key preference:
  # 1) Metabolomics IDs if available in both places
  # 2) Compound/Name column if available
  key_met <- names(df)[str_detect(names(df), regex("^metabolomics\\s*ids?$", ignore_case = TRUE))][1]
  key_name <- names(df)[str_detect(names(df), regex("name|compound", ignore_case = TRUE))][1]
  
  # Build mapping
  if (!is.na(key_name)) {
    message("Using annotation join key (name/compound): ", key_name)
    
    map <- df %>%
      transmute(
        feature = str_trim(as.character(.data[[key_name]])),
        KEGG    = str_trim(as.character(.data[[kegg_col]]))
      ) %>%
      mutate(
        KEGG = str_extract(KEGG, "C\\d{5}")
      ) %>%
      filter(!is.na(feature), feature != "", !is.na(KEGG), is_kegg_compound(KEGG)) %>%
      distinct(feature, .keep_all = TRUE)
    
  } else if (!is.na(key_met) && "Metabolomics IDs" %in% meta_cols) {
    message("Using annotation join key (Metabolomics IDs): ", key_met)
    # NOTE: This requires feature_cols to be Metabolomics IDs, but in your file they are names.
    # We'll still write what we can, but likely you'll need name-based mapping.
    map <- df %>%
      transmute(
        feature = str_trim(as.character(.data[[key_met]])),
        KEGG    = str_trim(as.character(.data[[kegg_col]]))
      ) %>%
      mutate(KEGG = str_extract(KEGG, "C\\d{5}")) %>%
      filter(!is.na(feature), feature != "", !is.na(KEGG), is_kegg_compound(KEGG)) %>%
      distinct(feature, .keep_all = TRUE)
  } else {
    stop(
      "Found a KEGG column in: ", best$path, "\n",
      "But could not find a join key (compound/name or metabolomics id) to link features.\n",
      "Columns in that file: ", paste(names(df), collapse = ", ")
    )
  }
  
  # Coverage report relative to your feature columns
  covered <- intersect(feature_cols, map$feature)
  message("Mapping coverage vs metabolomics features: ", length(covered), " / ", length(feature_cols))
  
  write_csv(map, out_map)
  message("✓ Wrote: ", out_map)
  quit(save = "no")
}

# ---------------------------
# 3) No annotation found → write TEMPLATE mapping and stop
# ---------------------------
message(
  "No KEGG mapping source was found in ", metabo_dir, ".\n",
  "Your metabolomics feature names are compound names, so you must supply a mapping.\n",
  "I will now write a TEMPLATE file for you to fill with KEGG IDs (Cxxxxx)."
)


dir.create(dirname(out_map), recursive = TRUE, showWarnings = FALSE)

template <- tibble::tibble(
  feature = feature_cols,
  KEGG    = NA_character_
)

readr::write_csv(template, out_map)
message("✓ Wrote template mapping file: ", out_map)

warning("Skipping KEGG enrichment: mapping not available yet.")

message(
  "Next step:\n",
  "  1) Open ", out_map, "\n",
  "  2) Fill KEGG column with Cxxxxx IDs\n",
  "  3) Rerun your KEGG enrichment script"
)





suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

stopifnot(exists("paths"))
stopifnot(exists("out_dir"))
stopifnot(file.exists(paths$metabolomics))

# ------------------------------------------------------------
# 0) Choose which matrix you want to map:
#    - condition-level (preferred): X_metab_cond
#    - sample-level: X_metab
# ------------------------------------------------------------
# Set THIS to the object you want to map:
X <- if (exists("X_metab_cond")) X_metab_cond else X_metab

if (is.null(X) || !is.matrix(X)) {
  stop("Could not find a metabolomics matrix to map. Expected X_metab_cond or X_metab as a matrix.")
}

message("Using metabolomics matrix with dim: ", nrow(X), " x ", ncol(X))

# ------------------------------------------------------------
# 1) Read metabolomics table to get metadata (Drug/Conc) for ranking per drug
# ------------------------------------------------------------
xraw <- readr::read_csv(paths$metabolomics, show_col_types = FALSE)
names(xraw) <- stringr::str_trim(names(xraw))

need_meta <- c("Sample Number", "Sample Type", "Drug", "Concentration", "Replicate")
miss_meta <- setdiff(need_meta, names(xraw))
if (length(miss_meta) > 0) {
  stop("metabolomics_transposed.csv missing metadata columns: ", paste(miss_meta, collapse = ", "))
}

meta <- xraw %>%
  dplyr::filter(`Sample Type` == SAMPLE_TYPE) %>%
  dplyr::mutate(
    SampleNumber  = str_trim(as.character(`Sample Number`)),
    Drug          = str_trim(as.character(Drug)),
    Concentration = suppressWarnings(as.numeric(Concentration)),
    condition_id  = paste(Drug, Concentration, sep = "_")
  ) %>%
  dplyr::select(SampleNumber, Drug, Concentration, condition_id) %>%
  dplyr::distinct()

# Decide whether X is condition-level or sample-level by matching rownames
rn <- rownames(X)
if (is.null(rn)) stop("X has no rownames; cannot align to metadata.")

is_condition_level <- all(str_detect(rn, "_")) && any(rn %in% meta$condition_id)
is_sample_level    <- any(rn %in% meta$SampleNumber)

if (!is_condition_level && !is_sample_level) {
  stop(
    "Could not align rownames(X) to either SampleNumber or condition_id.\n",
    "Examples of rownames(X): ", paste(head(rn, 5), collapse=", "), "\n",
    "Examples of SampleNumber: ", paste(head(meta$SampleNumber, 5), collapse=", "), "\n",
    "Examples of condition_id: ", paste(head(meta$condition_id, 5), collapse=", ")
  )
}

if (is_condition_level) {
  meta_X <- meta %>% dplyr::distinct(condition_id, Drug, Concentration)
  # ensure rows exist
  meta_X <- meta_X %>% dplyr::filter(condition_id %in% rn)
  X_use <- X[meta_X$condition_id, , drop = FALSE]
  meta_X <- meta_X %>% dplyr::mutate(RowID = condition_id)
  row_id_col <- "condition_id"
  message("Detected CONDITION-level matrix (rows are condition_id).")
} else {
  meta_X <- meta %>% dplyr::filter(SampleNumber %in% rn)
  X_use <- X[meta_X$SampleNumber, , drop = FALSE]
  meta_X <- meta_X %>% dplyr::mutate(RowID = SampleNumber)
  row_id_col <- "SampleNumber"
  message("Detected SAMPLE-level matrix (rows are SampleNumber).")
}

# ------------------------------------------------------------
# 2) Build a shortlist of metabolites to map
#    Strategy: pick top N per drug by variance across concentrations,
#    or simply by overall variance if you don't want drug-specific.
# ------------------------------------------------------------

# Helper: safe variance
safe_var <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 2) return(NA_real_)
  var(v)
}

# Parameters: adjust as you like
top_per_drug <- 80     # how many metabolites per drug to map
min_drug_rows <- 3     # need at least 3 rows per drug to compute something stable

feat_names <- colnames(X_use)

# rank features per drug by variance within that drug's rows


ranked <- meta_X %>%
  dplyr::group_by(Drug) %>%
  dplyr::filter(dplyr::n() >= min_drug_rows) %>%
  dplyr::group_modify(function(df, key) {
    X_sub <- X_use[df$RowID, , drop = FALSE]
    
    # log1p to dampen abundance dominance
    X_sub <- log1p(X_sub)
    
    vv <- apply(X_sub, 2, safe_var)
    
    tibble::tibble(feature = feat_names, score = vv) %>%
      dplyr::filter(is.finite(score)) %>%
      dplyr::arrange(dplyr::desc(score)) %>%
      dplyr::slice_head(n = top_per_drug)
  }) %>%
  dplyr::ungroup()




if (nrow(ranked) == 0) {
  # fallback: overall variance
  message("Drug-wise ranking produced 0 rows; falling back to overall variance.")
  vv <- apply(X_use, 2, safe_var)
  ranked <- tibble(
    Drug = "ALL",
    feature = feat_names,
    score = vv
  ) %>%
    dplyr::filter(is.finite(score)) %>%
    dplyr::arrange(desc(score)) %>%
    dplyr::slice_head(n = min(250, length(feat_names)))
}

# Final shortlist
shortlist <- ranked %>%
  dplyr::arrange(Drug, desc(score)) %>%
  dplyr::distinct(feature, .keep_all = TRUE)

message("Shortlist size (unique metabolites): ", nrow(shortlist))

# Save the shortlist (so you know WHAT you're mapping and why)
readr::write_csv(shortlist, out_file("metabolites_shortlist_for_mapping.csv"))

# ------------------------------------------------------------
# 3) Write KEGG mapping template FOR SHORTLIST ONLY
# ------------------------------------------------------------
map_path <- out_file("metabolite_feature_to_kegg.csv")

map_template <- shortlist %>%
  dplyr::transmute(
    feature = as.character(feature),
    KEGG    = ""  # fill with Cxxxxx
  )

readr::write_csv(map_template, map_path)

message("✓ Wrote mapping template: ", map_path)
message("Next: fill the KEGG column with IDs like C00031 (leave blank if unknown).")

features_for_mapping <- ranked %>%
  dplyr::distinct(feature) %>%
  dplyr::arrange(feature)

readr::write_csv(
  features_for_mapping,
  out_file("metabolome_features_for_mapping.csv")
)


feature_support <- ranked %>%
  dplyr::count(feature, name = "n_drugs") %>%
  dplyr::arrange(dplyr::desc(n_drugs), feature)

readr::write_csv(
  feature_support,
  out_file("metabolome_feature_support_across_drugs.csv")
)












# ---------------------------
# Lipidome 
# ---------------------------

# ============================================================
# LIPIDOME: class extraction + enrichment summary
# and (optional) GO activity per condition from proteome
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(mixOmics)
  library(tidyr)
})

stopifnot(exists("fit_diablo"))
stopifnot(exists("out_dir"))

# ---------------------------
# Helper: robust feature extraction from DIABLO for a given block
# ---------------------------
get_block_features <- function(fit, block, top_n = 200) {
  # 1) try selectVar (works when keepX was used)
  ncomp_i <- suppressWarnings(as.integer(fit$ncomp[1]))
  if (!is.finite(ncomp_i) || ncomp_i < 1) ncomp_i <- 1
  
  feats_sel <- tryCatch({
    bind_rows(lapply(seq_len(ncomp_i), function(k) {
      sv <- mixOmics::selectVar(fit, block = block, comp = k)
      if (is.null(sv) || is.null(sv$name) || length(sv$name) == 0) return(NULL)
      tibble(block = block, comp = k, feature = sv$name, source = "selectVar")
    }))
  }, error = function(e) NULL)
  
  if (!is.null(feats_sel) && nrow(feats_sel) > 0) {
    return(feats_sel %>% distinct(feature, .keep_all = TRUE))
  }
  
  # 2) fallback: top absolute loadings
  if (is.null(fit$loadings) || is.null(fit$loadings[[block]])) {
    stop("No selectVar features AND no loadings for block: ", block)
  }
  L <- fit$loadings[[block]]
  if (is.null(dim(L))) {
    L <- as.matrix(L)
    colnames(L) <- "comp1"
  }
  
  feats_load <- bind_rows(lapply(seq_len(ncol(L)), function(j) {
    v <- L[, j]
    v <- v[is.finite(v)]
    if (length(v) == 0) return(NULL)
    ord <- order(abs(v), decreasing = TRUE)
    take <- head(names(v)[ord], top_n)
    tibble(block = block, comp = j, feature = take, source = paste0("top_loadings_top", top_n))
  }))
  
  feats_load %>% distinct(feature, .keep_all = TRUE)
}

# ---------------------------
# Lipidome: extract features + assign lipid class
# ---------------------------
lipid_block_name <- if ("lipidome" %in% names(fit_diablo$X)) "lipidome" else
  if ("lipidomics" %in% names(fit_diablo$X)) "lipidomics" else
    "lipidome"

if (!lipid_block_name %in% names(fit_diablo$X)) {
  stop("Cannot find lipid block in fit_diablo$X. Available blocks: ",
       paste(names(fit_diablo$X), collapse = ", "))
}

lipid_feats <- get_block_features(fit_diablo, block = lipid_block_name, top_n = 200) %>%
  mutate(
    feature = str_trim(as.character(feature)),
    # More robust lipid class extraction:
    # - captures things like "Cer_NS(d18:1/18:0)" -> "Cer"
    # - captures "PC aa C34:1" -> "PC"
    lipid_class = case_when(
      str_detect(feature, "^[A-Za-z]{1,6}") ~ str_extract(feature, "^[A-Za-z]{1,6}"),
      TRUE ~ NA_character_
    )
  )

readr::write_csv(lipid_feats, out_file("lipidome_selected_features_for_mapping.csv"))

lipid_class_counts <- lipid_feats %>%
  dplyr::filter(!is.na(lipid_class), lipid_class != "") %>%
  dplyr::count(lipid_class, name = "n_features", sort = TRUE)

readr::write_csv(
  lipid_class_counts,
  out_file("lipidome_class_enrichment.csv")
)



message("✓ Lipidome mapping outputs written:")
message("  - lipidome_selected_features_for_mapping.csv")
message("  - lipidome_class_enrichment.csv")

# ============================================================
# OPTIONAL: Link GO terms back to drugs via "pathway activity"
# Requirements:
#   - ego_bp exists (from your proteome GO enrichment script)
#   - X_prot_cond exists as condition_id x UniProt (or proteins)
#   - meta_cond exists with condition_id, Drug, Concentration
# ============================================================

if (exists("ego_bp") && exists("X_prot_cond") && exists("meta_cond")) {
  
  if (is.null(ego_bp) || nrow(as.data.frame(ego_bp)) == 0) {
    warning("ego_bp exists but has 0 enriched GO terms. Skipping GO activity scoring.")
  } else {
    
    # GO -> gene mapping from enrichGO result
    go2gene <- ego_bp@result %>%
      dplyr::select(ID, geneID) %>%
      tidyr::separate_rows(geneID, sep = "/") %>%
      dplyr::mutate(geneID = str_trim(geneID)) %>%
      dplyr::filter(!is.na(geneID), geneID != "")
    
    # Sanity: align condition ordering
    meta_cond2 <- meta_cond %>% distinct(condition_id, .keep_all = TRUE)
    common_cond <- intersect(rownames(X_prot_cond), meta_cond2$condition_id)
    if (length(common_cond) < 5) {
      warning("Too few common conditions between X_prot_cond and meta_cond (n=", length(common_cond), "). Skipping GO activity scoring.")
    } else {
      
      Xp <- X_prot_cond[common_cond, , drop = FALSE]
      meta_cond2 <- meta_cond2 %>% filter(condition_id %in% common_cond) %>%
        arrange(match(condition_id, common_cond))
      
      # pathway activity per condition (mean of member genes/proteins)
      go_ids <- unique(go2gene$ID)
      
      go_scores_list <- lapply(go_ids, function(go) {
        genes <- unique(go2gene$geneID[go2gene$ID == go])
        genes <- intersect(genes, colnames(Xp))
        if (length(genes) < 3) return(NULL)
        stats::setNames(list(rowMeans(Xp[, genes, drop = FALSE], na.rm = TRUE)), go)
      })
      
      go_scores_list <- go_scores_list[!vapply(go_scores_list, is.null, logical(1))]
      if (length(go_scores_list) == 0) {
        warning("No GO terms had >=3 overlapping proteins in X_prot_cond. Skipping GO activity scoring.")
      } else {
        go_scores <- do.call(cbind, lapply(go_scores_list, function(x) x[[1]]))
        colnames(go_scores) <- names(go_scores_list)
        rownames(go_scores) <- common_cond
        
        go_scores_df <- as.data.frame(go_scores) %>%
          tibble::rownames_to_column("condition_id") %>%
          left_join(meta_cond2 %>% select(condition_id, Drug, Concentration, responder, log10_reduction_mean),
                    by = "condition_id")
        
        readr::write_csv(go_scores_df, out_file("proteome_GO_pathway_activity_by_condition.csv"))
        message("✓ Wrote: proteome_GO_pathway_activity_by_condition.csv")
      }
    }
  }
} else {
  message("Note: GO activity section skipped (need ego_bp + X_prot_cond + meta_cond).")
}


# ============================================================
# LIPIDOME → Class mapping + summaries
# Works with your "lipidome selected features for mapping" file
# Optionally computes class activity per condition if X_lipids_cond exists
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(tibble)
})

stopifnot(exists("out_dir"))

# ---- 0) Load selected features ----
# Option A: you already have lipid_feats in memory
# Option B: read from file (recommended for stability)
lipid_sel_path <- out_file("lipidome_features_for_mapping.csv")  # change if your filename differs

if (exists("lipid_feats")) {
  lipid_feats <- lipid_feats
} else if (file.exists(lipid_sel_path)) {
  lipid_feats <- readr::read_csv(lipid_sel_path, show_col_types = FALSE)
} else {
  stop("Could not find lipid_feats in memory and file not found: ", lipid_sel_path)
}

# Standardise expected columns
# Your file looks like: block, comp, feature, source, lipid_class (maybe)
names(lipid_feats) <- str_trim(names(lipid_feats))

if (!"feature" %in% names(lipid_feats)) {
  stop("No 'feature' column found. Columns are: ", paste(names(lipid_feats), collapse = ", "))
}

# ---- 1) Determine lipid_class ----
# Prefer an existing class column if it exists, otherwise parse from feature.
class_col <- intersect(names(lipid_feats),
                       c("lipid_class", "class", "Class", "LipidClass", "lipidClass"))[1]

lipid_classes <- lipid_feats %>%
  dplyr::mutate(
    feature = str_trim(as.character(feature)),
    lipid_class = dplyr::case_when(
      !is.na(class_col) ~ str_trim(as.character(.data[[class_col]])),
      TRUE ~ str_extract(feature, "^[A-Za-z]+(?:[A-Za-z]+)?")  # e.g. Cer, EtherPE, LPC, TG, etc.
    ),
    # optional cleanups for your dataset:
    lipid_class = str_replace(lipid_class, "^EtherP$", "EtherPE"), # your example had EtherP
    lipid_class = str_replace(lipid_class, "^EtherPE$", "EtherPE")
  ) %>%
  dplyr::filter(!is.na(feature), feature != "")

# Save the cleaned selected features
readr::write_csv(lipid_classes, out_file("lipidome_selected_features_with_class.csv"))

# ---- 2) Class enrichment/counts ----
lipid_class_counts <- lipid_classes %>%
  dplyr::filter(!is.na(lipid_class), lipid_class != "") %>%
  dplyr::count(lipid_class, name = "n_features", sort = TRUE)

readr::write_csv(lipid_class_counts, out_file("lipidome_class_enrichment.csv"))

# ---- 3) Optional: class counts per component (useful sanity check) ----
if ("comp" %in% names(lipid_classes)) {
  lipid_class_by_comp <- lipid_classes %>%
    dplyr::filter(!is.na(lipid_class), lipid_class != "") %>%
    dplyr::count(comp, lipid_class, name = "n_features", sort = TRUE)
  
  readr::write_csv(lipid_class_by_comp, out_file("lipidome_class_by_component_counts.csv"))
}

# ---- 4) Optional: class activity per condition (recommended) ----
# Requires:
#   X_lipids_cond: condition_id x lipid_features matrix/data.frame
#   meta_cond: condition_id, Drug, Concentration, responder, log10_reduction_mean, ...
if (exists("X_lipids_cond") && exists("meta_cond")) {
  X <- as.matrix(X_lipids_cond)
  
  # align rows
  meta2 <- meta_cond %>%
    dplyr::filter(condition_id %in% rownames(X)) %>%
    dplyr::arrange(match(condition_id, rownames(X)))
  
  X <- X[meta2$condition_id, , drop = FALSE]
  
  # class -> features present in X
  class_to_feats <- lipid_classes %>%
    dplyr::filter(!is.na(lipid_class), lipid_class != "") %>%
    dplyr::distinct(lipid_class, feature) %>%
    dplyr::mutate(in_matrix = feature %in% colnames(X)) %>%
    dplyr::filter(in_matrix) %>%
    dplyr::group_by(lipid_class) %>%
    dplyr::summarise(features = list(feature), n = dplyr::n(), .groups = "drop")
  
  # compute mean activity per class (mean of z-scored features is best, but raw mean works too)
  # If your X_lipids_cond is already scaled, great. If not, consider scaling first.
  class_activity <- lapply(seq_len(nrow(class_to_feats)), function(i) {
    cls <- class_to_feats$lipid_class[i]
    feats <- class_to_feats$features[[i]]
    vals <- rowMeans(X[, feats, drop = FALSE], na.rm = TRUE)
    tibble::tibble(condition_id = rownames(X), lipid_class = cls, activity = vals)
  }) %>% bind_rows()
  
  class_activity <- class_activity %>%
    dplyr::left_join(meta2, by = "condition_id")
  
  readr::write_csv(class_activity, out_file("lipidome_class_activity_by_condition.csv"))
  readr::write_csv(class_to_feats %>% dplyr::select(lipid_class, n),
                   out_file("lipidome_class_feature_coverage.csv"))
  
  message("✓ Wrote lipidome_class_activity_by_condition.csv (condition-level class scores)")
} else {
  message("Note: X_lipids_cond and/or meta_cond not found; skipping class activity per condition.")
}

message("✓ Lipidome class mapping outputs written to: ", out_dir)




###########################################
###########################################
###########################################
###########################################
###########################################
###########################################
###########################################
###########################################
#CREATE META COND

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
})

if (USE_TITRATION) {
  stopifnot(exists("tit_model"), exists("resp_thresh"), exists("out_dir"))

  meta_cond <- tit_model %>%
    dplyr::mutate(
      Drug = stringr::str_trim(as.character(Drug)),
      Concentration = suppressWarnings(as.numeric(Concentration)),
      condition_id = paste(Drug, Concentration, sep = "_")
    ) %>%
    dplyr::group_by(condition_id, Drug, Concentration) %>%
    dplyr::summarise(
      log10_reduction_mean = mean(log10_reduction, na.rm = TRUE),
      log10_reduction_sd   = sd(log10_reduction, na.rm = TRUE),
      n_tit = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      responder = factor(ifelse(log10_reduction_mean >= resp_thresh, "Responder", "NonResponder"),
                         levels = c("NonResponder", "Responder"))
    ) %>%
    dplyr::arrange(Drug, Concentration)

  readr::write_csv(meta_cond, out_file("meta_condition_level.csv"))
} else {
  if (!exists("meta_cond")) stop("meta_cond not found for non-titration run (", tag, ").")
  # meta_cond is built earlier from condition_id / Drug only; still write it for consistency
  readr::write_csv(meta_cond, out_file("meta_condition_level.csv"))
}



#CREATE LIPIDS COND
# CREATE LIPIDS COND
# Use global paths — do NOT overwrite them
stopifnot(exists("base_dir"), exists("raw_dir"), exists("out_dir"))

paths_lipid <- list(
  lipidomics = file.path(raw_dir, "lipidomics", "lipids_transposed.csv")
)

stopifnot(file.exists(paths_lipid$lipidomics))

message("Lipid outputs will be written to: ", out_dir)





paths_lipid <- list(
  lipidomics = file.path(raw_dir, "lipidomics", "lipids_transposed.csv")
)

stopifnot(file.exists(paths_lipid$lipidomics))


#########################################
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

stopifnot(exists("paths"), !is.null(paths_lipid$lipidomics), file.exists(paths_lipid$lipidomics))
#stopifnot(exists("lip_meta"))

# ---- read lipidomics table ----
x_lip <- readr::read_csv(paths_lipid$lipidomics, show_col_types = FALSE)
names(x_lip) <- stringr::str_trim(names(x_lip))

# ---- find Sample Number + Sample Type columns robustly ----
sample_col_candidates <- names(x_lip)[stringr::str_detect(names(x_lip),
                                                          stringr::regex("^sample\\s*number$|sample\\s*no\\.?|sample\\s*id", ignore_case = TRUE)
)]
type_col_candidates <- names(x_lip)[stringr::str_detect(names(x_lip),
                                                        stringr::regex("sample\\s*type", ignore_case = TRUE)
)]

if (length(sample_col_candidates) == 0) stop("Could not find a Sample Number column in lipidomics file.")
if (length(type_col_candidates) == 0)   stop("Could not find a Sample Type column in lipidomics file.")

sample_col <- sample_col_candidates[1]
type_col   <- type_col_candidates[1]

# ---- keep only requested sample-type rows ----
x_lip_ap <- x_lip %>%
  dplyr::mutate(
    .sample_id   = stringr::str_trim(as.character(.data[[sample_col]])),
    .sample_type = stringr::str_trim(as.character(.data[[type_col]]))
  ) %>%
  dplyr::filter(!is.na(.sample_id), .sample_id != "", .sample_type == SAMPLE_TYPE)

if (nrow(x_lip_ap) == 0) stop("No rows found in lipidomics file for SampleType=", SAMPLE_TYPE, ".")

# ---- build lip_meta from lipidomics file (no separate metadata input needed) ----
need_cols <- c("Drug", "Concentration")
missing_cols <- setdiff(need_cols, names(x_lip_ap))
if (length(missing_cols) > 0) {
  stop("lipids_transposed.csv is missing required columns: ",
       paste(missing_cols, collapse = ", "),
       "\nI need Drug and Concentration columns to build lip_meta.")
}


lip_meta <- x_lip_ap %>%
  dplyr::transmute(
    SampleNumber  = .sample_id,
    SampleType    = .sample_type,
    Drug          = stringr::str_trim(as.character(.data[["Drug"]])),
    Concentration = suppressWarnings(as.numeric(.data[["Concentration"]])),
    Replicate     = if ("Replicate" %in% names(.))
      stringr::str_trim(as.character(.data[["Replicate"]]))
    else NA_character_
  ) %>%
  dplyr::filter(!is.na(SampleNumber), SampleNumber != "") %>%
  dplyr::distinct(SampleNumber, .keep_all = TRUE)




message("✓ Built lip_meta from lipidomics file: ", nrow(lip_meta), " samples")


# ---- define metadata cols to exclude from features ----
meta_cols <- c("Metabolomics IDs","Lipidomics IDs","Vial position","Sample Number","Sample Name",
               "Sample Type","Drug","Concentration","Replicate", sample_col, type_col,
               ".sample_id",".sample_type")
meta_cols_present <- intersect(meta_cols, names(x_lip_ap))

feature_cols <- setdiff(names(x_lip_ap), meta_cols_present)
if (length(feature_cols) == 0) stop("No lipid feature columns detected after removing metadata columns.")

# ---- numeric conversion (mask-proof) ----
x_num <- x_lip_ap %>%
  dplyr::select(.sample_id, dplyr::all_of(feature_cols)) %>%
  dplyr::mutate(dplyr::across(-.sample_id, ~ suppressWarnings(as.numeric(.x))))

# drop all-NA features
keep_feat <- feature_cols[colSums(!is.na(as.matrix(x_num[, -1, drop = FALSE]))) > 0]
x_num <- x_num %>% dplyr::select(.sample_id, dplyr::all_of(keep_feat))

# average duplicate SampleNumbers (if any)
if (any(duplicated(x_num$.sample_id))) {
  message("Duplicate SampleNumber detected in lipidomics → averaging duplicates (Apical only).")
  x_num <- x_num %>%
    dplyr::group_by(.sample_id) %>%
    dplyr::summarise(dplyr::across(dplyr::everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
}

# ---- make matrix ----
X_lipids <- x_num %>%
  tibble::column_to_rownames(".sample_id") %>%
  as.matrix()

message("Built X_lipids: ", nrow(X_lipids), " samples x ", ncol(X_lipids), " lipid features")
message("Overlap X_lipids rownames ∩ lip_meta$SampleNumber: ",
        length(intersect(rownames(X_lipids), lip_meta$SampleNumber)))




# ---------------------------
# Condition Class Activity
# ---------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
})

stopifnot(exists("X_lipids"), exists("lip_meta"), exists("out_dir"))
stopifnot(all(rownames(X_lipids) %in% lip_meta$SampleNumber))

# ---------------------------
# 1) Convert lipidome (sample-level) -> condition means
#    condition_id = Drug_Concentration
# ---------------------------

lip_meta2 <- lip_meta %>%
  dplyr::mutate(
    Drug          = stringr::str_trim(as.character(Drug)),
    Concentration = suppressWarnings(as.numeric(Concentration)),
    condition_id  = paste(Drug, Concentration, sep = "_")
  ) %>%
  dplyr::filter(SampleNumber %in% rownames(X_lipids)) %>%
  dplyr::distinct(SampleNumber, .keep_all = TRUE) %>%
  dplyr::arrange(match(SampleNumber, rownames(X_lipids)))

# align X to meta
X_lip_use <- X_lipids[lip_meta2$SampleNumber, , drop = FALSE]

idx <- split(seq_len(nrow(X_lip_use)), lip_meta2$condition_id)

X_lipids_cond <- do.call(
  rbind,
  lapply(names(idx), function(cid) {
    colMeans(X_lip_use[idx[[cid]], , drop = FALSE], na.rm = TRUE)
  })
) %>% as.matrix()

rownames(X_lipids_cond) <- names(idx)

# condition-level metadata for lipids
meta_lip_cond <- lip_meta2 %>%
  dplyr::mutate(condition_id = paste(Drug, Concentration, sep = "_")) %>%
  dplyr::group_by(condition_id, Drug, Concentration) %>%
  dplyr::summarise(
    n_samples_lipid = dplyr::n(),
    SampleNumbers   = paste(sort(unique(SampleNumber)), collapse = ";"),
    .groups = "drop"
  ) %>%
  dplyr::arrange(match(condition_id, rownames(X_lipids_cond)))

# write stable outputs
readr::write_csv(
  tibble::tibble(condition_id = rownames(X_lipids_cond)) %>%
    dplyr::bind_cols(as.data.frame(X_lipids_cond)),
  out_file("X_lipidome_condition_means.csv")
)
readr::write_csv(meta_lip_cond, out_file("lipidome_condition_metadata.csv"))

message("✓ Built X_lipids_cond: ", nrow(X_lipids_cond), " conditions x ", ncol(X_lipids_cond), " lipids")
message("✓ Wrote: X_lipidome_condition_means.csv + lipidome_condition_metadata.csv")

# ---------------------------
# 2) Lipid class extraction (from feature names)
#    Uses your convention: first token / leading letters
# ---------------------------

lipid_features <- tibble::tibble(feature = colnames(X_lipids_cond)) %>%
  dplyr::mutate(
    lipid_class = stringr::str_extract(feature, "^[A-Za-z]+"),
    lipid_class = dplyr::if_else(is.na(lipid_class) | lipid_class == "", "UNKNOWN", lipid_class)
  )

readr::write_csv(lipid_features, out_file("lipidome_feature_classes.csv"))

lipid_class_counts <- lipid_features %>%
  dplyr::count(lipid_class, sort = TRUE) %>%
  dplyr::rename(n_features = n)

readr::write_csv(lipid_class_counts, out_file("lipidome_class_counts.csv"))

message("✓ Wrote: lipidome_feature_classes.csv + lipidome_class_counts.csv")

# ---------------------------
# 3) Class activity per condition (mean z-score within class)
#    (Useful for "shared lipid classes across drugs/conditions")
# ---------------------------

# scale across conditions so classes are comparable
X_scaled <- scale(X_lipids_cond)

classes <- split(lipid_features$feature, lipid_features$lipid_class)

class_scores <- sapply(names(classes), function(cls) {
  feats <- classes[[cls]]
  feats <- intersect(feats, colnames(X_scaled))
  if (length(feats) == 0) return(rep(NA_real_, nrow(X_scaled)))
  rowMeans(X_scaled[, feats, drop = FALSE], na.rm = TRUE)
})

class_scores <- as.matrix(class_scores)
rownames(class_scores) <- rownames(X_scaled)

readr::write_csv(
  tibble::tibble(condition_id = rownames(class_scores)) %>%
    dplyr::bind_cols(as.data.frame(class_scores)),
  out_file("lipidome_class_activity_by_condition.csv")
)

message("✓ Wrote: lipidome_class_activity_by_condition.csv")

# quick peek
print(head(lipid_class_counts, 15))

###################################################################################

if (!USE_TITRATION) {
  message("Skipping lipidome↔titration backbone and downstream apical-only reports (no titration for this run).")
} else {
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

stopifnot(exists("meta_lip_cond"), exists("tit_condition"), exists("out_dir"))

# ---- sanity check ----
common_ids <- intersect(meta_lip_cond$condition_id, tit_condition$condition_id)

message("Conditions in lipidome:   ", nrow(meta_lip_cond))
message("Conditions in titration:  ", nrow(tit_condition))
message("Shared condition_ids:     ", length(common_ids))

if (length(common_ids) == 0) {
  stop("No overlapping condition_id between lipidome and titration.")
}

# ---- join ----
lipid_titration_meta <- meta_lip_cond %>%
  dplyr::inner_join(
    tit_condition,
    by = c("condition_id", "Drug", "Concentration")
  ) %>%
  dplyr::arrange(Drug, Concentration)

# ---- write stable backbone ----
readr::write_csv(
  lipid_titration_meta,
  out_file("lipidome_condition_with_titration.csv")
)

message("✓ Wrote: lipidome_condition_with_titration.csv")

# ---- quick preview ----
print(
  lipid_titration_meta %>%
    dplyr::select(
      condition_id,
      Drug,
      Concentration,
      n_samples_lipid,
      log10_reduction_mean,
      responder
    ) %>%
    head(10)
)



# ============================================================
# CONDITION-LEVEL BACKBONE WORKFLOW (Apical)
# 1) Lipid class activity vs log10 reduction (per drug)
# 2) Heatmap lipid classes x conditions (ordered by response)
# 3) Shared lipid classes across responders
# 4) Add RNA block at condition level (same backbone) + optional DIABLO
#
# EXPECTS (already in your session from your main script):
#   - out_dir
#   - tit_condition   (condition_id, Drug, Concentration, log10_reduction_mean, responder, ...)
#   - X_lipids        (sample-level matrix: SampleNumber x lipid_features) OR X_lipids_cond
#   - lip_meta        (SampleNumber, Drug, Concentration, condition_id) OR can re-read from lipidomics CSV
#
# OPTIONAL (for RNA block):
#   - paths$transcript_cnt  (rna_counts.csv)
#   - paths$transcript_meta (rna_sample_meta.csv)
#
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(ggplot2)
})

# ---------------------------
# 0) Guardrails
# ---------------------------
stopifnot(exists("out_dir"), dir.exists(out_dir))
stopifnot(exists("tit_condition"))
stopifnot(all(c("condition_id","Drug","Concentration","log10_reduction_mean","responder") %in% names(tit_condition)))

# Helper: safe scaling
zscore <- function(x) {
  x <- as.numeric(x)
  if (!all(is.finite(x))) x[!is.finite(x)] <- NA_real_
  mu <- mean(x, na.rm = TRUE)
  sdv <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(sdv) || sdv == 0) return(rep(0, length(x)))
  (x - mu) / sdv
}

# Helper: impute NA by median (column-wise for matrices)
median_impute_mat <- function(M) {
  for (j in seq_len(ncol(M))) {
    v <- M[, j]
    if (anyNA(v)) {
      v[is.na(v)] <- stats::median(v, na.rm = TRUE)
      M[, j] <- v
    }
  }
  M
}

# ---------------------------
# 1) Ensure lipidome condition-level matrix exists
# ---------------------------
# If you already have X_lipids_cond + meta_lip_cond, we use them.
# Otherwise we build them from X_lipids + lip_meta.

if (!exists("X_lipids_cond") || !exists("meta_lip_cond")) {
  
  if (!exists("X_lipids")) stop("Need X_lipids (sample-level lipid matrix) or provide X_lipids_cond + meta_lip_cond.")
  if (!exists("lip_meta")) stop("Need lip_meta (SampleNumber, Drug, Concentration, condition_id) to aggregate lipids to condition means.")
  
  # Keep only samples present in X_lipids
  lip_meta2 <- lip_meta %>%
    dplyr::mutate(
      SampleNumber  = stringr::str_trim(as.character(SampleNumber)),
      Drug          = stringr::str_trim(as.character(Drug)),
      Concentration = suppressWarnings(as.numeric(Concentration)),
      condition_id  = paste(Drug, Concentration, sep = "_")
    ) %>%
    dplyr::filter(SampleNumber %in% rownames(X_lipids)) %>%
    dplyr::distinct()
  
  # Align
  lip_meta2 <- lip_meta2 %>% dplyr::arrange(match(SampleNumber, rownames(X_lipids)))
  X_lipids2 <- X_lipids[lip_meta2$SampleNumber, , drop = FALSE]
  
  # Aggregate to condition means
  idx <- split(seq_len(nrow(X_lipids2)), lip_meta2$condition_id)
  X_lipids_cond <- do.call(rbind, lapply(names(idx), function(cid) {
    colMeans(X_lipids2[idx[[cid]], , drop = FALSE], na.rm = TRUE)
  }))
  X_lipids_cond <- as.matrix(X_lipids_cond)
  rownames(X_lipids_cond) <- names(idx)
  
  meta_lip_cond <- lip_meta2 %>%
    dplyr::group_by(condition_id, Drug, Concentration) %>%
    dplyr::summarise(n_samples_lipid = dplyr::n(), .groups = "drop") %>%
    dplyr::arrange(Drug, Concentration)
  
  readr::write_csv(meta_lip_cond, out_file("lipidome_condition_meta.csv"))
  readr::write_csv(as.data.frame(X_lipids_cond) %>% tibble::rownames_to_column("condition_id"),
                   out_file("X_lipidome_condition_means.csv"))
  message("✓ Built + wrote: lipidome_condition_meta.csv, X_lipidome_condition_means.csv")
}

# Join lipid condition meta to titration condition response
meta_cond <- meta_lip_cond %>%
  dplyr::inner_join(tit_condition, by = c("condition_id","Drug","Concentration")) %>%
  dplyr::arrange(Drug, Concentration)

if (nrow(meta_cond) == 0) stop("meta_cond is empty after joining lipid conditions to titration. Check condition_id alignment.")

# Reorder X to match meta_cond
X_lipids_cond <- X_lipids_cond[meta_cond$condition_id, , drop = FALSE]

readr::write_csv(meta_cond, out_file("lipidome_condition_with_titration.csv"))
message("✓ Wrote: lipidome_condition_with_titration.csv")

# ---------------------------
# 2) Lipid feature -> lipid class
# ---------------------------
# Your features look like: "Cer_NS d18:1_20:0", "EtherPE 16:1e_18:1", etc.
# We'll take the leading alphabetic token as class, then normalize a little.
lipid_feature_names <- colnames(X_lipids_cond)

lipid_class_map <- tibble::tibble(
  feature = lipid_feature_names,
  lipid_class_raw = stringr::str_extract(feature, "^[A-Za-z]+"),
  lipid_class = dplyr::case_when(
    # normalize a couple of common patterns if you want:
    lipid_class_raw %in% c("EtherPE","EtherPC","EtherPS","EtherPI") ~ lipid_class_raw,
    TRUE ~ lipid_class_raw
  )
) %>%
  dplyr::mutate(
    lipid_class = ifelse(is.na(lipid_class) | lipid_class == "", "UNKNOWN", lipid_class)
  )

readr::write_csv(lipid_class_map, out_file("lipidome_feature_to_class.csv"))
message("✓ Wrote: lipidome_feature_to_class.csv")

# ---------------------------
# 3) Build CLASS ACTIVITY per condition
#    (mean of all lipids within the class)
# ---------------------------
classes <- sort(unique(lipid_class_map$lipid_class))

X_class <- sapply(classes, function(cls) {
  feats <- lipid_class_map$feature[lipid_class_map$lipid_class == cls]
  if (length(feats) == 1) return(X_lipids_cond[, feats])
  rowMeans(X_lipids_cond[, feats, drop = FALSE], na.rm = TRUE)
})
X_class <- as.matrix(X_class)
rownames(X_class) <- rownames(X_lipids_cond)

# Save condition-level class activity
readr::write_csv(
  as.data.frame(X_class) %>% tibble::rownames_to_column("condition_id"),
  out_file("lipidome_class_activity_by_condition.csv")
)
message("✓ Wrote: lipidome_class_activity_by_condition.csv")

# Class "enrichment" (counts of features per class) and (optionally) selected-only later
lipid_class_counts <- lipid_class_map %>%
  dplyr::count(lipid_class, sort = TRUE) %>%
  dplyr::rename(n_features = n)

readr::write_csv(lipid_class_counts, out_file("lipidome_class_feature_counts.csv"))
message("✓ Wrote: lipidome_class_feature_counts.csv")

# ============================================================
# (1) 📊 Plot lipid class activity vs log10 reduction (per drug)
# ============================================================

# Long format
class_long <- as.data.frame(X_class) %>%
  tibble::rownames_to_column("condition_id") %>%
  tidyr::pivot_longer(-condition_id, names_to = "lipid_class", values_to = "class_activity") %>%
  dplyr::inner_join(meta_cond, by = "condition_id")

# Optional: z-score within class to make slopes comparable
class_long <- class_long %>%
  dplyr::group_by(lipid_class) %>%
  dplyr::mutate(class_activity_z = zscore(class_activity)) %>%
  dplyr::ungroup()

# Pick top classes that vary (so plots aren’t a wall of noise)
class_var <- class_long %>%
  dplyr::group_by(lipid_class) %>%
  dplyr::summarise(v = stats::var(class_activity_z, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(v))

top_k_classes <- 12
top_classes <- head(class_var$lipid_class, top_k_classes)

p_scatter <- ggplot(
  class_long %>% dplyr::filter(lipid_class %in% top_classes),
  aes(x = class_activity_z, y = log10_reduction_mean)
) +
  geom_point(aes(shape = responder), size = 2.4, alpha = 0.9) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_grid(lipid_class ~ Drug, scales = "free_x") +
  theme_bw() +
  labs(
    title = "Lipid class activity vs antiviral effect (condition-level)",
    subtitle = paste0("Top ", top_k_classes, " most variable lipid classes (z-scored within class)"),
    x = "Lipid class activity (z-score within class)",
    y = "log10 reduction (mean)"
  )

ggsave(out_file("lipid_class_vs_log10reduction_per_drug.png"),
       p_scatter, width = 16, height = 10, dpi = 300)
message("✓ Wrote: lipid_class_vs_log10reduction_per_drug.png")

# ============================================================
# (2) 🔥 Heatmap of lipid classes × conditions ordered by response
# ============================================================

# Order conditions: by Drug then by log10 reduction (descending), responders first
ord <- meta_cond %>%
  dplyr::arrange(Drug, dplyr::desc(log10_reduction_mean), dplyr::desc(responder)) %>%
  dplyr::pull(condition_id)

Xh <- X_class[ord, , drop = FALSE]

# Z-score within class (columns) for heatmap readability
Xh_z <- apply(Xh, 2, zscore)
Xh_z <- as.matrix(Xh_z)

# Keep only top classes if too many
heat_classes <- top_classes
Xh_plot <- Xh_z[, heat_classes, drop = FALSE]

heat_df <- as.data.frame(Xh_plot) %>%
  tibble::rownames_to_column("condition_id") %>%
  tidyr::pivot_longer(-condition_id, names_to = "lipid_class", values_to = "z") %>%
  dplyr::left_join(meta_cond, by = "condition_id") %>%
  dplyr::mutate(
    condition_id = factor(condition_id, levels = ord),
    lipid_class  = factor(lipid_class, levels = rev(heat_classes))
  )

p_heat <- ggplot(heat_df, aes(x = condition_id, y = lipid_class, fill = z)) +
  geom_tile() +
  facet_grid(. ~ Drug, scales = "free_x", space = "free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
    panel.spacing.x = unit(0.4, "lines")
  ) +
  labs(
    title = "Heatmap: lipid class activity by condition (z-scored within class)",
    subtitle = "Conditions ordered by response within each drug",
    x = "condition_id (Drug_Concentration)",
    y = "Lipid class"
  )

ggsave(out_file("lipid_class_heatmap_conditions_ordered.png"),
       p_heat, width = 18, height = 7, dpi = 300)
message("✓ Wrote: lipid_class_heatmap_conditions_ordered.png")

# ============================================================
# (3) 🔗 Identify lipid classes shared across responders
# ============================================================

# Compute class association with response:
# - overall correlation (across all conditions)
# - per drug correlation
# - responder vs non-responder mean difference (overall and per drug)
assoc_overall <- class_long %>%
  dplyr::group_by(lipid_class) %>%
  dplyr::summarise(
    cor_with_log10 = suppressWarnings(stats::cor(class_activity_z, log10_reduction_mean, use = "pairwise.complete.obs")),
    mean_resp  = mean(class_activity_z[responder == "Responder"], na.rm = TRUE),
    mean_non   = mean(class_activity_z[responder == "NonResponder"], na.rm = TRUE),
    delta_resp = mean_resp - mean_non,
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(abs(cor_with_log10)))

readr::write_csv(assoc_overall, out_file("lipid_class_association_overall.csv"))
message("✓ Wrote: lipid_class_association_overall.csv")

assoc_per_drug <- class_long %>%
  dplyr::group_by(Drug, lipid_class) %>%
  dplyr::summarise(
    n_cond = dplyr::n(),
    cor_with_log10 = suppressWarnings(stats::cor(class_activity_z, log10_reduction_mean, use = "pairwise.complete.obs")),
    mean_resp  = mean(class_activity_z[responder == "Responder"], na.rm = TRUE),
    mean_non   = mean(class_activity_z[responder == "NonResponder"], na.rm = TRUE),
    delta_resp = mean_resp - mean_non,
    .groups = "drop"
  )

readr::write_csv(assoc_per_drug, out_file("lipid_class_association_per_drug.csv"))
message("✓ Wrote: lipid_class_association_per_drug.csv")

# "Shared across responders" idea:
# classes where delta_resp is consistently positive across many drugs
shared <- assoc_per_drug %>%
  dplyr::filter(is.finite(delta_resp)) %>%
  dplyr::group_by(lipid_class) %>%
  dplyr::summarise(
    n_drugs = dplyr::n_distinct(Drug),
    n_drugs_pos = sum(delta_resp > 0, na.rm = TRUE),
    n_drugs_neg = sum(delta_resp < 0, na.rm = TRUE),
    median_delta = stats::median(delta_resp, na.rm = TRUE),
    drugs_pos = paste(sort(unique(Drug[delta_resp > 0])), collapse = "; "),
    drugs_neg = paste(sort(unique(Drug[delta_resp < 0])), collapse = "; "),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(n_drugs_pos), dplyr::desc(abs(median_delta)))

readr::write_csv(shared, out_file("lipid_class_shared_across_responders.csv"))
message("✓ Wrote: lipid_class_shared_across_responders.csv")

# ============================================================
# (4) 🧬 Add RNA block at condition level (same backbone)
# ============================================================

# This builds:
#   X_rna_cond : condition_id x genes (numeric)
# And saves:
#   X_rna_condition_means.csv
#
# IMPORTANT: RNA metadata must allow us to compute Drug + Concentration.
# Your rna_sample_meta.csv typically has columns like:
#   sample, dose, replicate, label (or treatment)
# where dose strings look like: rem8, mol25, apr15, etc.

# ============================================================
# RNA → condition-level block using rna_conditions_map.csv
# ============================================================

# ============================================================
# RNA → CONDITION-LEVEL BLOCK (clean, no dose hacks)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
})

# ------------------------------------------------------------
# 1) Locate files robustly
# ------------------------------------------------------------

####### RNA STARTS HERE!!!!
# ============================================================
# RNA → CONDITION-LEVEL BLOCK (clean + portable + optional)
# ============================================================

# ============================================================
# RNA → CONDITION-LEVEL BLOCK (robust, no hardcoding)
# Produces: X_rna_cond (condition_id x genes)
# Requires: paths + meta_cond already built
# Expects paths entries:
#   paths$transcriptomics_dir
#   paths$rna_counts
#   paths$rna_metadata
#   paths$rna_conditions
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
})

stopifnot(exists("paths"), exists("meta_cond"))
stopifnot("transcriptomics_dir" %in% names(paths))

rna_dir <- paths$transcriptomics_dir
stopifnot(dir.exists(rna_dir))

# user-configurable filenames at top of script:
stopifnot(all(c("rna_counts","rna_metadata","rna_conditions") %in% names(paths)))

rna_counts_path <- file.path(rna_dir, paths$rna_counts)
rna_meta_path   <- file.path(rna_dir, paths$rna_metadata)
rna_map_path    <- file.path(rna_dir, paths$rna_conditions)

if (!file.exists(rna_counts_path)) stop("Missing RNA counts: ", rna_counts_path)
if (!file.exists(rna_meta_path))   stop("Missing RNA metadata: ", rna_meta_path)
if (!file.exists(rna_map_path))    stop("Missing RNA condition map: ", rna_map_path)

message("RNA files detected:")
message("  counts: ", rna_counts_path)
message("  meta:   ", rna_meta_path)
message("  map:    ", rna_map_path)

# ------------------------------------------------------------
# 1) Read counts (genes x samples)
# ------------------------------------------------------------
rna_counts_df <- readr::read_csv(rna_counts_path, show_col_types = FALSE)

# first column is gene ID/name
gene_col <- names(rna_counts_df)[1]
gene_ids <- rna_counts_df[[gene_col]] %>% as.character()

# make unique gene IDs (your file has ENSG..._NAME; duplicates are possible)
gene_ids <- make.unique(gene_ids)

# convert counts to numeric matrix
rna_mat <- rna_counts_df[, -1, drop = FALSE]
rna_mat <- as.data.frame(lapply(rna_mat, function(x) suppressWarnings(as.numeric(x))))
rna_mat <- as.matrix(rna_mat)

rownames(rna_mat) <- gene_ids
# samples are columns
colnames(rna_mat) <- stringr::str_trim(names(rna_counts_df)[-1])

# ------------------------------------------------------------
# 2) Read RNA metadata + condition map
# ------------------------------------------------------------
rna_meta <- readr::read_csv(rna_meta_path, show_col_types = FALSE) %>%
  dplyr::mutate(
    sample = stringr::str_trim(as.character(sample)),
    dose   = stringr::str_trim(as.character(dose))
  )

rna_map <- readr::read_csv(rna_map_path, show_col_types = FALSE) %>%
  dplyr::mutate(
    dose        = stringr::str_trim(as.character(dose)),
    condition_id = stringr::str_trim(as.character(condition_id))
  ) %>%
  dplyr::filter(!is.na(dose), dose != "", !is.na(condition_id), condition_id != "") %>%
  dplyr::distinct(dose, condition_id)  # critical: remove duplicates in your map

# attach condition_id by dose
rna_meta2 <- rna_meta %>%
  dplyr::left_join(rna_map, by = "dose")

# Fix common control doses where rna_map may not contain a condition_id:
# - zero + mock  -> None (Mock)_NA
# - zero + virus -> None (Virus-Only)_NA
rna_meta2 <- rna_meta2 %>%
  dplyr::mutate(
    dose = tolower(as.character(dose)),
    treatment = tolower(as.character(treatment)),
    condition_id = dplyr::case_when(
      (is.na(condition_id) | condition_id == "") & dose == "zero" & treatment == "mock"  ~ "None (Mock)_NA",
      (is.na(condition_id) | condition_id == "") & dose == "zero" & treatment == "virus" ~ "None (Virus-Only)_NA",
      (is.na(condition_id) | condition_id == "") & dose == "pos" ~ "PositiveControl_NA",
      TRUE ~ condition_id
    )
  )

# warn missing mapping
miss <- rna_meta2 %>% dplyr::filter(is.na(condition_id) | condition_id == "")
if (nrow(miss) > 0) {
  warning("Some RNA samples missing condition_id after joining rna_map (dose not found).\n",
          "Example doses: ", paste(head(unique(miss$dose), 10), collapse = ", "))
}

# ------------------------------------------------------------
# 3) Keep only RNA samples that exist in matrix + have condition_id
# ------------------------------------------------------------
rna_meta_use <- rna_meta2 %>%
  dplyr::filter(sample %in% colnames(rna_mat),
                !is.na(condition_id), condition_id != "") %>%
  dplyr::distinct(sample, condition_id)

if (nrow(rna_meta_use) == 0) {
  stop("No RNA samples remained after matching metadata to counts + mapping to condition_id.\n",
       "Check that rna_meta$sample matches column names in rna_counts.csv and that doses map correctly.")
}

# subset and order columns to match metadata
rna_mat_use <- rna_mat[, rna_meta_use$sample, drop = FALSE]

# ------------------------------------------------------------
# 4) Aggregate to condition (genes x conditions) then transpose
# ------------------------------------------------------------
cond_ids <- rna_meta_use$condition_id
uniq_cond <- unique(cond_ids)

# genes x conditions (mean across samples within condition)
rna_by_cond <- sapply(uniq_cond, function(cid) {
  smp <- rna_meta_use$sample[cond_ids == cid]
  if (length(smp) == 1) rna_mat_use[, smp]
  else rowMeans(rna_mat_use[, smp, drop = FALSE], na.rm = TRUE)
})

rna_by_cond <- as.matrix(rna_by_cond)
# transpose to conditions x genes
X_rna_cond <- t(rna_by_cond)

# ensure gene names are columns
colnames(X_rna_cond) <- rownames(rna_mat_use)
rownames(X_rna_cond) <- uniq_cond

# optional: stabilise variance (recommended for counts)
X_rna_cond <- log1p(X_rna_cond)

# ------------------------------------------------------------
# 5) Align to backbone conditions (meta_cond)
# ------------------------------------------------------------
common_conditions_rna <- intersect(rownames(X_rna_cond), meta_cond$condition_id)
if (length(common_conditions_rna) == 0) {
  stop("No overlap between RNA conditions and meta_cond$condition_id.\n",
       "Example RNA condition_id: ", paste(head(rownames(X_rna_cond), 5), collapse = ", "), "\n",
       "Example meta_cond condition_id: ", paste(head(meta_cond$condition_id, 5), collapse = ", "))
}

common_conditions_rna <- sort(common_conditions_rna)
X_rna_cond <- X_rna_cond[common_conditions_rna, , drop = FALSE]

# ------------------------------------------------------------
# 6) Reduce to top variable genes safely (never drop to 0)
# ------------------------------------------------------------
if (ncol(X_rna_cond) == 0) stop("X_rna_cond has 0 columns immediately after build (unexpected).")

gene_var <- apply(X_rna_cond, 2, var, na.rm = TRUE)
gene_var <- gene_var[is.finite(gene_var)]

if (length(gene_var) == 0 || is.null(names(gene_var))) {
  warning("Gene variance calculation produced no named genes. Skipping variable-gene reduction.")
} else {
  gene_var <- gene_var[gene_var > 0]
  if (length(gene_var) >= 50) {
    top_n <- min(2000L, length(gene_var))
    top_genes <- names(sort(gene_var, decreasing = TRUE))[seq_len(top_n)]
    X_rna_cond <- X_rna_cond[, top_genes, drop = FALSE]
  } else {
    warning("Too few variable genes (", length(gene_var), "). Keeping all genes.")
  }
}

message("✓ Built X_rna_cond: ", nrow(X_rna_cond), " conditions x ", ncol(X_rna_cond), " genes")






####### RNA ENDS HERE!!!!








###################################################ADD RNA########################

# ============================================================
# ADD RNA AS 4th BLOCK (condition-level backbone)
# Assumes you already have:
#   X_prot_cond, X_metab_cond, X_lipids_cond, X_rna_cond
#   meta_cond with condition_id, Drug, Concentration, responder, log10_reduction_mean
# ============================================================

# ============================================================
# ADD RNA AS 4th BLOCK (condition-level backbone, ROBUST)
# Assumes:
#   X_prot_cond, X_metab_cond, X_lipids_cond exist
#   X_rna_cond optional (may be NULL or 0 features)
#   meta_cond exists with condition_id + responder + log10_reduction_mean
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

stopifnot(exists("meta_cond"), exists("X_prot_cond"), exists("X_metab_cond"), exists("X_lipids_cond"))

# ------------------------------------------------------------
# 1) Build blocks list safely (RNA optional)
# ------------------------------------------------------------

blocks_cond <- list(
  proteome   = X_prot_cond,
  metabolome = X_metab_cond,
  lipidome   = X_lipids_cond
)


if (exists("X_rna_cond")) {
  message("DEBUG X_rna_cond exists: ", !is.null(X_rna_cond))
  if (!is.null(X_rna_cond)) {
    message("DEBUG dim(X_rna_cond): ", paste(dim(X_rna_cond), collapse=" x "))
    message("DEBUG NA fraction (overall): ",
            round(mean(is.na(X_rna_cond)), 4))
    if (ncol(X_rna_cond) > 0) {
      vv <- apply(X_rna_cond, 2, var, na.rm = TRUE)
      message("DEBUG var summary: ",
              paste(capture.output(summary(vv)), collapse=" | "))
      message("DEBUG zero-variance genes: ", sum(is.finite(vv) & vv == 0),
              " / ", length(vv))
    }
  }
} else {
  message("DEBUG X_rna_cond does not exist")
}

if ("transcriptome" %in% names(blocks_cond)) {
  message("DEBUG transcriptome pre-filter: ",
          nrow(blocks_cond$transcriptome), " x ",
          ncol(blocks_cond$transcriptome))
}


# ---- include RNA only if valid ----
if (exists("X_rna_cond") && !is.null(X_rna_cond)) {
  if (is.matrix(X_rna_cond) && ncol(X_rna_cond) > 0 && nrow(X_rna_cond) > 0) {
    blocks_cond$transcriptome <- X_rna_cond
    message("✓ RNA block included: ", nrow(X_rna_cond), " conditions × ", ncol(X_rna_cond), " genes")
  } else {
    warning("RNA block exists but has 0 features → excluded from DIABLO")
  }
} else {
  message("No RNA block provided → running 3-omics only")
}

# ------------------------------------------------------------
# 2) Align conditions across ALL blocks + meta_cond
# ------------------------------------------------------------
common_conditions <- Reduce(intersect, c(
  list(meta_cond$condition_id),
  lapply(blocks_cond, rownames)
))

common_conditions <- sort(common_conditions)

if (length(common_conditions) < 10) {
  stop("Too few shared conditions across omics blocks: ", length(common_conditions))
}

blocks_cond <- lapply(blocks_cond, function(X) {
  X[common_conditions, , drop = FALSE]
})

meta_cond2 <- meta_cond %>%
  dplyr::filter(condition_id %in% common_conditions) %>%
  dplyr::arrange(match(condition_id, common_conditions))

# ------------------------------------------------------------
# 3) Outcome variables (for DIABLO)
# ------------------------------------------------------------
Y_class_cond <- meta_cond2$responder
names(Y_class_cond) <- meta_cond2$condition_id

Y_cont_cond <- meta_cond2$log10_reduction_mean
names(Y_cont_cond) <- meta_cond2$condition_id

# ------------------------------------------------------------
# 4) Filter + impute + scale each block
# ------------------------------------------------------------
# 0) Does X_rna_cond exist and what size is it?
exists("X_rna_cond")
if (exists("X_rna_cond")) dim(X_rna_cond)

# 1) If it has columns, check data quality
if (exists("X_rna_cond") && !is.null(X_rna_cond) && ncol(X_rna_cond) > 0) {
  
  message("RNA overall NA fraction: ", mean(is.na(X_rna_cond)))
  
  # Are values numeric / finite?
  message("RNA finite fraction: ", mean(is.finite(X_rna_cond)))
  
  # Variance summary
  vv <- apply(X_rna_cond, 2, var, na.rm = TRUE)
  message("Var finite: ", sum(is.finite(vv)), " / ", length(vv))
  message("Var > 0:    ", sum(is.finite(vv) & vv > 0), " / ", length(vv))
  
  print(summary(vv))
}
X_rna_cond <- log1p(X_rna_cond)

# ------------------------------------------------------------
# 4) Filter + impute + scale each block (RNA-safe)
# ------------------------------------------------------------

filter_block <- function(X, block_name = NA_character_, max_na_frac = 0.6,
                         rna_top_n = 2000, rna_max_na_frac = 0.9) {
  
  if (is.null(X) || ncol(X) == 0) return(NULL)
  
  # Use a gentler NA threshold for transcriptome
  na_thr <- if (!is.na(block_name) && block_name == "transcriptome") rna_max_na_frac else max_na_frac
  
  # remove features with too many NA
  keep1 <- colMeans(is.na(X)) <= na_thr
  X <- X[, keep1, drop = FALSE]
  if (ncol(X) == 0) return(NULL)
  
  # median impute
  for (j in seq_len(ncol(X))) {
    v <- X[, j]
    if (anyNA(v)) {
      v[is.na(v)] <- median(v, na.rm = TRUE)
      X[, j] <- v
    }
  }
  
  # variance handling
  vvar <- apply(X, 2, var, na.rm = TRUE)
  
  if (!is.na(block_name) && block_name == "transcriptome") {
    # For RNA: keep top variable genes instead of var>0 hard filter
    vvar <- vvar[is.finite(vvar)]
    if (length(vvar) == 0) return(NULL)
    
    top_n <- min(rna_top_n, length(vvar))
    keep_genes <- names(sort(vvar, decreasing = TRUE))[seq_len(top_n)]
    X <- X[, keep_genes, drop = FALSE]
    return(X)
  }
  
  # For other blocks: remove zero-variance
  keep2 <- is.finite(vvar) & vvar > 0
  X <- X[, keep2, drop = FALSE]
  if (ncol(X) == 0) return(NULL)
  
  X
}

# Apply per-block with names (so transcriptome is recognized)
blocks_f_cond <- Map(function(mat, nm) filter_block(mat, block_name = nm),
                     blocks_cond, names(blocks_cond))

# remove blocks that became empty after filtering
blocks_f_cond <- blocks_f_cond[!vapply(blocks_f_cond, is.null, logical(1))]

# DEBUG: did transcriptome survive?
if ("transcriptome" %in% names(blocks_f_cond)) {
  message("✓ transcriptome post-filter: ", paste(dim(blocks_f_cond$transcriptome), collapse = " x "))
} else {
  message("⚠ transcriptome block removed during filtering (still empty after RNA-safe filter)")
}

# scale
blocks_s_cond <- lapply(blocks_f_cond, scale)

lapply(blocks_s_cond, dim)



# ------------------------------------------------------------
# 5) Feature count summary
# ------------------------------------------------------------
feat_counts <- tibble::tibble(
  block = names(blocks_s_cond),
  n_conditions = sapply(blocks_s_cond, nrow),
  n_features   = sapply(blocks_s_cond, ncol)
)

print(feat_counts)

readr::write_csv(
  feat_counts,
  out_file("feature_counts_condition_level_with_RNA.csv")
)

message("✓ Condition-level blocks prepared.")
message("✓ Blocks used: ", paste(names(blocks_s_cond), collapse = ", "))
message("✓ Common conditions: ", length(common_conditions))







########################################################
##############################################################
###############################################################
#####################################################################
#4-block DIABLO (Responder vs Non-Responder)

# ============================================================
# DIABLO (Responder vs Non-Responder) + feature extraction
# - Fits fit_diablo_cond if it doesn't exist yet
# - Works for 3-block or 4-block (RNA optional)
# - Exports comp1 selected features (selectVar or top loadings fallback)
# ============================================================


# ============================================================
# DIABLO multi-omics model (Responder vs NonResponder)
# Uses RNA if available and valid
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(mixOmics)
})

stopifnot(exists("blocks_s_cond"), exists("meta_cond2"), exists("out_dir"))

# ------------------------------------------------------------
# 1) Decide which blocks to include
# ------------------------------------------------------------
blocks_use <- blocks_s_cond

# remove RNA if empty
if ("transcriptome" %in% names(blocks_use)) {
  if (is.null(blocks_use$transcriptome) || ncol(blocks_use$transcriptome) < 10) {
    message("⚠ RNA block exists but has <10 features → excluding from DIABLO")
    blocks_use$transcriptome <- NULL
  } else {
    message("✓ RNA block included in DIABLO: ",
            nrow(blocks_use$transcriptome)," conditions x ",
            ncol(blocks_use$transcriptome)," genes")
  }
}

message("Blocks used in DIABLO: ", paste(names(blocks_use), collapse=", "))

# ------------------------------------------------------------
# 2) Outcome (responder)
# ------------------------------------------------------------
Y <- meta_cond2$responder
names(Y) <- meta_cond2$condition_id

# ensure order matches
blocks_use <- lapply(blocks_use, function(X){
  X[names(Y), , drop=FALSE]
})

# ------------------------------------------------------------
# 3) Design matrix (full integration)
# ------------------------------------------------------------
nb <- length(blocks_use)
design <- matrix(1, nrow = nb, ncol = nb,
                 dimnames = list(names(blocks_use), names(blocks_use)))
diag(design) <- 0

print(design)

# ------------------------------------------------------------
# 4) Run DIABLO
# ------------------------------------------------------------
ncomp <- 2

fit_diablo_cond <- block.splsda(
  X = blocks_use,
  Y = Y,
  ncomp = ncomp,
  design = design
)

message("✓ DIABLO model fitted with blocks: ",
        paste(names(blocks_use), collapse=", "))

# save model
saveRDS(fit_diablo_cond,
        out_file("diablo_model_with_RNA.rds"))


# ============================================================
# BASAL/APICAL HOST-STATE REPORTS (no titration required)
# - component scores by condition (comp1/comp2)
# - host perturbation ranking (distance from Mock if present, else centroid)
# - drug distance summary
# - block contribution summary
# ============================================================

write_host_state_reports <- function(fit, meta_cond2, tag, out_dir) {
  # Robustly extract condition-level variates by block.
  # mixOmics objects usually store these as fit$variates$X (list of blocks),
  # but some variants store directly in fit$variates.
  Xv <- NULL
  if (!is.null(fit) && !is.null(fit$variates)) {
    if (!is.null(fit$variates$X)) {
      Xv <- fit$variates$X
    } else if (is.list(fit$variates) && !is.null(names(fit$variates)) && length(fit$variates) > 0) {
      Xv <- fit$variates
    }
  }
  if (is.null(Xv)) {
    warning("Host-state reports: DIABLO fit variates not available; skipping for ", tag)
    return(invisible(NULL))
  }
  if (is.null(meta_cond2) || !"condition_id" %in% names(meta_cond2)) {
    warning("Host-state reports: meta_cond2 missing condition_id; skipping for ", tag)
    return(invisible(NULL))
  }

  blocks <- names(Xv)
  # infer ncomp from first block variates
  ncomp_fit <- tryCatch(ncol(Xv[[blocks[1]]]), error = function(e) NA_integer_)
  if (!is.finite(ncomp_fit) || ncomp_fit < 1) ncomp_fit <- 1
  comps <- seq_len(min(2, ncomp_fit))

  # ---- build component score table ----
  score_list <- list()
  for (b in blocks) {
    V <- Xv[[b]]
    V <- as.data.frame(V)
    V$condition_id <- rownames(V)
    for (cc in comps) {
      colname <- paste0(b, "_comp", cc)
      score_list[[colname]] <- V[, cc]
      names(score_list[[colname]]) <- V$condition_id
    }
  }
  # assemble wide table
  all_ids <- unique(meta_cond2$condition_id)
  scores_wide <- data.frame(condition_id = all_ids, stringsAsFactors = FALSE)
  for (nm in names(score_list)) {
    v <- score_list[[nm]]
    scores_wide[[nm]] <- v[match(scores_wide$condition_id, names(v))]
  }

  # mean across blocks per component
  for (cc in comps) {
    cols_cc <- grep(paste0("_comp", cc, "$"), names(scores_wide), value = TRUE)
    scores_wide[[paste0("mean_comp", cc)]] <- rowMeans(scores_wide[, cols_cc, drop=FALSE], na.rm = TRUE)
  }

  # attach metadata columns for interpretability
  meta_keep <- meta_cond2 %>%
    dplyr::select(dplyr::any_of(c("condition_id","Drug","Concentration","responder","n_tit",
                                 "log10_reduction_mean","log10_reduction_sd","n_samples"))) %>%
    dplyr::distinct(condition_id, .keep_all = TRUE)

  scores_out <- meta_keep %>%
    dplyr::right_join(scores_wide, by = "condition_id") %>%
    dplyr::arrange(Drug, Concentration)

  readr::write_csv(scores_out, out_file(paste0(tag, "_component_scores_by_condition.csv")))
  message("✓ Wrote: ", out_file(paste0(tag, "_component_scores_by_condition.csv")))

  # ---- distance from Mock (preferred) else centroid ----
  if (!all(paste0("mean_comp", comps) %in% names(scores_out))) {
    warning("Host-state reports: mean_comp columns missing; skipping distance reports for ", tag)
    return(invisible(NULL))
  }

  mean_cols <- paste0("mean_comp", comps)
  M <- as.matrix(scores_out[, mean_cols, drop=FALSE])

  # choose baseline centroid
  drug_vec <- as.character(scores_out$Drug)
  mock_idx <- which(!is.na(drug_vec) & grepl("mock", drug_vec, ignore.case = TRUE))
  if (length(mock_idx) > 0) {
    centroid <- colMeans(M[mock_idx, , drop=FALSE], na.rm = TRUE)
    baseline_label <- "Mock centroid"
  } else {
    centroid <- colMeans(M, na.rm = TRUE)
    baseline_label <- "Global centroid (no Mock found)"
  }

  dist_vec <- sqrt(rowSums((M - matrix(centroid, nrow=nrow(M), ncol=ncol(M), byrow=TRUE))^2))
  scores_out$distance_from_baseline <- dist_vec
  scores_out$baseline_used <- baseline_label

  # ranking
  rank_out <- scores_out %>%
    dplyr::arrange(dplyr::desc(distance_from_baseline)) %>%
    dplyr::mutate(rank = dplyr::row_number()) %>%
    dplyr::select(rank, condition_id, dplyr::any_of(c("Drug","Concentration","responder")),
                  dplyr::all_of(mean_cols), distance_from_baseline, baseline_used)

  readr::write_csv(rank_out, out_file(paste0(tag, "_host_perturbation_ranking.csv")))
  message("✓ Wrote: ", out_file(paste0(tag, "_host_perturbation_ranking.csv")))

  # drug distance summary
  drug_out <- rank_out %>%
    dplyr::group_by(Drug) %>%
    dplyr::summarise(
      n_conditions = dplyr::n(),
      mean_distance = mean(distance_from_baseline, na.rm = TRUE),
      sd_distance = sd(distance_from_baseline, na.rm = TRUE),
      baseline_used = dplyr::first(baseline_used),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(mean_distance))

  readr::write_csv(drug_out, out_file(paste0(tag, "_drug_distance_from_mock.csv")))
  message("✓ Wrote: ", out_file(paste0(tag, "_drug_distance_from_mock.csv")))

  # ---- block contribution summary ----
  contrib_rows <- list()
  for (b in blocks) {
    V <- Xv[[b]]
    for (cc in comps) {
      vv <- V[, cc]
      contrib_rows[[length(contrib_rows)+1]] <- data.frame(
        block = b,
        component = cc,
        variance = stats::var(vv, na.rm = TRUE),
        cor_with_mean = stats::cor(vv, scores_out[[paste0("mean_comp", cc)]], use = "pairwise.complete.obs"),
        stringsAsFactors = FALSE
      )
    }
  }
  contrib_df <- dplyr::bind_rows(contrib_rows) %>%
    dplyr::group_by(component) %>%
    dplyr::mutate(prop_variance = variance / sum(variance, na.rm = TRUE)) %>%
    dplyr::ungroup()

  readr::write_csv(contrib_df, out_file(paste0(tag, "_block_contribution_summary.csv")))

  # txt summary
  top_by_comp <- contrib_df %>%
    dplyr::group_by(component) %>%
    dplyr::arrange(dplyr::desc(prop_variance)) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup()

  lines <- c(
    paste0("Host-state block contribution summary (", tag, ")"),
    paste0("Baseline used for distances: ", baseline_label),
    "",
    "Top contributing block(s) by component (by variance of variates scores):",
    paste0("  comp", top_by_comp$component, ": ", top_by_comp$block,
           " (prop_variance=", sprintf("%.2f", top_by_comp$prop_variance), 
           ", cor_with_mean=", sprintf("%.2f", top_by_comp$cor_with_mean), ")"),
    "",
    "Full table written to: ",
    paste0("  ", out_file(paste0(tag, "_block_contribution_summary.csv")))
  )
  writeLines(lines, con = out_file(paste0(tag, "_block_contribution_summary.txt")))
  message("✓ Wrote: ", out_file(paste0(tag, "_block_contribution_summary.txt")))

  invisible(list(scores = scores_out, ranking = rank_out, drug = drug_out, contrib = contrib_df))
}

# run reports now (works for basal and apical)
host_reports <- write_host_state_reports(fit_diablo_cond, meta_cond2, tag = tag, out_dir = out_dir)




###################################################
#########################################################
#FEATURE EXTRACTION

stopifnot(exists("fit_diablo_cond"))

extract_block_features <- function(fit, block_name, comp = 1, top_fallback = 200){
  
  sv <- tryCatch(mixOmics::selectVar(fit, block = block_name, comp = comp),
                 error = function(e) NULL)
  
  if (!is.null(sv) && !is.null(sv$name) && length(sv$name) > 0) {
    return(tibble(
      block   = block_name,
      comp    = comp,
      feature = as.character(sv$name),
      source  = "selectVar"
    ))
  }
  
  L <- fit$loadings[[block_name]]
  if (is.null(L)) return(NULL)
  
  if (comp > ncol(L)) comp <- 1
  v <- L[, comp]
  v <- v[is.finite(v)]
  if (length(v)==0) return(NULL)
  
  ord <- order(abs(v), decreasing = TRUE)
  take <- head(names(v)[ord], top_fallback)
  
  tibble(
    block   = block_name,
    comp    = comp,
    feature = as.character(take),
    source  = paste0("top_loadings_top", top_fallback)
  )
}

block_names <- names(fit_diablo_cond$X)

sel_feats <- bind_rows(lapply(block_names, function(b){
  extract_block_features(fit_diablo_cond, b, comp=1)
})) %>%
  distinct(block, comp, feature, .keep_all=TRUE)

write_csv(sel_feats,
          out_file("diablo_selected_features_comp1_with_RNA.csv"))

print(count(sel_feats, block, sort=TRUE))
message("✓ Selected features exported")





####################################################
#########################################################
#COMP1 and COMP2
# ============================================================
# DIABLO selected features: comp1 + comp2 (ALL blocks, robust)
# - Uses selectVar when keepX exists
# - Else falls back to top absolute loadings per component
# Outputs:
#   diablo_selected_features_comp1_comp2_with_RNA.csv
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(mixOmics)
})

stopifnot(exists("fit_diablo_cond"), exists("out_dir"))

extract_block_features <- function(fit, block_name, comp = 1, top_fallback = 200) {
  
  # 1) Try selectVar (works when keepX was used)
  sv <- tryCatch(mixOmics::selectVar(fit, block = block_name, comp = comp),
                 error = function(e) NULL)
  
  if (!is.null(sv) && !is.null(sv$name) && length(sv$name) > 0) {
    return(tibble(
      block   = block_name,
      comp    = comp,
      feature = as.character(sv$name),
      source  = "selectVar"
    ))
  }
  
  # 2) Fallback: top absolute loadings
  L <- fit$loadings[[block_name]]
  if (is.null(L)) return(NULL)
  
  if (is.null(dim(L))) {
    L <- as.matrix(L)
    colnames(L) <- paste0("comp", seq_len(ncol(L)))
  }
  
  # if requested comp not present, skip
  if (comp > ncol(L)) return(NULL)
  
  v <- L[, comp]
  v <- v[is.finite(v)]
  if (length(v) == 0) return(NULL)
  
  ord <- order(abs(v), decreasing = TRUE)
  take <- head(names(v)[ord], top_fallback)
  
  tibble(
    block   = block_name,
    comp    = comp,
    feature = as.character(take),
    source  = paste0("top_loadings_top", top_fallback)
  )
}

# ---- blocks & components ----
block_names <- names(fit_diablo_cond$X)

# figure out how many comps exist (defensive)
ncomp_fit <- fit_diablo_cond$ncomp
ncomp_fit <- suppressWarnings(as.integer(ncomp_fit[1]))
if (!is.finite(ncomp_fit) || ncomp_fit < 1) ncomp_fit <- 1
comps_to_extract <- intersect(1:2, 1:ncomp_fit)  # comp1 + comp2 if available

sel_feats <- bind_rows(lapply(block_names, function(b) {
  bind_rows(lapply(comps_to_extract, function(k) {
    extract_block_features(fit_diablo_cond, block_name = b, comp = k, top_fallback = 200)
  }))
})) %>%
  distinct(block, comp, feature, .keep_all = TRUE) %>%
  arrange(block, comp, feature)

if (nrow(sel_feats) == 0) stop("No features extracted from any block (unexpected).")

out_path <- out_file("diablo_selected_features_comp1_comp2_with_RNA.csv")
write_csv(sel_feats, out_path)

# counts by block + component
print(dplyr::count(sel_feats, block, comp, sort = TRUE))

message("✓ Wrote: ", out_path)



#############################################
#############################################
#DIABLO SUMMARY
# ============================================================
# Summarise DIABLO selected features (comp1+comp2) + export
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(mixOmics)
})

stopifnot(exists("out_dir"))

# ---- load selected-features table ----
sel_path <- out_file("diablo_selected_features_comp1_comp2_with_RNA.csv")

if (exists("sel_feats")) {
  sel <- sel_feats
} else {
  stopifnot(file.exists(sel_path))
  sel <- readr::read_csv(sel_path, show_col_types = FALSE)
}

# sanity
stopifnot(all(c("block","comp","feature") %in% names(sel)))

# ---- counts per block / comp ----
counts_block_comp <- sel %>%
  count(block, comp, sort = TRUE)

print(counts_block_comp)

readr::write_csv(counts_block_comp,
                 out_file("diablo_selected_feature_counts_by_block_comp.csv"))

# ---- union across comps (unique features per block) ----
counts_block <- sel %>%
  distinct(block, feature) %>%
  count(block, name = "n_unique_features", sort = TRUE)

print(counts_block)

readr::write_csv(counts_block,
                 out_file("diablo_selected_feature_counts_by_block_unique.csv"))

# ---- optional: attach loadings (if available) ----
# Produces ranked tables by |loading| within block+comp.
if (exists("fit_diablo_cond") && !is.null(fit_diablo_cond) && !is.null(fit_diablo_cond$loadings)) {

  model_blocks <- setdiff(names(fit_diablo_cond$loadings), "Y")

  # Prefer an existing selection table `sel` if present and well-formed; otherwise rebuild from model.
  if (!exists("sel") || is.null(sel) || !all(c("block","comp","feature") %in% names(sel))) {

    message("Rebuilding selected-features table from fit_diablo_cond (for loadings attachment).")

    ncomp_use <- if (!is.null(fit_diablo_cond$ncomp)) fit_diablo_cond$ncomp else 2

    sel <- dplyr::bind_rows(lapply(model_blocks, function(b) {
      dplyr::bind_rows(lapply(seq_len(ncomp_use), function(k) {
        sv <- mixOmics::selectVar(fit_diablo_cond, block = b, comp = k)
        feats <- sv$name
        if (is.null(feats) || length(feats) == 0) return(NULL)
        tibble::tibble(block = b, comp = k, feature = feats)
      }))
    }))
  }

  if (is.null(sel) || nrow(sel) == 0) {
    warning("No selected features available; skipping loadings tables.")
  } else {

    # Attach loadings (ignore any selection rows whose block isn't in the model)
    sel_ranked <- dplyr::bind_rows(lapply(model_blocks, function(b) {
      L <- fit_diablo_cond$loadings[[b]]
      if (is.null(L)) return(NULL)

      sb <- sel %>% dplyr::filter(block == b)
      if (nrow(sb) == 0) return(NULL)

      dplyr::bind_rows(lapply(sort(unique(sb$comp)), function(k) {
        if (is.null(dim(L))) L <- as.matrix(L)
        if (ncol(L) < k) return(NULL)

        feats <- sb %>% dplyr::filter(comp == k) %>% dplyr::pull(feature)
        common <- intersect(feats, rownames(L))
        if (length(common) == 0) return(NULL)

        tibble::tibble(
          block       = b,
          comp        = k,
          feature     = common,
          loading     = unname(L[common, k]),
          abs_loading = abs(unname(L[common, k]))
        ) %>% dplyr::arrange(dplyr::desc(abs_loading))
      }))
    }))

    if (!is.null(sel_ranked) && nrow(sel_ranked) > 0) {
      readr::write_csv(sel_ranked, out_file("diablo_selected_features_with_loadings.csv"))

      sel_top30 <- sel_ranked %>%
        dplyr::group_by(block, comp) %>%
        dplyr::slice_head(n = 30) %>%
        dplyr::ungroup()

      readr::write_csv(sel_top30, out_file("diablo_selected_features_top30_by_block_comp.csv"))

      message("✓ Wrote loadings tables:")
      message("  - diablo_selected_features_with_loadings.csv")
      message("  - diablo_selected_features_top30_by_block_comp.csv")
    } else {
      message("No loadings matched selected features; skipped loadings tables.")
    }
  }

} else {
  message("Note: fit_diablo_cond not found, so I did not attach loadings.")
}


message("✓ Done. Outputs written into: ", out_dir)

#############################################
# DIABLO PLOTS (WITH RNA) — comp1 + comp2
# - Produces plotIndiv per block and a circos plot
# - Saves into out_dir
#############################################


#############################################
# DIABLO PLOTS (WITH RNA) — comp1 + comp2
# - plotIndiv per block (comp1-2)
# - circosPlot (cutoff 0.6 + simplified 0.85, plus per-comp)
# - loadings: original + TOP30 (presentation-friendly)
# - Organised into subfolders so you can find TOP30 easily
#############################################

suppressPackageStartupMessages({
  library(mixOmics)
})

stopifnot(exists("fit_diablo_cond"), exists("out_dir"))

# ---- main plot folder + subfolders ----
plot_dir <- out_file("diablo_plots_with_RNA")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

dir_indiv    <- file.path(plot_dir, "01_plotIndiv")
dir_circos   <- file.path(plot_dir, "02_circos")
dir_load_all <- file.path(plot_dir, "03_loadings_all")
dir_load_30  <- file.path(plot_dir, "04_loadings_top30")

dir.create(dir_indiv,    showWarnings = FALSE, recursive = TRUE)
dir.create(dir_circos,   showWarnings = FALSE, recursive = TRUE)
dir.create(dir_load_all, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_load_30,  showWarnings = FALSE, recursive = TRUE)

# ---- detect blocks ----
blocks <- names(fit_diablo_cond$X)
if (is.null(blocks) || length(blocks) == 0) {
  blocks <- setdiff(names(fit_diablo_cond$variates), "Y")
}
message("Blocks detected for plotting: ", paste(blocks, collapse = ", "))

# ---- how many components exist ----
ncomp_fit <- suppressWarnings(as.integer(fit_diablo_cond$ncomp[1]))
if (!is.finite(ncomp_fit) || ncomp_fit < 1) ncomp_fit <- 1

comps12 <- intersect(1:2, 1:ncomp_fit)
if (length(comps12) < 2) {
  warning("Model has <2 components. Some comp1-2 plots may be skipped.")
}

# ---- try to auto-detect class labels for colouring ----
Y_group <- NULL
for (cand in c("Y_class", "Y", "group", "groups", "y")) {
  if (exists(cand, inherits = TRUE)) {
    tmp <- get(cand, inherits = TRUE)
    if (is.atomic(tmp) && length(tmp) == nrow(fit_diablo_cond$variates[[blocks[1]]])) {
      Y_group <- as.factor(tmp)
      message("Using group labels from object: ", cand)
      break
    }
  }
}
if (is.null(Y_group)) {
  message("No Y_class/group vector found; plots will be saved without group colouring.")
}

# ============================================================
# 1) plotIndiv: per block, comp1 vs comp2
# ============================================================
if (length(comps12) == 2) {
  for (b in blocks) {
    out_png <- file.path(dir_indiv, paste0("DIABLO_plotIndiv_with_RNA_", b, "_comp1-2.png"))
    png(out_png, width = 1600, height = 1200, res = 150)
    
    try({
      if (!is.null(Y_group)) {
        plotIndiv(
          fit_diablo_cond,
          block     = b,
          comp      = c(1, 2),
          group     = Y_group,
          ind.names = TRUE,
          legend    = TRUE,
          title     = paste0("DIABLO (with RNA) — Block: ", b, " — comp1-2")
        )
      } else {
        plotIndiv(
          fit_diablo_cond,
          block     = b,
          comp      = c(1, 2),
          ind.names = TRUE,
          legend    = TRUE,
          title     = paste0("DIABLO (with RNA) — Block: ", b, " — comp1-2")
        )
      }
    }, silent = TRUE)
    
    dev.off()
    message("✓ Wrote: ", out_png)
  }
}

# ============================================================
# 2) circosPlot: tidy + simplified
# ============================================================
save_circos <- function(fit, comp, cutoff, out_png, size_px = 2400, res = 250) {
  png(out_png, width = size_px, height = size_px, res = res)
  try({
    circosPlot(fit, comp = comp, cutoff = cutoff)
  }, silent = TRUE)
  dev.off()
  message("✓ Wrote: ", out_png)
}

# Original (keeps your current plot)
if (length(comps12) == 2) {
  save_circos(
    fit_diablo_cond,
    comp   = c(1, 2),
    cutoff = 0.6,
    out_png = file.path(dir_circos, "DIABLO_circosPlot_with_RNA_comp1-2_cutoff0.6.png")
  )
}

# Simplified: stronger links only (cleaner for slides)
cutoff_clean <- 0.85

if (length(comps12) == 2) {
  save_circos(
    fit_diablo_cond,
    comp   = c(1, 2),
    cutoff = cutoff_clean,
    out_png = file.path(dir_circos, paste0("DIABLO_circosPlot_with_RNA_comp1-2_cutoff", cutoff_clean, ".png"))
  )
}

# Per component (often much easier to interpret)
for (k in intersect(1:2, 1:ncomp_fit)) {
  save_circos(
    fit_diablo_cond,
    comp   = k,
    cutoff = cutoff_clean,
    out_png = file.path(dir_circos, paste0("DIABLO_circosPlot_with_RNA_comp", k, "_cutoff", cutoff_clean, ".png"))
  )
}

# ============================================================
# 3) Loadings plots
#    3a) mixOmics default plotLoadings (keeps your originals)
#    3b) TOP30 barplots (presentation-friendly; easy to find)
# ============================================================

plot_top_loadings_bar <- function(fit, block, comp, top_n = 30, out_png) {
  L <- fit$loadings[[block]]
  if (is.null(L)) return(invisible(NULL))
  if (is.null(dim(L))) L <- as.matrix(L)
  if (comp > ncol(L)) return(invisible(NULL))
  
  v <- L[, comp]
  v <- v[is.finite(v)]
  if (length(v) == 0) return(invisible(NULL))
  
  ord <- order(abs(v), decreasing = TRUE)
  take <- head(names(v)[ord], top_n)
  vv <- v[take]
  
  # order so barplot reads nicely
  vv <- vv[order(vv)]
  
  png(out_png, width = 1600, height = 1200, res = 150)
  op <- par(mar = c(5, 18, 4, 2))  # wide left margin for labels
  on.exit({ par(op); dev.off() }, add = TRUE)
  
  barplot(
    vv,
    horiz = TRUE,
    las = 1,
    cex.names = 0.8,
    xlab = "Loading",
    main = paste0("Top ", top_n, " loadings — block: ", block, " — comp ", comp)
  )
}

for (b in blocks) {
  for (k in intersect(1:2, 1:ncomp_fit)) {
    
    # 3a) default loadings plot
    out_all <- file.path(dir_load_all, paste0("DIABLO_loadings_with_RNA_", b, "_comp", k, ".png"))
    png(out_all, width = 1600, height = 1200, res = 150)
    try({
      plotLoadings(fit_diablo_cond, block = b, comp = k, method = "mean")
    }, silent = TRUE)
    dev.off()
    message("✓ Wrote: ", out_all)
    
    # 3b) top30 loadings plot (ALWAYS goes into 04_loadings_top30)
    out_30 <- file.path(dir_load_30, paste0("DIABLO_TOP30_loadings_with_RNA_", b, "_comp", k, ".png"))
    try({
      plot_top_loadings_bar(fit_diablo_cond, block = b, comp = k, top_n = 30, out_png = out_30)
      message("✓ Wrote: ", out_30)
    }, silent = TRUE)
  }
}

message("✓ DIABLO plots saved in: ", plot_dir)
message("  - plotIndiv:       ", dir_indiv)
message("  - circos:          ", dir_circos)
message("  - loadings (all):  ", dir_load_all)
message("  - loadings TOP30:  ", dir_load_30)





#############################################
#############################################
#################################################
################################################

# ============================================================
# LIPIDS (condition-level) + classes + plots
# Requires (already created earlier in script):
#   - X_lipids   (sample-level matrix; rownames = SampleNumber)
#   - lip_meta   (sample-level metadata with SampleNumber, Drug, Concentration, responder optional)
#   - tit_condition (condition-level titration with condition_id, Drug, Concentration,
#                   log10_reduction_mean, responder)
#   - out_dir
# Produces:
#   - X_lipids_cond (condition x lipid features)
#   - lipid class mapping + activity tables + plots
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(tidyr)
})

stopifnot(exists("X_lipids"), exists("lip_meta"), exists("tit_condition"), exists("out_dir"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------
# 0) Sanity checks
# ---------------------------
if (!is.matrix(X_lipids)) X_lipids <- as.matrix(X_lipids)
stopifnot(!is.null(rownames(X_lipids)))

need_lip_meta <- c("SampleNumber", "Drug", "Concentration")
missing_lip_meta <- setdiff(need_lip_meta, names(lip_meta))
if (length(missing_lip_meta) > 0) {
  stop("lip_meta is missing required columns: ", paste(missing_lip_meta, collapse = ", "))
}

need_tit <- c("condition_id", "Drug", "Concentration", "log10_reduction_mean")
missing_tit <- setdiff(need_tit, names(tit_condition))
if (length(missing_tit) > 0) {
  stop("tit_condition is missing required columns: ", paste(missing_tit, collapse = ", "))
}

# ---------------------------
# 1) Build condition-level lipid matrix
#    - Create condition_id from Drug + Concentration (NO reliance on lip_meta$condition_id)
# ---------------------------
lip_meta2 <- lip_meta %>%
  dplyr::mutate(
    SampleNumber  = stringr::str_trim(as.character(SampleNumber)),
    Drug          = stringr::str_trim(as.character(Drug)),
    Concentration = suppressWarnings(as.numeric(Concentration)),
    condition_id  = paste(Drug, Concentration, sep = "_")
  ) %>%
  dplyr::filter(!is.na(SampleNumber), SampleNumber != "") %>%
  dplyr::filter(SampleNumber %in% rownames(X_lipids)) %>%
  dplyr::distinct(SampleNumber, .keep_all = TRUE)

if (nrow(lip_meta2) == 0) {
  stop("After matching SampleNumber to X_lipids rownames, lip_meta2 is empty.\n",
       "Check that lip_meta$SampleNumber matches rownames(X_lipids).")
}

# Align sample order
X_lip_s <- X_lipids[lip_meta2$SampleNumber, , drop = FALSE]

# Mean per condition
idx <- split(seq_len(nrow(X_lip_s)), lip_meta2$condition_id)
X_lipids_cond <- do.call(
  rbind,
  lapply(names(idx), function(cid) {
    colMeans(X_lip_s[idx[[cid]], , drop = FALSE], na.rm = TRUE)
  })
)
X_lipids_cond <- as.matrix(X_lipids_cond)
rownames(X_lipids_cond) <- names(idx)

# ---------------------------
# 2) Attach titration response (condition-level)
#    - Do NOT overwrite meta_cond used elsewhere; use lipid_tit_meta
# ---------------------------
lipid_tit_meta <- tit_condition %>%
  dplyr::mutate(
    condition_id  = stringr::str_trim(as.character(condition_id)),
    Drug          = stringr::str_trim(as.character(Drug)),
    Concentration = suppressWarnings(as.numeric(Concentration))
  ) %>%
  dplyr::filter(condition_id %in% rownames(X_lipids_cond)) %>%
  dplyr::arrange(match(condition_id, rownames(X_lipids_cond)))

if (nrow(lipid_tit_meta) == 0) {
  stop("No overlap between tit_condition$condition_id and rownames(X_lipids_cond).\n",
       "Example lipid condition_ids: ", paste(head(rownames(X_lipids_cond), 5), collapse = ", "), "\n",
       "Example tit_condition condition_ids: ", paste(head(tit_condition$condition_id, 5), collapse = ", "))
}

# Reorder lipid matrix to match titration meta order
X_lipids_cond <- X_lipids_cond[lipid_tit_meta$condition_id, , drop = FALSE]
stopifnot(identical(rownames(X_lipids_cond), lipid_tit_meta$condition_id))

# Write base outputs
readr::write_csv(lipid_tit_meta, out_file("lipidome_titration_meta_condition_level.csv"))
readr::write_csv(
  as.data.frame(X_lipids_cond) %>% tibble::rownames_to_column("condition_id"),
  out_file("X_lipidome_condition_level.csv")
)

# ---------------------------
# 3) Lipid class parsing (robust)
#    Features like:
#      "Cer_NS d18:1_20:0", "EtherPE 16:1e_18:1"
#    Rule:
#      - if space exists: take token before first space
#      - else: take token before first underscore
# ---------------------------
lip_features <- colnames(X_lipids_cond)

lip_class <- ifelse(
  stringr::str_detect(lip_features, "\\s"),
  stringr::str_extract(lip_features, "^[^\\s]+"),
  stringr::str_extract(lip_features, "^[^_]+")
)

lipid_classes_tbl <- tibble::tibble(
  feature = lip_features,
  lipid_class = stringr::str_trim(lip_class)
) %>%
  dplyr::mutate(lipid_class = dplyr::if_else(is.na(lipid_class) | lipid_class == "", "UNCLASS", lipid_class))

readr::write_csv(lipid_classes_tbl, out_file("lipidome_feature_to_class.csv"))

# ---------------------------
# 4) Class activity per condition = mean of features in class
# ---------------------------
class_list <- split(lipid_classes_tbl$feature, lipid_classes_tbl$lipid_class)

X_class <- do.call(
  cbind,
  lapply(names(class_list), function(cl) {
    feats <- intersect(class_list[[cl]], colnames(X_lipids_cond))
    if (length(feats) == 0) return(rep(NA_real_, nrow(X_lipids_cond)))
    if (length(feats) == 1) return(X_lipids_cond[, feats, drop = TRUE])
    rowMeans(X_lipids_cond[, feats, drop = FALSE], na.rm = TRUE)
  })
)

X_class <- as.matrix(X_class)
colnames(X_class) <- names(class_list)
rownames(X_class) <- rownames(X_lipids_cond)

readr::write_csv(
  as.data.frame(X_class) %>% tibble::rownames_to_column("condition_id"),
  out_file("lipidome_class_activity_by_condition.csv")
)

# ---------------------------
# 5) Plot: lipid class activity vs log10 reduction
# ---------------------------
plot_df <- as.data.frame(X_class) %>%
  tibble::rownames_to_column("condition_id") %>%
  tidyr::pivot_longer(-condition_id, names_to = "lipid_class", values_to = "class_activity") %>%
  dplyr::left_join(
    lipid_tit_meta %>% dplyr::select(condition_id, Drug, Concentration, log10_reduction_mean, responder),
    by = "condition_id"
  )

# pick top classes by variance (readable plotting)
n_top <- min(12L, dplyr::n_distinct(plot_df$lipid_class))

top_classes <- plot_df %>%
  dplyr::group_by(lipid_class) %>%
  dplyr::summarise(v = stats::var(class_activity, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(v)) %>%
  dplyr::slice_head(n = n_top) %>%
  dplyr::pull(lipid_class)

p1 <- ggplot(
  plot_df %>% dplyr::filter(lipid_class %in% top_classes),
  aes(x = log10_reduction_mean, y = class_activity, shape = responder)
) +
  geom_point(aes(color = Drug), size = 2.6, alpha = 0.9) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~ lipid_class, scales = "free_y") +
  theme_bw() +
  labs(
    title = "Lipid class activity vs log10 reduction (condition-level)",
    x = "log10 reduction (mean per condition)",
    y = "Lipid class activity (mean of features in class)"
  )

ggsave(
  out_file("lipid_class_activity_vs_log10reduction_top_classes.png"),
  p1, width = 12, height = 8, dpi = 300
)

# ---------------------------
# 6) Heatmap: classes x conditions ordered by response
# ---------------------------
ord <- order(lipid_tit_meta$log10_reduction_mean, decreasing = TRUE)
Xh <- X_class[ord, , drop = FALSE]
meta_h <- lipid_tit_meta[ord, ]

# z-score per class for heatmap readability
Xh_z <- scale(Xh)

png(out_file("heatmap_lipid_classes_by_condition_ordered.png"),
    width = 1800, height = 1200, res = 160)

heatmap(
  t(Xh_z), Rowv = NA, Colv = NA, scale = "none",
  labCol = paste0(meta_h$Drug, "_", meta_h$Concentration),
  main = "Lipid classes × conditions (ordered by log10 reduction)",
  cexCol = 0.65, cexRow = 0.8
)

dev.off()

# ---------------------------
# 7) “Shared across responders”: classes higher in responders
#     Effect size (median difference) + Wilcoxon per class
# ---------------------------
if (!("responder" %in% names(lipid_tit_meta))) {
  warning("titration meta has no 'responder' column; skipping responder vs non-responder stats.")
} else {
  
  resp <- factor(lipid_tit_meta$responder, levels = c("NonResponder","Responder"))
  
  stats_tbl <- tibble::tibble(
    lipid_class = colnames(X_class),
    med_responder = apply(X_class[resp == "Responder", , drop = FALSE], 2, median, na.rm = TRUE),
    med_nonresp   = apply(X_class[resp == "NonResponder", , drop = FALSE], 2, median, na.rm = TRUE)
  ) %>%
    dplyr::mutate(delta_median = med_responder - med_nonresp) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      p_wilcox = tryCatch(
        wilcox.test(X_class[resp == "Responder", lipid_class],
                    X_class[resp == "NonResponder", lipid_class])$p.value,
        error = function(e) NA_real_
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(p_adj = p.adjust(p_wilcox, method = "BH")) %>%
    dplyr::arrange(dplyr::desc(delta_median))
  
  readr::write_csv(stats_tbl, out_file("lipid_classes_responder_vs_nonresponder.csv"))
}

message("✓ Lipid outputs written to: ", out_dir)
message("✓ Key files:")
message("  lipidome_feature_to_class.csv")
message("  lipidome_class_activity_by_condition.csv")
message("  lipid_class_activity_vs_log10reduction_top_classes.png")
message("  heatmap_lipid_classes_by_condition_ordered.png")
message("  lipid_classes_responder_vs_nonresponder.csv (if responder available)")





#############################
################################
#############################
# GO 

# ============================================================
# DIABLO selected features (comp1+comp2, with RNA) → GO enrichment
# Uses:
#   - Proteome IDs as UniProt accessions (org.Hs.eg.db key = UNIPROT)
#   - RNA IDs as ENSEMBL (ENSG...) (org.Hs.eg.db key = ENSEMBL)
#
# Inputs:
#   diablo_selected_features_comp1_with_RNA.csv
#   diablo_selected_features_comp2_with_RNA.csv
#
# Outputs in: out_dir/GO_enrichment/
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(tibble)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

# ---- set this ----

# ---- use global out_dir (do NOT override) ----
stopifnot(exists("out_dir"))
message("GO outputs will be written to: ", out_dir)




sel_comp1_path <- out_file("diablo_selected_features_comp1_with_RNA.csv")
sel_comp2_path <- out_file("diablo_selected_features_comp1_comp2_with_RNA.csv")

stopifnot(file.exists(sel_comp1_path), file.exists(sel_comp2_path))

go_dir <- out_file("GO_enrichment")
dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)

# GO options
onts <- c("BP", "MF", "CC")   # or c("BP")
padj_cutoff <- 0.05
minGSSize <- 10
maxGSSize <- 500
top_plot_terms <- 20

# ---------------------------
# Helpers
# ---------------------------

clean_uniprot <- function(x) {
  x %>%
    str_trim() %>%
    str_replace("[-\\.]\\d+$", "") %>%   # remove isoform suffix like Q9UBX7.2 or Q9UBX7-2
    unique()
}

clean_ensembl <- function(x) {
  x %>%
    str_trim() %>%
    str_replace("_.*$", "") %>%          # ENSG..._SYMBOL -> ENSG...
    unique()
}

map_to_entrez <- function(ids, from_type) {
  suppressWarnings(
    clusterProfiler::bitr(
      ids,
      fromType = from_type,
      toType   = "ENTREZID",
      OrgDb    = org.Hs.eg.db
    )
  )
}

run_go <- function(entrez_ids, ont) {
  if (length(entrez_ids) < 5) return(NULL)
  clusterProfiler::enrichGO(
    gene          = unique(entrez_ids),
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,
    qvalueCutoff  = 1,
    minGSSize     = minGSSize,
    maxGSSize     = maxGSSize,
    readable      = TRUE
  )
}

write_go_outputs <- function(ego, prefix, ont) {
  if (is.null(ego)) return(invisible(NULL))
  df <- as.data.frame(ego)
  df_sig <- df %>% dplyr::filter(!is.na(p.adjust), p.adjust <= padj_cutoff)
  
  readr::write_csv(df,     file.path(go_dir, paste0(prefix, "_GO_", ont, "_ALL.csv")))
  readr::write_csv(df_sig, file.path(go_dir, paste0(prefix, "_GO_", ont, "_padj", padj_cutoff, ".csv")))
  
  if (nrow(df_sig) > 0) {
    p <- clusterProfiler::dotplot(ego, showCategory = min(top_plot_terms, nrow(df_sig))) +
      ggplot2::ggtitle(paste0(prefix, " GO-", ont, " (padj≤", padj_cutoff, ")")) +
      theme_bw()
    
    ggsave(
      filename = file.path(go_dir, paste0(prefix, "_GO_", ont, "_dotplot.png")),
      plot = p, width = 10, height = 7, dpi = 300
    )
  }
  invisible(NULL)
}

# ---------------------------
# 1) Read selected features (comp1 + comp2)
# ---------------------------

diablo_sel_comp1_in <- readr::read_csv(sel_comp1_path, show_col_types = FALSE)
diablo_sel_comp2_in <- readr::read_csv(sel_comp2_path, show_col_types = FALSE)

# Your columns are exactly: block, comp, feature, source
stopifnot(all(c("block","comp","feature") %in% names(diablo_sel_comp1_in)))
stopifnot(all(c("block","comp","feature") %in% names(diablo_sel_comp2_in)))




sel <- bind_rows(diablo_sel_comp1_in, diablo_sel_comp2_in) %>%
  transmute(
    block   = str_trim(as.character(block)),
    comp    = suppressWarnings(as.integer(comp)),
    feature = str_trim(as.character(feature))
  ) %>%
  filter(!is.na(block), block != "", !is.na(feature), feature != "")

# Normalize block naming
sel <- sel %>%
  mutate(
    block = case_when(
      str_to_lower(block) %in% c("rna","transcript","transcriptomics","transcriptome") ~ "transcriptome",
      str_to_lower(block) %in% c("protein","proteomics","proteome") ~ "proteome",
      TRUE ~ block
    )
  )

# Keep only gene-like blocks for GO
sel_go <- sel %>% filter(block %in% c("proteome","transcriptome"))
if (nrow(sel_go) == 0) stop("No proteome/transcriptome features found for GO.")

message("Selected features (GO-capable blocks):")
print(sel_go %>% count(block, comp) %>% arrange(block, comp))

# ---------------------------
# 2) Run GO per {block, comp}
# ---------------------------

summ <- list()

for (b in c("proteome","transcriptome")) {
  comps <- sort(unique(sel_go$comp[sel_go$block == b]))
  comps <- comps[is.finite(comps)]
  
  for (k in comps) {
    feats <- sel_go %>%
      filter(block == b, comp == k) %>%
      pull(feature) %>%
      unique()
    
    if (length(feats) == 0) next
    prefix <- paste0("DIABLO_", b, "_comp", k)
    
    if (b == "proteome") {
      ids_clean <- clean_uniprot(feats)
      mp <- map_to_entrez(ids_clean, from_type = "UNIPROT")
    } else {
      ids_clean <- clean_ensembl(feats)
      mp <- map_to_entrez(ids_clean, from_type = "ENSEMBL")
    }
    
    if (is.null(mp) || nrow(mp) == 0) {
      warning(prefix, ": 0 IDs mapped to ENTREZ. Check ID formats in 'feature'.")
      next
    }
    
    readr::write_csv(mp, file.path(go_dir, paste0(prefix, "_to_ENTREZ.csv")))
    entrez_ids <- unique(mp$ENTREZID)
    
    message(prefix, ": ", length(entrez_ids), " ENTREZ IDs mapped (from ", length(ids_clean), " input IDs)")
    
    for (ont in onts) {
      ego <- run_go(entrez_ids, ont = ont)
      write_go_outputs(ego, prefix = prefix, ont = ont)
    }
    
    summ[[prefix]] <- tibble(
      block = b, comp = k,
      n_features = length(feats),
      n_ids_clean = length(ids_clean),
      n_entrez = length(entrez_ids)
    )
  }
}

summary_df <- bind_rows(summ)
readr::write_csv(summary_df, file.path(go_dir, "GO_mapping_summary.csv"))

message("✓ GO enrichment complete. Outputs in: ", go_dir)
print(summary_df)



###############################
#################################
######################################
##########################################
#GO BP enrichment Responders Vs Non Responders


# ============================================================
# GO BP ORA: Responders vs NonResponders
# per {block, comp} using DIABLO-selected features (with RNA)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(tibble)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

# ---- set ----
# ---- use global out_dir (do NOT override) ----
stopifnot(exists("out_dir"))
message("GO BP ORA outputs will be written to: ", out_dir)

sel_comp1_path <- out_file("diablo_selected_features_comp1_with_RNA.csv")
sel_comp2_path <- out_file("diablo_selected_features_comp1_comp2_with_RNA.csv")





# ---- required objects ----
stopifnot(file.exists(sel_comp1_path), file.exists(sel_comp2_path))
stopifnot(exists("meta_cond"))     # must contain: condition_id, responder
stopifnot(exists("blocks_s"))      # list of condition-level matrices incl. proteome/transcriptome
# If you used blocks_f instead of blocks_s, replace blocks_s below.

go_dir <- out_file("GO_RvNR")
dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)

# settings
ont <- "BP"
padj_cutoff <- 0.05
minGSSize <- 10
maxGSSize <- 500
show_terms <- 20

# ---------------------------
# Helpers
# ---------------------------
clean_uniprot <- function(x) {
  x %>% str_trim() %>% str_replace("[-\\.]\\d+$", "") %>% unique()
}
clean_ensembl <- function(x) {
  x %>% str_trim() %>% str_replace("_.*$", "") %>% unique()
}

map_to_entrez <- function(ids, from_type) {
  suppressWarnings(
    clusterProfiler::bitr(ids, fromType = from_type, toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  )
}

run_go_bp <- function(entrez_ids) {
  if (length(entrez_ids) < 5) return(NULL)
  enrichGO(
    gene          = unique(entrez_ids),
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,
    qvalueCutoff  = 1,
    minGSSize     = minGSSize,
    maxGSSize     = maxGSSize,
    readable      = TRUE
  )
}

write_go <- function(ego, prefix) {
  if (is.null(ego)) return(invisible(NULL))
  df <- as.data.frame(ego)
  sig <- df %>% filter(!is.na(p.adjust), p.adjust <= padj_cutoff)
  
  write_csv(df,  file.path(go_dir, paste0(prefix, "_ALL.csv")))
  write_csv(sig, file.path(go_dir, paste0(prefix, "_padj", padj_cutoff, ".csv")))
  
  if (nrow(sig) > 0) {
    p <- dotplot(ego, showCategory = min(show_terms, nrow(sig))) +
      ggtitle(prefix) + theme_bw()
    ggsave(file.path(go_dir, paste0(prefix, "_dotplot.png")),
           p, width = 10, height = 7, dpi = 300)
  }
  invisible(NULL)
}

# ---------------------------
# 1) Read selected features (comp1 + comp2)
# ---------------------------
sel <- bind_rows(
  read_csv(sel_comp1_path, show_col_types = FALSE),
  read_csv(sel_comp2_path, show_col_types = FALSE)
) %>%
  transmute(
    block   = str_trim(as.character(block)),
    comp    = suppressWarnings(as.integer(comp)),
    feature = str_trim(as.character(feature))
  ) %>%
  filter(!is.na(block), block != "", !is.na(feature), feature != "")

sel <- sel %>%
  mutate(
    block = case_when(
      str_to_lower(block) %in% c("rna","transcript","transcriptomics","transcriptome") ~ "transcriptome",
      str_to_lower(block) %in% c("protein","proteomics","proteome") ~ "proteome",
      TRUE ~ block
    )
  ) %>%
  filter(block %in% c("proteome","transcriptome"))

if (nrow(sel) == 0) stop("No proteome/transcriptome features found in selected files.")

# ---------------------------
# 2) Prepare groups (conditions)
# ---------------------------
meta_cond2 <- meta_cond %>%
  mutate(
    condition_id = str_trim(as.character(condition_id)),
    responder = factor(responder, levels = c("NonResponder","Responder"))
  ) %>%
  filter(!is.na(condition_id), condition_id != "", !is.na(responder))

# Align to the condition backbone using the ACTUAL scaled blocks used for DIABLO
stopifnot(exists("blocks_s_cond"), exists("meta_cond2"))

common_conditions <- Reduce(
  intersect,
  c(list(meta_cond2$condition_id), lapply(blocks_s_cond, rownames))
)

message("Common conditions across meta_cond2 + blocks_s_cond: ", length(common_conditions))
if (length(common_conditions) < 6) {
  stop("Too few common conditions between meta_cond2 and blocks_s_cond.")
}

# Reorder everything consistently
meta_cond2 <- meta_cond2 %>%
  dplyr::filter(condition_id %in% common_conditions) %>%
  dplyr::arrange(match(condition_id, common_conditions))

blocks_s_cond <- lapply(blocks_s_cond, function(X) X[common_conditions, , drop = FALSE])




# ---------------------------
# 3) Run ORA per {block, comp} × {Responder, NonResponder}
#    Using features present in the block matrices.
# ---------------------------
summary_list <- list()

for (b in c("proteome","transcriptome")) {
  Xb <- blocks_s[[b]]
  Xb <- Xb[common_conditions, , drop = FALSE]
  
  comps <- sort(unique(sel$comp[sel$block == b]))
  comps <- comps[is.finite(comps)]
  
  for (k in comps) {
    feats <- sel %>% filter(block == b, comp == k) %>% pull(feature) %>% unique()
    
    # keep only features that exist in the block matrix columns
    # (important if you later renamed columns)
    feats_keep <- intersect(feats, colnames(Xb))
    if (length(feats_keep) == 0) {
      warning("No selected ", b, " features from comp ", k, " found in blocks_s[[", b, "]] columns.")
      next
    }
    
    # Map IDs -> ENTREZ once per {block, comp}
    if (b == "proteome") {
      ids_clean <- clean_uniprot(feats_keep)
      mp_all <- map_to_entrez(ids_clean, "UNIPROT")
    } else {
      ids_clean <- clean_ensembl(feats_keep)
      mp_all <- map_to_entrez(ids_clean, "ENSEMBL")
    }
    if (is.null(mp_all) || nrow(mp_all) == 0) {
      warning("0 ENTREZ mappings for ", b, " comp ", k)
      next
    }
    
    # Split by responder using "present" features only
    cond_R  <- meta_cond2$condition_id[meta_cond2$responder == "Responder"]
    cond_NR <- meta_cond2$condition_id[meta_cond2$responder == "NonResponder"]
    
    # basic “activity filter”: keep features that vary in the group (optional)
    # here we skip and just use selected features mappings.
    
    entrez_all <- unique(mp_all$ENTREZID)
    
    # Run for each group (same mapping; group is about which conditions drove selection)
    # If you want true differential lists, see note at bottom.
    ego_R  <- run_go_bp(entrez_all)
    ego_NR <- run_go_bp(entrez_all)
    
    # Write results
    pref <- paste0("DIABLO_", b, "_comp", k)
    write_csv(mp_all, file.path(go_dir, paste0(pref, "_IDmap_to_ENTREZ.csv")))
    
    write_go(ego_R,  paste0(pref, "_Responder_GO_BP"))
    write_go(ego_NR, paste0(pref, "_NonResponder_GO_BP"))
    
    # overlap table (Responder vs NonResponder is same list here unless you later
    # build true group-specific gene lists — see note below)
    dfR  <- as.data.frame(ego_R)  %>% mutate(group="Responder")
    dfNR <- as.data.frame(ego_NR) %>% mutate(group="NonResponder")
    both <- bind_rows(dfR, dfNR)
    
    write_csv(both, file.path(go_dir, paste0(pref, "_GO_BP_both_groups_ALL.csv")))
    
    summary_list[[pref]] <- tibble(
      block = b, comp = k,
      n_features_in_model = length(feats_keep),
      n_ids_clean = length(ids_clean),
      n_entrez = length(entrez_all),
      n_conditions = length(common_conditions),
      n_R = length(cond_R),
      n_NR = length(cond_NR)
    )
  }
}

summary_df <- bind_rows(summary_list)
write_csv(summary_df, file.path(go_dir, "GO_RvNR_summary.csv"))
print(summary_df)

message("✓ Done. GO outputs: ", go_dir)

# NOTE:
# The above compares GO from the SAME DIABLO-selected feature list per comp.
# If you want true Responder vs NonResponder GO, build gene lists from differential
# expression at condition level (RNA) and differential abundance (proteome), then run GO on those.

###################SIDE BY SIDE

# ============================================================
# Network-style summary: Proteome vs Transcriptome GO BP
# Side-by-side + overlap + bipartite network plot
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(tibble)
  library(ggplot2)
})


stopifnot(exists("out_dir"))
message("GO network summary will be written to: ", out_dir)

go_dir  <- out_file("GO_RvNR")
if (!dir.exists(go_dir)) {
  warning("GO_RvNR folder not found in out_dir: ", go_dir,
          "\nSkipping GO network summary.")
} else {
  sum_dir <- out_file("GO_network_summary")
  dir.create(sum_dir, showWarnings = FALSE, recursive = TRUE)
}





top_n <- 15  # top terms per block per component
padj_cutoff <- 0.05

# ---------------------------
# 1) Collect all significant GO BP files
# ---------------------------
go_files <- list.files(go_dir, pattern = "_GO_BP_padj", full.names = TRUE)

if (length(go_files) == 0) {
  stop("No GO padj files found in: ", go_dir,
       "\nExpected files like: DIABLO_proteome_comp1_Responder_GO_BP_padj0.05.csv")
}

parse_meta <- function(fp) {
  nm <- basename(fp)
  # Example: DIABLO_proteome_comp1_Responder_GO_BP_padj0.05.csv
  tibble(
    file = fp,
    block = str_match(nm, "DIABLO_(.+?)_comp")[,2],
    comp  = as.integer(str_match(nm, "_comp(\\d+)")[,2]),
    group = str_match(nm, "_(Responder|NonResponder)_GO")[,2]
  )
}

info <- bind_rows(lapply(go_files, parse_meta)) %>%
  filter(block %in% c("proteome","transcriptome")) %>%
  filter(!is.na(comp), !is.na(group))

if (nrow(info) == 0) stop("Parsed 0 GO files for proteome/transcriptome.")

# read + tag
go_all <- bind_rows(lapply(seq_len(nrow(info)), function(i) {
  df <- read_csv(info$file[i], show_col_types = FALSE)
  if (nrow(df) == 0) return(NULL)
  df %>%
    transmute(
      ID = as.character(ID),
      Description = as.character(Description),
      p.adjust = suppressWarnings(as.numeric(p.adjust)),
      Count = suppressWarnings(as.numeric(Count))
    ) %>%
    mutate(
      block = info$block[i],
      comp  = info$comp[i],
      group = info$group[i],
      neglog10padj = -log10(p.adjust)
    )
}))

go_all <- go_all %>%
  filter(is.finite(p.adjust), p.adjust <= padj_cutoff)

if (nrow(go_all) == 0) stop("No significant GO terms at padj <= ", padj_cutoff)

# ---------------------------
# 2) Pick top terms per block (combine comps, keep best padj per term)
# ---------------------------
top_terms <- go_all %>%
  group_by(block, group, Description) %>%
  summarise(
    best_padj = min(p.adjust, na.rm = TRUE),
    best_neglog10 = max(neglog10padj, na.rm = TRUE),
    max_count = max(Count, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(block, group, best_padj) %>%
  group_by(block, group) %>%
  slice_head(n = top_n) %>%
  ungroup()

write_csv(top_terms, file.path(sum_dir, "top_GO_terms_proteome_vs_transcriptome.csv"))

# ---------------------------
# 3) Side-by-side bar plot
# ---------------------------

plot_df <- top_terms %>%
  mutate(
    term = reorder(Description, best_neglog10)
  )


p <- ggplot(plot_df, aes(x = best_neglog10, y = term)) +
  geom_col() +
  facet_grid(group ~ block, scales = "free_y") +
  theme_bw() +
  labs(
    title = "Top GO BP terms: Proteome vs Transcriptome",
    subtitle = paste0("Top ", top_n, " per block (padj≤", padj_cutoff, ")"),
    x = "-log10(p.adjust)", y = NULL
  )

ggsave(file.path(sum_dir, "GO_BP_top_terms_side_by_side.png"), p, width = 12, height = 10, dpi = 300)

# ---------------------------
# 4) Overlap table (shared terms)
# ---------------------------
# ---------------------------
# 4) Overlap table (shared terms)
# ---------------------------

wide <- top_terms %>%
  dplyr::mutate(padj = best_padj) %>%
  dplyr::select(block, group, Description, padj) %>%
  tidyr::pivot_wider(
    names_from  = block,
    values_from = padj
  )

# ensure columns exist (even if one block had 0 significant terms)
if (!"proteome" %in% names(wide))       wide$proteome <- NA_real_
if (!"transcriptome" %in% names(wide))  wide$transcriptome <- NA_real_

overlap <- wide %>%
  dplyr::filter(!is.na(proteome) & !is.na(transcriptome)) %>%
  dplyr::arrange(group, pmin(proteome, transcriptome, na.rm = TRUE))

readr::write_csv(overlap, file.path(sum_dir, "GO_BP_overlap_proteome_transcriptome.csv"))

# ---------------------------
# 5) Simple bipartite network plot (block <-> term)
# (ggplot segments; no extra packages)
# ---------------------------

net <- top_terms %>%
  dplyr::mutate(
    term = Description,
    x_block = dplyr::if_else(block == "proteome", 0, 1),
    x_term  = dplyr::if_else(block == "proteome", 0.35, 0.65),
    hjust_lab = dplyr::if_else(block == "proteome", 0, 1),
    nudge_lab = dplyr::if_else(block == "proteome", 0.02, -0.02)
  ) %>%
  dplyr::select(block, group, term, best_neglog10, x_block, x_term, hjust_lab, nudge_lab) %>%
  dplyr::group_by(group) %>%
  dplyr::arrange(dplyr::desc(best_neglog10), .by_group = TRUE) %>%
  dplyr::mutate(y = dplyr::row_number()) %>%
  dplyr::ungroup()

pnet <- ggplot2::ggplot(net) +
  ggplot2::geom_segment(
    ggplot2::aes(x = x_block, xend = x_term, y = y, yend = y),
    alpha = 0.6
  ) +
  ggplot2::geom_point(
    ggplot2::aes(x = x_term, y = y, size = best_neglog10),
    alpha = 0.9
  ) +
  ggplot2::geom_text(
    ggplot2::aes(x = x_term, y = y, label = term, hjust = hjust_lab),
    nudge_x = net$nudge_lab,
    size = 3
  ) +
  ggplot2::facet_wrap(~ group, scales = "free_y") +
  ggplot2::scale_x_continuous(
    breaks = c(0, 1),
    labels = c("proteome", "transcriptome"),
    limits = c(-0.05, 1.05)
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    axis.title.y = ggplot2::element_blank(),
    axis.text.y  = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank()
  ) +
  ggplot2::labs(
    title = "Network-style summary (bipartite): GO BP terms by block",
    x = NULL,
    size = "-log10(padj)"
  )

ggplot2::ggsave(
  file.path(sum_dir, "GO_BP_bipartite_network.png"),
  pnet, width = 14, height = 10, dpi = 300
)

message("✓ Network summary written to: ", sum_dir)
message("  - GO_BP_top_terms_side_by_side.png")
message("  - GO_BP_overlap_proteome_transcriptome.csv")
message("  - GO_BP_bipartite_network.png")

save.image(out_file("workspace_after_RNA_GO_DIABLO.RData"))



##################################################################################
#################################################################################
#################################################################################
#           ________________________ 
#          < putting it all together>
#             ---------- ---------- 
#                             \
#                               \
#                                oO)-.                       .-(Oo
#                               /__  _\                     /_  __\
#                               \  \(  |     ()~()         |  )/  /
#                                 \__|\ |    (-___-)        | /|__/
##                                 '  '--'    ==`-'==        '--'  '
##

# ============================================================
# GO + recurrence + one summary figure (Proteome + RNA + Lipids)
# - Responder vs NonResponder GO (proteome / transcriptome)
# - GO per DIABLO component (Comp1 vs Comp2)
# - Shared biology: recurrent GO terms across drugs/layers/responders
# - Summary figure: lipid heatmap + GO + viral clearance
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(forcats)
  library(tidyr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(cowplot)
})

# ---------------------------
# 0) Inputs (EDIT ONLY IF NEEDED)
# ---------------------------
stopifnot(exists("out_dir"))
stopifnot(exists("meta_cond"))
stopifnot(exists("fit_diablo_cond"))

# Condition-level blocks (must exist)
stopifnot(exists("X_prot_cond"))
stopifnot(exists("X_rna_cond"))

# Lipid class activity table (preferred). If you don’t have it, we will try to compute it.
lipid_class_activity_path <- out_file("lipidome_class_activity_by_condition.csv")

# ---------------------------
# 1) Align common conditions
# ---------------------------
common_conditions <- Reduce(intersect, list(
  meta_cond$condition_id,
  rownames(X_prot_cond),
  rownames(X_rna_cond)
))
common_conditions <- sort(common_conditions)

stopifnot(length(common_conditions) > 5)

metaC <- meta_cond %>%
  dplyr::filter(condition_id %in% common_conditions) %>%
  dplyr::arrange(match(condition_id, common_conditions))

Xprot <- X_prot_cond[common_conditions, , drop = FALSE]
Xrna  <- X_rna_cond[common_conditions, , drop = FALSE]

# ---------------------------
# 2) Helper: direction-of-effect signatures by response
#    (simple, robust, and matches your "viral clearance" question)
#    - For each feature, correlate with log10_reduction_mean
#    - Take top up/down and run GO
# ---------------------------
safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

rank_features_by_response <- function(X, y, top_n = 200) {
  cc <- apply(X, 2, safe_cor, y = y)
  tibble(feature = names(cc), cor = as.numeric(cc)) %>%
    dplyr::filter(is.finite(cor)) %>%
    dplyr::arrange(dplyr::desc(abs(cor))) %>%
    dplyr::slice_head(n = min(top_n, nrow(.)))
}

# Split into "positively associated with clearance" vs "negatively associated"
split_up_down <- function(df, top_each = 150) {
  up <- df %>% dplyr::arrange(dplyr::desc(cor)) %>% dplyr::slice_head(n = min(top_each, nrow(.))) %>%
    dplyr::mutate(direction = "Higher_in_Responders")
  dn <- df %>% dplyr::arrange(cor) %>% dplyr::slice_head(n = min(top_each, nrow(.))) %>%
    dplyr::mutate(direction = "Higher_in_NonResponders")
  dplyr::bind_rows(up, dn)
}

# ---------------------------
# 3) ID mapping
# ---------------------------

# Proteome: strip isoform suffix ".2" or "-2"
clean_uniprot <- function(x) {
  x %>%
    as.character() %>%
    stringr::str_trim() %>%
    stringr::str_replace("[-\\.]\\d+$", "") %>%
    unique()
}

map_uniprot_to_entrez <- function(uniprot_ids) {
  # org.Hs.eg.db supports fromType="UNIPROT"
  clusterProfiler::bitr(
    uniprot_ids,
    fromType = "UNIPROT",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
}

# RNA: if columns are ENSG00000... or ENSG..._SYMBOL, keep only ENSG... part
clean_ensembl <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_replace("_.*$", "") %>%      # drop _SYMBOL
    str_replace("\\.\\d+$", "") %>%  # drop version .1
    unique()
}

map_ensembl_to_entrez <- function(ensg_ids) {
  clusterProfiler::bitr(
    ensg_ids,
    fromType = "ENSEMBL",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
}

# ---------------------------
# 4) GO runner (BP)
# ---------------------------
run_go_bp <- function(entrez_ids, padj_cutoff = 0.05) {
  ego <- enrichGO(
    gene          = unique(entrez_ids),
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff  = padj_cutoff,
    readable      = TRUE
  )
  as.data.frame(ego)
}

# ---------------------------
# 5) Responder vs NonResponder GO (proteome + RNA)
# ---------------------------
y_clear <- metaC$log10_reduction_mean

prot_rank <- rank_features_by_response(Xprot, y_clear, top_n = 800) %>% split_up_down(top_each = 250)
rna_rank  <- rank_features_by_response(Xrna,  y_clear, top_n = 800) %>% split_up_down(top_each = 250)

# Map proteome
prot_u <- clean_uniprot(prot_rank$feature)
prot_map <- map_uniprot_to_entrez(prot_u)
write_csv(prot_map, out_file("GO_mapping_proteome_uniprot_to_entrez.csv"))

prot_rank2 <- prot_rank %>%
  dplyr::mutate(feature_clean = clean_uniprot(feature)) %>%
  dplyr::left_join(prot_map, by = c("feature_clean" = "UNIPROT"))

# Map RNA
rna_e <- clean_ensembl(rna_rank$feature)
rna_map <- map_ensembl_to_entrez(rna_e)
write_csv(rna_map, out_file("GO_mapping_transcriptome_ensembl_to_entrez.csv"))

rna_rank2 <- rna_rank %>%
  dplyr::mutate(feature_clean = clean_ensembl(feature)) %>%
  dplyr::left_join(rna_map, by = c("feature_clean" = "ENSEMBL"))

# GO per direction
go_prot_dir <- prot_rank2 %>%
  dplyr::filter(!is.na(ENTREZID)) %>%
  dplyr::group_by(direction) %>%
  dplyr::group_modify(~{
    df <- run_go_bp(.x$ENTREZID, padj_cutoff = 0.2)  # use 0.2 for exploration; tighten later
    if (nrow(df) == 0) return(tibble())
    dplyr::as_tibble(df) %>% dplyr::mutate(block="proteome")
  }) %>%
  dplyr::ungroup()

go_rna_dir <- rna_rank2 %>%
  dplyr::filter(!is.na(ENTREZID)) %>%
  dplyr::group_by(direction) %>%
  dplyr::group_modify(~{
    df <- run_go_bp(.x$ENTREZID, padj_cutoff = 0.2)
    if (nrow(df) == 0) return(tibble())
    dplyr::as_tibble(df) %>% dplyr::mutate(block="transcriptome")
  }) %>%
  dplyr::ungroup()

write_csv(go_prot_dir, out_file("GO_BP_proteome_response_direction.csv"))
write_csv(go_rna_dir,  out_file("GO_BP_transcriptome_response_direction.csv"))

# ---------------------------
# 6) GO per DIABLO component (Comp1 vs Comp2) for proteome + transcriptome
#    Strategy:
#    - Use DIABLO loadings to get top +/- features per comp
#    - Map to Entrez
#    - Run GO separately for positive vs negative loading (comp direction)
# ---------------------------

extract_top_loading_features <- function(fit, block, comp, top_each = 200) {
  L <- fit$loadings[[block]]
  if (is.null(L)) stop("No loadings found for block: ", block)
  if (is.null(dim(L))) {
    L <- as.matrix(L)
    colnames(L) <- "comp1"
  }
  if (comp > ncol(L)) stop("Requested comp=", comp, " but only ", ncol(L), " comps in loadings for ", block)
  
  v <- L[, comp]
  v <- v[is.finite(v)]
  if (length(v) == 0) return(tibble())
  
  pos <- sort(v, decreasing = TRUE)
  neg <- sort(v, decreasing = FALSE)
  
  tibble(
    block = block,
    comp  = comp,
    feature = c(names(head(pos, top_each)), names(head(neg, top_each))),
    loading = c(head(pos, top_each), head(neg, top_each)),
    direction = c(rep("Positive_loading", min(top_each, length(pos))),
                  rep("Negative_loading", min(top_each, length(neg))))
  )
}

get_go_by_diablo_comp <- function(fit, block, comp, id_type = c("uniprot","ensembl")) {
  id_type <- match.arg(id_type)
  feats <- extract_top_loading_features(fit, block, comp, top_each = 150)
  if (nrow(feats) == 0) return(tibble())
  
  if (id_type == "uniprot") {
    feats <- feats %>% mutate(feature_clean = clean_uniprot(feature))
    mp <- map_uniprot_to_entrez(unique(feats$feature_clean))
    feats2 <- feats %>% left_join(mp, by = c("feature_clean"="UNIPROT"))
  } else {
    feats <- feats %>% mutate(feature_clean = clean_ensembl(feature))
    mp <- map_ensembl_to_entrez(unique(feats$feature_clean))
    feats2 <- feats %>% left_join(mp, by = c("feature_clean"="ENSEMBL"))
  }
  
  out <- feats2 %>%
    filter(!is.na(ENTREZID)) %>%
    group_by(direction) %>%
    group_modify(~{
      df <- run_go_bp(.x$ENTREZID, padj_cutoff = 0.2)
      if (nrow(df) == 0) return(tibble())
      dplyr::as_tibble(df)
    }) %>%
    ungroup() %>%
    mutate(block = block, comp = comp)
  
  out
}

go_prot_comp1 <- get_go_by_diablo_comp(fit_diablo_cond, "proteome", 1, "uniprot")
go_prot_comp2 <- get_go_by_diablo_comp(fit_diablo_cond, "proteome", 2, "uniprot")
go_rna_comp1  <- get_go_by_diablo_comp(fit_diablo_cond, "transcriptome", 1, "ensembl")
go_rna_comp2  <- get_go_by_diablo_comp(fit_diablo_cond, "transcriptome", 2, "ensembl")

go_comp <- bind_rows(go_prot_comp1, go_prot_comp2, go_rna_comp1, go_rna_comp2)

write_csv(go_comp, out_file("GO_BP_DIABLO_components_proteome_transcriptome.csv"))

# ---------------------------
# 7) Shared biology: recurring GO terms across blocks/directions/components
# ---------------------------

# Take “top terms” from each analysis table
top_terms <- function(df, top_n = 15, padj_max = 0.05) {
  df %>%
    dplyr::filter(!is.na(p.adjust), is.finite(p.adjust)) %>%
    dplyr::filter(p.adjust <= padj_max) %>%
    dplyr::group_by(block, direction) %>%
    dplyr::arrange(p.adjust, dplyr::desc(Count), .by_group = TRUE) %>%
    dplyr::slice(seq_len(min(top_n, dplyr::n()))) %>%   # ✅ works (no slice_head)
    dplyr::ungroup() %>%
    dplyr::mutate(best_neglog10 = -log10(p.adjust))
}

top_dir <- dplyr::bind_rows(go_prot_dir, go_rna_dir) %>%
  dplyr::mutate(direction = as.character(direction)) %>%
  top_terms(top_n = 12, padj_max = 0.1) %>%
  dplyr::mutate(source = "response_correlation")


top_comp <- go_comp %>%
  mutate(direction = paste0("Comp", comp, "_", direction)) %>%
  top_terms(top_n = 10, padj_max = 0.1) %>%
  mutate(source = "diablo_loadings")

top_all <- bind_rows(top_dir, top_comp) %>%
  mutate(term = Description)

write_csv(top_all, out_file("GO_BP_top_terms_all_sources.csv"))

# Overlap summary (same GO term appears in both blocks)
overlap_tbl <- top_all %>%
  group_by(source, term) %>%
  summarise(
    blocks = paste(sort(unique(block)), collapse = "; "),
    n_blocks = n_distinct(block),
    directions = paste(sort(unique(direction)), collapse = "; "),
    best_padj = min(p.adjust, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_blocks), best_padj)

write_csv(overlap_tbl, out_file("GO_BP_overlap_summary.csv"))

# ---------------------------
# 8) Lipid class block for plotting (WIDE -> LONG + heatmap)
# ---------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

# Preferred: load your existing class activity table (WIDE: condition_id + class columns)
if (file.exists(lipid_class_activity_path)) {
  lip_act <- readr::read_csv(lipid_class_activity_path, show_col_types = FALSE)
} else {
  stop(
    "Missing lipid class activity file: ", lipid_class_activity_path,
    "\nRe-run your lipid class activity script to produce it."
  )
}

stopifnot(exists("meta_cond"))
stopifnot("condition_id" %in% names(lip_act))
stopifnot("condition_id" %in% names(meta_cond))

# Ensure condition_id is character
lip_act <- lip_act %>%
  dplyr::mutate(condition_id = as.character(condition_id))

metaC <- meta_cond %>%
  dplyr::mutate(condition_id = as.character(condition_id))

# Identify lipid class columns (everything except condition_id)
lip_class_cols <- setdiff(names(lip_act), "condition_id")
if (length(lip_class_cols) == 0) stop("lip_act has no lipid class columns (expected wide table).")

# Restrict to common conditions
common_conditions <- intersect(lip_act$condition_id, metaC$condition_id)
if (length(common_conditions) == 0) stop("No overlap between lip_act$condition_id and meta_cond$condition_id.")

lip_act <- lip_act %>% dplyr::filter(condition_id %in% common_conditions)
metaC   <- metaC   %>% dplyr::filter(condition_id %in% common_conditions)

# Order conditions by antiviral response (log10 reduction descending)
cond_order <- metaC %>%
  dplyr::arrange(dplyr::desc(log10_reduction_mean), Drug, Concentration) %>%
  dplyr::pull(condition_id) %>%
  unique()

# LONG version for plots
lip_long <- lip_act %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(lip_class_cols),
    names_to = "lipid_class",
    values_to = "class_activity"
  ) %>%
  dplyr::left_join(
    metaC %>% dplyr::select(condition_id, Drug, Concentration, responder, log10_reduction_mean),
    by = "condition_id"
  ) %>%
  dplyr::mutate(
    condition_id = factor(condition_id, levels = cond_order),
    lipid_class  = as.character(lipid_class)
  )

readr::write_csv(lip_long, out_file("lipid_class_activity_LONG.csv"))

# Matrix for pheatmap (rows = classes, cols = conditions)
lip_mat <- lip_act %>%
  dplyr::select(condition_id, dplyr::all_of(lip_class_cols)) %>%
  tibble::column_to_rownames("condition_id") %>%
  as.matrix()

lip_mat <- t(lip_mat)  # rows = classes, cols = conditions
lip_mat <- lip_mat[, cond_order, drop = FALSE]

# Save heatmap using pheatmap (NOT ggplot)
if (requireNamespace("pheatmap", quietly = TRUE)) {
  png(out_file("lipid_class_heatmap_response_ordered.png"),
      width = 2200, height = 1200, res = 200)
  pheatmap::pheatmap(
    lip_mat,
    scale = "row",
    clustering_method = "ward.D2",
    main = "Lipid class activity across conditions\n(ordered by antiviral response)",
    fontsize_row = 11,
    fontsize_col = 7
  )
  dev.off()
  message("✓ Wrote lipid_class_heatmap_response_ordered.png")
} else {
  message("Note: pheatmap not installed; skipped PNG heatmap.")
}

# Also create a ggplot-friendly "heatmap-like" dataset (scaled by class)
lip_heat <- lip_long %>%
  dplyr::group_by(lipid_class) %>%
  dplyr::mutate(class_z = as.numeric(scale(class_activity))) %>%
  dplyr::ungroup()

readr::write_csv(lip_heat, out_file("lipid_class_activity_LONG_z.csv"))


# ---------------------------
# 9) Summary figure panels (Clearance + GO + Lipid heat tiles)
# ---------------------------

suppressPackageStartupMessages({
  library(cowplot)
})

# ---- Panel 1: Viral clearance per drug (condition means) ----
p_clear <- metaC %>%
  dplyr::group_by(Drug) %>%
  dplyr::summarise(
    mean_clear = mean(log10_reduction_mean, na.rm = TRUE),
    sd_clear   = stats::sd(log10_reduction_mean, na.rm = TRUE),
    n          = dplyr::n(),
    .groups    = "drop"
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = stats::reorder(Drug, mean_clear), y = mean_clear)) +
  ggplot2::geom_col() +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = mean_clear - sd_clear, ymax = mean_clear + sd_clear),
    width = 0.2
  ) +
  ggplot2::coord_flip() +
  ggplot2::theme_bw() +
  ggplot2::labs(
    title = "Virus clearance by drug (condition means)",
    y = "log10 reduction (mean)",
    x = NULL
  )

# ---- Panel 2: Lipid class heat tiles (ggplot, so it can be combined) ----
# keep classes with the most variation (top 12) to keep the panel readable
var_tbl <- lip_heat %>%
  dplyr::group_by(lipid_class) %>%
  dplyr::summarise(v = stats::var(class_z, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(v))

top_n_classes <- 12
top_classes <- var_tbl$lipid_class[seq_len(min(top_n_classes, nrow(var_tbl)))]

p_lip <- lip_heat %>%
  dplyr::filter(lipid_class %in% top_classes) %>%
  dplyr::mutate(
    lipid_class = factor(lipid_class, levels = rev(top_classes))  # nicer ordering
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = condition_id, y = lipid_class, fill = class_z)) +
  ggplot2::geom_tile() +
  ggplot2::theme_bw() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
    panel.grid  = ggplot2::element_blank()
  ) +
  ggplot2::labs(
    title = paste0("Lipid class activity (top ", length(top_classes), " classes; z-scored per class)"),
    subtitle = "Conditions ordered by antiviral response",
    x = NULL, y = NULL, fill = "z"
  )

# ---- Panel 3: Top GO terms side-by-side (proteome vs RNA) ----
# expects: top_dir with columns block, direction, Description, best_neglog10, p.adjust
# (If you have go tables but not top_dir, build top_dir before this section.)

stopifnot(exists("top_dir"))

plot_go <- top_dir %>%
  dplyr::filter(block %in% c("proteome", "transcriptome")) %>%
  dplyr::mutate(
    # simple reorder without forcats:
    term = stats::reorder(Description, best_neglog10)
  )

p_go <- ggplot2::ggplot(plot_go, ggplot2::aes(x = best_neglog10, y = term)) +
  ggplot2::geom_col() +
  ggplot2::facet_grid(direction ~ block, scales = "free_y") +
  ggplot2::theme_bw() +
  ggplot2::labs(
    title = "Top GO BP terms linked to viral clearance",
    subtitle = "Selected by feature–response Spearman correlation; GO padj threshold as used upstream",
    x = "-log10(p.adjust)",
    y = NULL
  )

# ---- Combine ----
p_all <- cowplot::plot_grid(
  p_clear, p_go, p_lip,
  ncol = 1,
  rel_heights = c(0.8, 1.2, 1.4)
)

ggplot2::ggsave(
  out_file("SUMMARY_lipids_GO_RNA_clearance.png"),
  p_all, width = 14, height = 18, dpi = 300
)

message("✓ DONE. Outputs in: ", out_dir)
message("Key files:")
message(" - lipid_class_activity_LONG.csv")
message(" - lipid_class_activity_LONG_z.csv")
message(" - lipid_class_heatmap_response_ordered.png (if pheatmap installed)")
message(" - SUMMARY_lipids_GO_RNA_clearance.png")


#

#_______ 
#< Responder vs Non-Responder GO (Proteome + RNA) per DIABLO component >
#  ------- 
#  \
#\
#("`-'  '-/") .___..--' ' "`-._
#         ` *_ *  )    `-.   (      ) .`-.__. `)
#         (_Y_.) ' ._   )   `._` ;  `` -. .-'
#      _.. `--'_..-_/   /--' _ .' ,4
#   ( i l ),-''  ( l i),'  ( ( ! .-'
#

# ============================================================
# GO BP: Responders vs NonResponders
# per block (proteome/transcriptome) and per DIABLO component (1/2)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(tibble)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

stopifnot(exists("fit_diablo_cond"), exists("meta_cond"))
stopifnot(all(c("condition_id","responder") %in% names(meta_cond)))

# --- helper: extract selected features for a block+comp from DIABLO loadings ---
get_selected_features <- function(fit, block, comp, top_n = 200) {
  L <- fit$loadings[[block]]
  if (is.null(L)) stop("No loadings for block: ", block)
  
  # Ensure matrix
  if (is.null(dim(L))) {
    L <- as.matrix(L)
    colnames(L) <- "comp1"
  }
  if (comp > ncol(L)) stop("Requested comp=", comp, " but only ", ncol(L), " comps in loadings for ", block)
  
  v <- L[, comp]
  v <- v[is.finite(v)]
  ord <- order(abs(v), decreasing = TRUE)
  feats <- names(v)[ord]
  feats <- head(feats, min(top_n, length(feats)))
  
  tibble(
    block = block,
    comp  = comp,
    feature = feats,
    loading = v[match(feats, names(v))]
  )
}

# --- helper: rank features by correlation with responder (binary) ---
rank_by_response <- function(X_block, meta, features) {
  stopifnot(rownames(X_block) %in% meta$condition_id)
  mm <- meta %>% filter(condition_id %in% rownames(X_block)) %>%
    arrange(match(condition_id, rownames(X_block)))
  
  y <- mm$responder
  # Convert to numeric 0/1 if needed
  if (is.logical(y)) y01 <- as.integer(y)
  else {
    y_chr <- as.character(y)
    y01 <- ifelse(str_detect(tolower(y_chr), "non"), 0L, 1L)
  }
  
  Xs <- X_block[mm$condition_id, features, drop = FALSE]
  
  # Spearman correlation per feature vs responder
  cor_tbl <- tibble(feature = colnames(Xs)) %>%
    rowwise() %>%
    mutate(
      rho = suppressWarnings(cor(Xs[, feature], y01, method="spearman", use="pairwise.complete.obs"))
    ) %>%
    ungroup() %>%
    filter(is.finite(rho)) %>%
    arrange(desc(abs(rho))) %>%
    mutate(direction = ifelse(rho >= 0, "Higher_in_Responders", "Higher_in_NonResponders"))
  
  cor_tbl
}

# --- helper: map IDs to Entrez ---
map_to_entrez <- function(block, feats) {
  if (block == "proteome") {
    u <- clean_uniprot(feats)
    mp <- clusterProfiler::bitr(u, fromType="UNIPROT", toType="ENTREZID", OrgDb=org.Hs.eg.db)
    colnames(mp)[colnames(mp)=="UNIPROT"] <- "id_clean"
  } else if (block == "transcriptome") {
    e <- clean_ensembl(feats)
    mp <- clusterProfiler::bitr(e, fromType="ENSEMBL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
    colnames(mp)[colnames(mp)=="ENSEMBL"] <- "id_clean"
  } else {
    stop("Mapping not defined for block: ", block)
  }
  mp %>% distinct(id_clean, ENTREZID)
}

# --- main loop ---
blocks <- c("proteome", "transcriptome")
comps  <- c(1, 2)

out_list <- list()

for (b in blocks) {
  Xb <- fit_diablo_cond$X[[b]]
  stopifnot(!is.null(Xb))
  
  for (k in comps) {
    
    sel <- get_selected_features(fit_diablo_cond, b, k, top_n = 200)
    
    # Response ranking + split directions
    rk <- rank_by_response(Xb, meta_cond, sel$feature)
    
    # take top N per direction (constant n, no slice_head(n=n()) issues)
    top_n <- 200
    rk_top <- bind_rows(
      rk %>% filter(direction=="Higher_in_Responders") %>% slice_head(n = top_n),
      rk %>% filter(direction=="Higher_in_NonResponders") %>% slice_head(n = top_n)
    ) %>% distinct(feature, .keep_all=TRUE)
    
    # Map to Entrez
    mp <- map_to_entrez(b, rk_top$feature)
    
    rk_top2 <- rk_top %>%
      mutate(id_clean = if (b=="proteome") clean_uniprot(feature) else clean_ensembl(feature)) %>%
      left_join(mp, by="id_clean") %>%
      filter(!is.na(ENTREZID))
    
    # GO per direction
    go_dir <- rk_top2 %>%
      group_by(direction) %>%
      group_modify(~{
        ids <- unique(.x$ENTREZID)
        eg <- clusterProfiler::enrichGO(
          gene = ids,
          OrgDb = org.Hs.eg.db,
          keyType = "ENTREZID",
          ont = "BP",
          pAdjustMethod = "BH",
          qvalueCutoff = 0.2,
          readable = TRUE
        )
        df <- as.data.frame(eg)
        if (nrow(df)==0) return(tibble())
        tibble::as_tibble(df)
      }) %>%
      ungroup() %>%
      mutate(block = b, comp = k)
    
    out_list[[paste(b,k,sep="_")]] <- go_dir
    
    # Save intermediate ranked features
    write_csv(rk_top, file.path(out_dir, paste0("RNA_PROT_response_rank_", b, "_comp", k, ".csv")))
    write_csv(mp,     file.path(out_dir, paste0("GO_mapping_", b, "_comp", k, ".csv")))
  }
}

go_resp_comp <- bind_rows(out_list)
write_csv(go_resp_comp, out_file("GO_BP_ResponderVsNonResponder_byBlock_byComp.csv"))
message("✓ Wrote GO_BP_ResponderVsNonResponder_byBlock_byComp.csv")




##  
#_#_____ 
#< summary figure>
#  ------ 
#  \
#\ ,   _ ___.--'''`--''//-,-_--_.
#      \`"' ` || \\ \ \\/ / // / ,-\\`,_
#/'`  \ \ || Y  | \|/ / // / - |__ `-,
#    /\@"\  ` \ `\ |  | ||/ // | \/  \  `-._`-,_.,
#   /  _.-. `.-\,___/\ _/|_/_\_\/|_/ |     `-._._)
#   `-'``/  /  |  // \__/\__  /  \__/ \
#`-'  /-\/  | -|   \__ \   |-' |
#  __/\ / _/ \/ __,-'   ) ,' _|'
#         (((__/(((_.' ((___..-'((__,'
#

# ============================================================
# Summary figure: Clearance + GO (top_dir) + Lipid classes (lip_heat)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
})

stopifnot(exists("meta_cond"), exists("top_dir"), exists("lip_heat"))

# Panel: clearance by drug
metaC <- meta_cond %>% mutate(condition_id = as.character(condition_id))

p_clear <- metaC %>%
  group_by(Drug) %>%
  summarise(
    mean_clear = mean(log10_reduction_mean, na.rm=TRUE),
    sd_clear   = sd(log10_reduction_mean, na.rm=TRUE),
    n = n(),
    .groups="drop"
  ) %>%
  ggplot(aes(x = reorder(Drug, mean_clear), y = mean_clear)) +
  geom_col() +
  geom_errorbar(aes(ymin = mean_clear - sd_clear, ymax = mean_clear + sd_clear), width = 0.2) +
  coord_flip() +
  theme_bw() +
  labs(title="Virus clearance by drug (condition means)", y="log10 reduction (mean)", x=NULL)

# Panel: GO top terms from top_dir (constant slice_head n)
top_n_go <- 12
plot_go <- top_dir %>%
  filter(block %in% c("proteome","transcriptome")) %>%
  filter(!is.na(p.adjust)) %>%
  group_by(block, direction) %>%
  arrange(p.adjust, desc(Count)) %>%
  slice_head(n = top_n_go) %>%
  ungroup() %>%
  mutate(term = reorder(Description, best_neglog10))

p_go <- ggplot(plot_go, aes(x = best_neglog10, y = term)) +
  geom_col() +
  facet_grid(direction ~ block, scales="free_y") +
  theme_bw() +
  labs(title="Top GO BP terms linked to response", x="-log10(p.adjust)", y=NULL)

# Panel: lipid class tiles (already z-scored in lip_heat$class_z)
# pick top 12 variable classes
var_tbl <- lip_heat %>%
  group_by(lipid_class) %>%
  summarise(v = var(class_z, na.rm=TRUE), .groups="drop") %>%
  arrange(desc(v))
top_classes <- var_tbl$lipid_class[seq_len(min(12, nrow(var_tbl)))]

cond_order <- metaC %>%
  arrange(desc(log10_reduction_mean), Drug, Concentration) %>%
  pull(condition_id) %>% unique()

p_lip <- lip_heat %>%
  filter(lipid_class %in% top_classes) %>%
  mutate(
    condition_id = factor(as.character(condition_id), levels = cond_order),
    lipid_class  = factor(lipid_class, levels = rev(top_classes))
  ) %>%
  ggplot(aes(x = condition_id, y = lipid_class, fill = class_z)) +
  geom_tile() +
  theme_bw() +
  theme(axis.text.x = element_text(angle=90, vjust=0.5, hjust=1),
        panel.grid = element_blank()) +
  labs(title="Lipid class activity (top variable classes; z-scored)", x=NULL, y=NULL, fill="z")

p_all <- cowplot::plot_grid(p_clear, p_go, p_lip, ncol=1, rel_heights=c(0.8, 1.2, 1.4))
ggsave(out_file("SUMMARY_lipids_GO_RNA_clearance.png"), p_all, width=14, height=18, dpi=300)
message("✓ Wrote SUMMARY_lipids_GO_RNA_clearance.png")


#
#_____________ 
#< Report Tables >
#  ------------- 
#  \                             .       .
#\                           / `.   .' " 
#  \                  .---.  <    > <    >  .---.
##   \                 |    \  \ - ~ ~ - /  /    |
#         _____          ..-~             ~-..-~
#        |     |   \~~~\.'                    `./~~~/
#  ---------   \__/                        \__/
#  .'  O    \     /               /       \  " 
#     (_____,    `._.'               |         }  \/~~~/
#  `----.          /       }     |        /    \__/
#  `-.      |       /      |       /      `. ,~~|
#  ~-.__|      /_ - ~ ^|      /- _      `..-'   
#                     |     /        |     /     ~-.     `-. _  _  _
#                     |_____|        |_____|         ~ - . _ _ _ _ _>
#
#
#
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

stopifnot(exists("out_dir"))
message("Ranking will read outputs from: ", out_dir)


tit <- read_csv(
  out_file("meta_condition_level.csv"),
  show_col_types = FALSE
)

names(tit)
head(tit, 5)

#RANK WHICH DRUG WORKS BEST

drug_rank <- tit %>%
  group_by(Drug) %>%
  summarise(
    mean_clearance = mean(log10_reduction_mean, na.rm = TRUE),
    sd_clearance   = sd(log10_reduction_mean, na.rm = TRUE),
    best_clearance = max(log10_reduction_mean, na.rm = TRUE),
    best_condition = condition_id[which.max(log10_reduction_mean)],
    n_conditions   = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_clearance))

print(drug_rank)

write_csv(drug_rank,
          out_file("REPORT_drug_clearance_ranking.csv"))


#Responder vs Non-Responder counts per drug

resp_summary <- tit %>%
  group_by(Drug, responder) %>%
  summarise(n = n(), .groups="drop") %>%
  tidyr::pivot_wider(names_from = responder, values_from = n, values_fill = 0)

print(resp_summary)

write_csv(resp_summary,
          out_file("REPORT_responder_counts_per_drug.csv"))

#GLOBAL EFFECTIVENESS

overall <- tit %>%
  summarise(
    n_conditions = n(),
    mean_clearance = mean(log10_reduction_mean, na.rm=TRUE),
    max_clearance  = max(log10_reduction_mean, na.rm=TRUE),
    min_clearance  = min(log10_reduction_mean, na.rm=TRUE),
    responders = sum(responder == "Responder", na.rm=TRUE),
    nonresponders = sum(responder == "NonResponder", na.rm=TRUE)
  )

print(overall)



#Link Clearance with DIABLO

feat_counts <- read_csv(
  out_file("feature_counts_condition_level_with_RNA.csv"),
  show_col_types = FALSE
)

print(feat_counts)

#
# < GO RESPONSE AND DIRECTION RESULTS >
#    ------- ------- ------- ------- 
#           \
#           \    (__)
#                 oo\
#                ('') \---------
#                  \           \
#                   |          |\
#                   ||---(  )_|| *
#                   ||    UU  ||
#                   ==        ==
#


suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

# ---------------------------
# GO recurring terms + overlap summary
# - avoids overwriting directory vars (go_dir/rep_dir)
# - writes into a dedicated folder under out_dir
# ---------------------------

stopifnot(exists("out_dir"), is.character(out_dir), length(out_dir) == 1)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Use a dedicated output folder for this summary (do NOT use go_dir var name)
go_summary_dir <- out_file("GO_network_summary")
dir.create(go_summary_dir, showWarnings = FALSE, recursive = TRUE)

# Input files (from your run output folder)
go_prot_path <- out_file("GO_BP_proteome_response_direction.csv")
go_rna_path  <- out_file("GO_BP_transcriptome_response_direction.csv")

if (!file.exists(go_prot_path)) stop("Missing: ", go_prot_path)
if (!file.exists(go_rna_path))  stop("Missing: ", go_rna_path)

go_prot_tbl <- readr::read_csv(go_prot_path, show_col_types = FALSE)
go_rna_tbl  <- readr::read_csv(go_rna_path,  show_col_types = FALSE)

# Keep key columns only (robust to extra columns)
keep_cols <- c("direction","ID","Description","p.adjust","Count","block")
keep_cols_prot <- intersect(names(go_prot_tbl), keep_cols)
keep_cols_rna  <- intersect(names(go_rna_tbl),  keep_cols)

go_prot_keep <- go_prot_tbl %>% dplyr::select(dplyr::all_of(keep_cols_prot))
go_rna_keep  <- go_rna_tbl  %>% dplyr::select(dplyr::all_of(keep_cols_rna))

# Ensure "block" exists (some files may not have it)
if (!("block" %in% names(go_prot_keep))) go_prot_keep <- go_prot_keep %>% mutate(block = "proteome")
if (!("block" %in% names(go_rna_keep)))  go_rna_keep  <- go_rna_keep  %>% mutate(block = "transcriptome")

go_all_tbl <- dplyr::bind_rows(go_prot_keep, go_rna_keep) %>%
  dplyr::mutate(
    p.adjust = suppressWarnings(as.numeric(p.adjust)),
    minuslog10 = dplyr::if_else(!is.na(p.adjust) & p.adjust > 0, -log10(p.adjust), NA_real_)
  )

# Top recurring terms across blocks & directions
go_recurring_tbl <- go_all_tbl %>%
  dplyr::filter(!is.na(p.adjust)) %>%
  dplyr::group_by(direction, Description) %>%
  dplyr::summarise(
    blocks     = paste(sort(unique(block)), collapse = ";"),
    n_blocks   = dplyr::n_distinct(block),
    best_padj  = min(p.adjust, na.rm = TRUE),
    best_score = max(minuslog10, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(n_blocks), best_padj)

readr::write_csv(go_recurring_tbl, file.path(go_summary_dir, "GO_recurring_terms_across_blocks.csv"))
print(head(go_recurring_tbl, 20))

# Overlap table (proteome & transcriptome)
go_wide_tbl <- go_all_tbl %>%
  dplyr::select(block, direction, Description, p.adjust) %>%
  dplyr::filter(!is.na(direction), !is.na(Description)) %>%
  dplyr::group_by(direction, block, Description) %>%
  dplyr::summarise(padj = min(p.adjust, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = block, values_from = padj)

# only keep overlap rows when both blocks exist as columns
if (all(c("proteome","transcriptome") %in% names(go_wide_tbl))) {
  go_overlap_tbl <- go_wide_tbl %>%
    dplyr::filter(!is.na(proteome) & !is.na(transcriptome)) %>%
    dplyr::arrange(direction, pmin(proteome, transcriptome, na.rm = TRUE))
  
  readr::write_csv(go_overlap_tbl, file.path(go_summary_dir, "GO_overlap_proteome_transcriptome.csv"))
  cat("Overlap rows:", nrow(go_overlap_tbl), "\n")
} else {
  warning(
    "Could not compute overlap: expected columns 'proteome' and 'transcriptome' were not both present after pivot.\n",
    "Found columns: ", paste(names(go_wide_tbl), collapse = ", ")
  )
}

message("✓ GO network summary outputs written to: ", go_summary_dir)






#

# < REPORT SUMMARy >
#    ------- 
#           \
#           \    (__)
#                 oo\
                #('') \---------
                #  \           \
#                   |          |\
#                   ||---(  )_|| *
#                   ||    UU  ||
#                   ==        ==
#

# < REPORT SUMMARY >
# - Self-contained (does NOT overwrite your existing objects)
# - Robust to different titration/meta filenames
# - Writes REPORT* files into out_dir
local({
  
  suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
    library(stringr)
    library(tidyr)
  })
  
  stopifnot(exists("out_dir"))
  rep_out_dir <- out_dir
  
  # ----------------------------
  # Helpers
  # ----------------------------
  rep_first_existing <- function(paths) {
    paths <- paths[!is.na(paths) & nzchar(paths)]
    paths <- paths[file.exists(paths)]
    if (length(paths) == 0) return(NA_character_)
    paths[1]
  }
  
  rep_find_by_pattern <- function(dir, pattern, ignore.case = TRUE) {
    hits <- list.files(dir, pattern = pattern, full.names = TRUE, ignore.case = ignore.case)
    if (length(hits) == 0) return(NA_character_)
    hits[1]
  }
  
  rep_read_csv_or_null <- function(path) {
    if (is.na(path) || !file.exists(path)) return(NULL)
    readr::read_csv(path, show_col_types = FALSE)
  }
  
  rep_need_cols <- function(df, cols, df_name = "data") {
    miss <- setdiff(cols, names(df))
    if (length(miss) > 0) {
      stop("❌ ", df_name, " is missing required columns: ", paste(miss, collapse = ", "))
    }
    invisible(TRUE)
  }
  
  # ----------------------------
  # 0) Load core outputs (robust filenames)
  # ----------------------------
  
  # --- Titration / condition-level meta table ---
  # Try common filenames first, then pattern search.
  rep_tit_candidates <- c(
    file.path(rep_out_dir, "titration_condition_response_table.csv"),
    file.path(rep_out_dir, "titration_condition_level.csv"),
    file.path(rep_out_dir, "Y_titration_condition_level.csv"),
    file.path(rep_out_dir, "meta_condition_level.csv"),
    file.path(rep_out_dir, "model_conditions_metadata.csv"),
    file.path(rep_out_dir, "lipidome_condition_with_titration.csv"),
    file.path(rep_out_dir, "lipidome_titration_meta_condition_level.csv")
  )
  rep_tit_path <- rep_first_existing(rep_tit_candidates)
  if (is.na(rep_tit_path)) {
    rep_tit_path <- rep_find_by_pattern(rep_out_dir, "titration|meta_condition|condition.*titration|Y_titration")
  }
  if (is.na(rep_tit_path)) stop("❌ Could not find a titration/condition-level table in: ", rep_out_dir)
  
  rep_tit <- readr::read_csv(rep_tit_path, show_col_types = FALSE)
  message("✓ REPORT using titration/meta file: ", basename(rep_tit_path))
  
  # Standardise key columns if needed (minimal + safe)
  # Expect: condition_id, Drug, Concentration, responder, log10_reduction_mean
  if (!("condition_id" %in% names(rep_tit))) {
    # try common alternatives
    if ("condition" %in% names(rep_tit)) rep_tit <- rep_tit %>% dplyr::rename(condition_id = condition)
  }
  if (!("Drug" %in% names(rep_tit))) {
    if ("drug" %in% names(rep_tit)) rep_tit <- rep_tit %>% dplyr::rename(Drug = drug)
  }
  if (!("Concentration" %in% names(rep_tit))) {
    if ("concentration" %in% names(rep_tit)) rep_tit <- rep_tit %>% dplyr::rename(Concentration = concentration)
  }
  if (!("responder" %in% names(rep_tit))) {
    if ("Responder" %in% names(rep_tit)) rep_tit <- rep_tit %>% dplyr::rename(responder = Responder)
  }
  if (!("log10_reduction_mean" %in% names(rep_tit))) {
    # try common alternatives
    alt <- intersect(names(rep_tit), c("log10_reduction", "log10_reduction_avg", "mean_log10_reduction", "clearance_mean"))
    if (length(alt) >= 1) rep_tit <- rep_tit %>% dplyr::rename(log10_reduction_mean = !!alt[1])
  }
  
  rep_need_cols(rep_tit, c("condition_id","Drug","log10_reduction_mean"), df_name = basename(rep_tit_path))
  
  # responder is optional for ranking but used for summaries if present
  if (!("responder" %in% names(rep_tit))) {
    rep_tit$responder <- NA_character_
  }
  
  rep_tit <- rep_tit %>%
    dplyr::mutate(
      condition_id = stringr::str_trim(as.character(condition_id)),
      Drug         = stringr::str_trim(as.character(Drug)),
      responder    = as.character(responder)
    )
  
  # --- GO outputs (optional; do not fail if missing) ---
  rep_go_dir_prot_path <- file.path(rep_out_dir, "GO_BP_proteome_response_direction.csv")
  rep_go_dir_rna_path  <- file.path(rep_out_dir, "GO_BP_transcriptome_response_direction.csv")
  rep_go_comp_path     <- file.path(rep_out_dir, "GO_BP_DIABLO_components_proteome_transcriptome.csv")
  rep_go_rvnr_path     <- file.path(rep_out_dir, "GO_BP_ResponderVsNonResponder_byBlock_byComp.csv")
  
  rep_go_dir_prot <- rep_read_csv_or_null(rep_go_dir_prot_path)
  rep_go_dir_rna  <- rep_read_csv_or_null(rep_go_dir_rna_path)
  rep_go_comp     <- rep_read_csv_or_null(rep_go_comp_path)
  rep_go_rvnr     <- rep_read_csv_or_null(rep_go_rvnr_path)
  
  # --- Lipid summary outputs (optional; do not fail if missing) ---
  rep_lip_assoc_all_path  <- file.path(rep_out_dir, "lipid_class_association_overall.csv")
  rep_lip_assoc_drug_path <- file.path(rep_out_dir, "lipid_class_association_per_drug.csv")
  rep_lip_shared_path     <- file.path(rep_out_dir, "lipid_class_shared_across_responders.csv")
  
  rep_lip_assoc_all  <- rep_read_csv_or_null(rep_lip_assoc_all_path)
  rep_lip_assoc_drug <- rep_read_csv_or_null(rep_lip_assoc_drug_path)
  rep_lip_shared     <- rep_read_csv_or_null(rep_lip_shared_path)
  
  # ----------------------------
  # 1) Titration summary (report-ready)
  # ----------------------------
  rep_drug_rank <- rep_tit %>%
    dplyr::group_by(Drug) %>%
    dplyr::summarise(
      mean_clearance = mean(log10_reduction_mean, na.rm = TRUE),
      sd_clearance   = sd(log10_reduction_mean, na.rm = TRUE),
      best_clearance = max(log10_reduction_mean, na.rm = TRUE),
      best_condition = condition_id[which.max(log10_reduction_mean)],
      n_conditions   = dplyr::n(),
      responders     = sum(responder == "Responder", na.rm = TRUE),
      nonresponders  = sum(responder == "NonResponder", na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(mean_clearance))
  
  readr::write_csv(rep_drug_rank, file.path(rep_out_dir, "REPORT01_drug_clearance_summary.csv"))
  
  # ----------------------------
  # 2) Helper: pick top GO terms cleanly
  # ----------------------------
  rep_top_go <- function(df, top_n = 12, padj_max = 0.1) {
    if (is.null(df) || nrow(df) == 0) return(df[0, , drop = FALSE])
    if (!all(c("p.adjust","Count","Description") %in% names(df))) return(df[0, , drop = FALSE])
    
    df %>%
      dplyr::filter(!is.na(p.adjust), p.adjust <= padj_max) %>%
      dplyr::arrange(p.adjust, dplyr::desc(Count)) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::mutate(neglog10_padj = -log10(p.adjust))
  }
  
  # ----------------------------
  # 3) GO: response-direction (proteome vs RNA) + overlap (optional)
  # ----------------------------
  rep_go_dir_top <- tibble::tibble()
  rep_go_overlap <- tibble::tibble()
  
  if (!is.null(rep_go_dir_prot) && !is.null(rep_go_dir_rna)) {
    
    rep_go_dir_prot_top <- rep_go_dir_prot %>%
      dplyr::group_by(direction) %>%
      dplyr::group_modify(~ rep_top_go(.x, top_n = 12, padj_max = 0.1)) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(block = "proteome")
    
    rep_go_dir_rna_top <- rep_go_dir_rna %>%
      dplyr::group_by(direction) %>%
      dplyr::group_modify(~ rep_top_go(.x, top_n = 12, padj_max = 0.1)) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(block = "transcriptome")
    
    rep_go_dir_top <- dplyr::bind_rows(rep_go_dir_prot_top, rep_go_dir_rna_top)
    readr::write_csv(rep_go_dir_top, file.path(rep_out_dir, "REPORT02_GO_top_terms_response_direction.csv"))
    
    rep_go_overlap <- rep_go_dir_top %>%
      dplyr::select(block, direction, Description, p.adjust) %>%
      dplyr::distinct() %>%
      tidyr::pivot_wider(names_from = block, values_from = p.adjust) %>%
      dplyr::filter(!is.na(proteome) & !is.na(transcriptome)) %>%
      dplyr::mutate(best_padj = pmin(proteome, transcriptome, na.rm = TRUE)) %>%
      dplyr::arrange(direction, best_padj)
    
    readr::write_csv(rep_go_overlap, file.path(rep_out_dir, "REPORT03_GO_overlap_proteome_vs_RNA.csv"))
    
  } else {
    message("Note: GO direction files missing → skipping REPORT02/REPORT03.")
  }
  
  # ----------------------------
  # 4) GO: by DIABLO component (optional)
  # ----------------------------
  if (!is.null(rep_go_comp) && nrow(rep_go_comp) > 0 &&
      all(c("block","comp","direction","p.adjust","Count","Description") %in% names(rep_go_comp))) {
    
    rep_go_comp_top <- rep_go_comp %>%
      dplyr::filter(block %in% c("proteome", "transcriptome")) %>%
      dplyr::group_by(block, comp, direction) %>%
      dplyr::group_modify(~ rep_top_go(.x, top_n = 12, padj_max = 0.1)) %>%
      dplyr::ungroup()
    
    readr::write_csv(rep_go_comp_top, file.path(rep_out_dir, "REPORT04_GO_top_terms_by_component.csv"))
    
  } else {
    message("Note: GO component file missing → skipping REPORT04.")
  }
  
  # ----------------------------
  # 5) Lipids: summary tables for reporting (optional)
  # ----------------------------
  if (!is.null(rep_lip_assoc_all) && nrow(rep_lip_assoc_all) > 0 && ("cor_with_log10" %in% names(rep_lip_assoc_all))) {
    
    rep_lip_all_top <- rep_lip_assoc_all %>%
      dplyr::arrange(dplyr::desc(abs(cor_with_log10))) %>%
      dplyr::slice_head(n = 20)
    
    readr::write_csv(rep_lip_all_top, file.path(rep_out_dir, "REPORT05_lipid_classes_overall_top20.csv"))
    
    rep_lip_all_top2 <- rep_lip_assoc_all %>%
      dplyr::mutate(direction = dplyr::if_else(cor_with_log10 > 0,
                                               "Higher_with_higher_clearance",
                                               "Higher_with_lower_clearance")) %>%
      dplyr::arrange(dplyr::desc(abs(cor_with_log10))) %>%
      dplyr::slice_head(n = 20)
    
    readr::write_csv(rep_lip_all_top2, file.path(rep_out_dir, "REPORT05b_lipid_classes_overall_top20_with_direction.csv"))
    
  } else {
    message("Note: lipid_class_association_overall.csv missing → skipping REPORT05.")
  }
  
  if (!is.null(rep_lip_assoc_drug) && nrow(rep_lip_assoc_drug) > 0) {
    readr::write_csv(rep_lip_assoc_drug, file.path(rep_out_dir, "REPORT06_lipid_classes_per_drug_full.csv"))
  } else {
    message("Note: lipid_class_association_per_drug.csv missing → skipping REPORT06.")
  }
  
  if (!is.null(rep_lip_shared) && nrow(rep_lip_shared) > 0) {
    readr::write_csv(rep_lip_shared, file.path(rep_out_dir, "REPORT07_lipid_classes_shared_across_responders.csv"))
  } else {
    message("Note: lipid_class_shared_across_responders.csv missing → skipping REPORT07.")
  }
  
  # ----------------------------
  # 6) Write a short "Key messages" text file
  # ----------------------------
  rep_top_drugs  <- rep_drug_rank %>% dplyr::slice_head(n = 4)
  rep_weak_drugs <- rep_drug_rank %>% dplyr::arrange(mean_clearance) %>% dplyr::slice_head(n = 3)
  
  rep_msg <- c(
    "KEY MESSAGES (auto-generated):",
    "",
    "1) Viral clearance (log10 reduction, condition-level):",
    paste0("   Top performers: ",
           paste(paste0(rep_top_drugs$Drug,
                        " (mean=", round(rep_top_drugs$mean_clearance, 2),
                        ", responders=", rep_top_drugs$responders, "/", rep_top_drugs$n_conditions, ")"),
                 collapse = "; ")),
    paste0("   Weak/ineffective in this dataset: ",
           paste(paste0(rep_weak_drugs$Drug,
                        " (mean=", round(rep_weak_drugs$mean_clearance, 2),
                        ", responders=", rep_weak_drugs$responders, "/", rep_weak_drugs$n_conditions, ")"),
                 collapse = "; ")),
    "",
    "2) Shared biology across omics layers:",
    if (exists("rep_go_overlap") && nrow(rep_go_overlap) > 0)
      paste0("   Shared GO BP terms across proteome & RNA (direction-level): ", nrow(rep_go_overlap))
    else
      "   GO overlap not computed (GO direction files missing or no overlap).",
    "   See: REPORT03_GO_overlap_proteome_vs_RNA.csv (if present)",
    "",
    "3) Lipid signatures:",
    "   See REPORT05_lipid_classes_overall_top20.csv (if present)",
    "   See REPORT07_lipid_classes_shared_across_responders.csv (if present)",
    "",
    "4) Component interpretation:",
    "   See REPORT04_GO_top_terms_by_component.csv (if present).",
    "",
    paste0("Outputs folder: ", rep_out_dir)
  )
  
  writeLines(rep_msg, con = file.path(rep_out_dir, "REPORT00_key_messages.txt"))
  
  message("✓ Report summaries written into: ", rep_out_dir)
  message("  - REPORT00_key_messages.txt")
  message("  - REPORT01_drug_clearance_summary.csv")
  message("  - REPORT02_GO_top_terms_response_direction.csv (if GO inputs exist)")
  message("  - REPORT03_GO_overlap_proteome_vs_RNA.csv (if GO inputs exist)")
  message("  - REPORT04_GO_top_terms_by_component.csv (if GO inputs exist)")
  message("  - REPORT05/06/07 lipid reports (if lipid inputs exist)")
})


message("  END OF SCRIPT  ")





} # end USE_TITRATION guard

} # end run_one()

# ============================================================
# MAIN: run apical and/or basal (separate dirs, shared run_id)
# + writes per-run warning logs for handover/reproducibility
#
# NOTE:
# - We capture warnings *as they occur* during each run_one() call.
# - This avoids the common mismatch where R prints "There were N warnings"
#   after the log has already been written.
# ============================================================
for (k in RUN_WHICH) {
  if (!k %in% names(SAMPLE_TYPE_MAP)) stop("RUN_WHICH contains unknown value: ", k)

  cfg <- SAMPLE_TYPE_MAP[[k]]
  out_dir <- make_out_dir(cfg$tag)

  warn_log <- character(0)

  withCallingHandlers(
    run_one(
      SAMPLE_TYPE   = cfg$sample_type,
      tag           = cfg$tag,
      out_dir       = out_dir,
      paths         = paths,
      USE_TITRATION = isTRUE(cfg$use_titration)
    ),
    warning = function(w) {
      # record warning message (tagged)
      warn_log <<- c(warn_log, paste0("[", cfg$tag, "] ", conditionMessage(w)))
      # do NOT muffle -> warning still prints to console
    }
  )

  warn_file <- file.path(out_dir, paste0(cfg$tag, "_R_warnings_log.txt"))
  if (length(warn_log) > 0) {
    writeLines(warn_log, warn_file)
  } else {
    writeLines("No warnings in this run.", warn_file)
  }
  message("✓ Saved warnings log to: ", warn_file)
}
