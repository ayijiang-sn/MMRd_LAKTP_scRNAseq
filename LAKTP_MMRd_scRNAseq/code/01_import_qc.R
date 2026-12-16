here::i_am("code/01_import_qc.R")
# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 1: Import and quality control
#
# Broad QC filtering without an upper nFeature_RNA cutoff.
#
# Designed for Seurat v5
# ============================================================

# ------------------------------------------------------------
# 0. Reproducibility and packages
# ------------------------------------------------------------

set.seed(12345)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(here)
})

# ------------------------------------------------------------
# 1. Project paths
# ------------------------------------------------------------

# Put the processed files together in MMRd/data/. Keep gzip compression.
# A leading GEO accession (e.g. GSM1234567_) is accepted automatically.
#   LAKTP_WT_barcodes.tsv.gz
#   LAKTP_WT_features.tsv.gz
#   LAKTP_WT_matrix.mtx.gz
#   LAKTP_WTPD1_barcodes.tsv.gz
#   LAKTP_WTPD1_features.tsv.gz
#   LAKTP_WTPD1_matrix.mtx.gz
#   LAKTP_Mlh1Msh2dKO_barcodes.tsv.gz
#   LAKTP_Mlh1Msh2dKO_features.tsv.gz
#   LAKTP_Mlh1Msh2dKO_matrix.mtx.gz
#   LAKTP_Mlh1Msh2dKOPD1_barcodes.tsv.gz
#   LAKTP_Mlh1Msh2dKOPD1_features.tsv.gz
#   LAKTP_Mlh1Msh2dKOPD1_matrix.mtx.gz

source(here("inputs.R"), local = TRUE)
files <- resolve_inputs(here())

# Main output directory for this step.
# Existing files with the same names will be overwritten.
result_dir <- here(
  "results",
  "01_QC_filtering"
)

figure_dir <- file.path(
  result_dir,
  "figures"
)

table_dir <- file.path(
  result_dir,
  "tables"
)

object_dir <- file.path(
  result_dir,
  "objects"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  object_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat(
  "Project root:",
  here(),
  "\n"
)

# ------------------------------------------------------------
# 2. QC parameters
# ------------------------------------------------------------

# Broad QC thresholds.
#
# No upper nFeature_RNA cutoff is applied.
# High-RNA cells are retained for downstream inspection.

MIN_FEATURES <- 200
MIN_COUNTS <- 500
MAX_PERCENT_MT <- 25

# ------------------------------------------------------------
# 3. Sample information
# ------------------------------------------------------------

sample_info <- data.frame(

  sample_id = c(
    "WT",
    "WTPD1",
    "Mlh1Msh2dKO",
    "Mlh1Msh2dKOPD1"
  ),

  genotype = c(
    "WT",
    "WT",
    "Mlh1Msh2dKO",
    "Mlh1Msh2dKO"
  ),

  treatment = c(
    "Control",
    "anti-PD1",
    "Control",
    "anti-PD1"
  ),

  stringsAsFactors = FALSE
)

stopifnot(identical(sample_info$sample_id, files$sample_id))
sample_info <- cbind(sample_info, as.data.frame(lapply(files[-1], basename)))
write.csv(
  sample_info,
  file = file.path(
    table_dir,
    "sample_information.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. Helper functions
# ------------------------------------------------------------

add_qc_metrics <- function(obj) {

  n_mt_genes <- sum(
    grepl(
      "^mt-",
      rownames(obj)
    )
  )

  if (n_mt_genes == 0) {

    stop(
      "No mitochondrial genes matched '^mt-'. ",
      "Check whether the matrix contains mouse gene symbols ",
      "or Ensembl IDs."
    )
  }

  # Mitochondrial transcript percentage
  obj[["percent.mt"]] <- PercentageFeatureSet(
    obj,
    pattern = "^mt-"
  )

  # Ribosomal transcript percentage.
  # Recorded for QC visualization only.
  obj[["percent.ribo"]] <- PercentageFeatureSet(
    obj,
    pattern = "^(Rpl|Rps)"
  )

  return(obj)
}

# Summarize QC characteristics of one sample.

summarize_qc <- function(obj, stage) {

  data.frame(

    sample_id = unique(
      obj$sample_id
    ),

    stage = stage,

    n_cells = ncol(
      obj
    ),

    median_nFeature_RNA = median(
      obj$nFeature_RNA
    ),

    median_nCount_RNA = median(
      obj$nCount_RNA
    ),

    median_percent_mt = median(
      obj$percent.mt
    ),

    median_percent_ribo = median(
      obj$percent.ribo
    ),

    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------
# 5. Import each sample separately
# ------------------------------------------------------------

sample_objects <- vector(
  "list",
  nrow(sample_info)
)

names(sample_objects) <- sample_info$sample_id

for (i in seq_len(nrow(sample_info))) {

  sid <- sample_info$sample_id[i]

  message("Reading sample: ", sid)
  counts <- Seurat::ReadMtx(
    mtx = files$matrix[i], cells = files$barcodes[i], features = files$features[i],
    feature.column = 2, unique.features = TRUE, strip.suffix = FALSE
  )

  # Do not apply QC filtering during object creation.
  # Cell-level filtering is performed explicitly below.

  obj <- CreateSeuratObject(

    counts = counts,

    project = sid,

    min.cells = 0,

    min.features = 0
  )

  # Sample metadata

  obj$sample_id <- sid

  obj$condition <- sid

  obj$genotype <- sample_info$genotype[i]

  obj$treatment <- sample_info$treatment[i]

  # QC metrics

  obj <- add_qc_metrics(
    obj
  )

  sample_objects[[sid]] <- obj

  rm(
    counts,
    obj
  )
}

# ------------------------------------------------------------
# 6. QC before filtering
# ------------------------------------------------------------

source(here("diagnostics.R"), local = TRUE)
if (identical(Sys.getenv("SAVE_DIAGNOSTICS"), "1")) {
  save_diagnostic(qc_plot(sample_objects, "Before QC"), "QC_before")
}

qc_before <- bind_rows(

  lapply(
    sample_objects,
    summarize_qc,
    stage = "before_QC"
  )
)

write.csv(
  qc_before,
  file = file.path(
    table_dir,
    "QC_summary_before_filtering.csv"
  ),
  row.names = FALSE
)

# 7. Basic QC filtering per sample
# ------------------------------------------------------------

# Apply the thresholds defined above. No upper feature limit, count
# percentile filter, ribosomal cutoff, or doublet filter is applied.

basic_qc_stats <- list()

for (sid in names(sample_objects)) {

  obj <- sample_objects[[sid]]

  n_before <- ncol(
    obj
  )

  # Determine whether each cell passes QC

  obj$pass_basic_qc <- (

    obj$nFeature_RNA >= MIN_FEATURES &

      obj$nCount_RNA >= MIN_COUNTS &

      obj$percent.mt <= MAX_PERCENT_MT
  )

  # Report how many cells fail each criterion

  cat(
    "\nSample:",
    sid,
    "\n"
  )

  cat(
    "nFeature < ",
    MIN_FEATURES,
    ": ",
    sum(
      obj$nFeature_RNA < MIN_FEATURES
    ),
    "\n",
    sep = ""
  )

  cat(
    "nCount < ",
    MIN_COUNTS,
    ": ",
    sum(
      obj$nCount_RNA < MIN_COUNTS
    ),
    "\n",
    sep = ""
  )

  cat(
    "percent.mt > ",
    MAX_PERCENT_MT,
    ": ",
    sum(
      obj$percent.mt > MAX_PERCENT_MT
    ),
    "\n",
    sep = ""
  )

  cat(
    "Cells with nFeature > 10000 (diagnostic only): ",
    sum(
      obj$nFeature_RNA > 10000
    ),
    "\n",
    sep = ""
  )

  cat(
    "Cells with nFeature > 12000 (diagnostic only): ",
    sum(
      obj$nFeature_RNA > 12000
    ),
    "\n",
    sep = ""
  )

  cat(
    "Total cells failing any QC criterion: ",
    sum(
      obj$nFeature_RNA < MIN_FEATURES |
        obj$nCount_RNA < MIN_COUNTS |
        obj$percent.mt > MAX_PERCENT_MT
    ),
    "\n",
    sep = ""
  )

  # Keep QC-passing cells

  obj <- subset(
    obj,
    subset = pass_basic_qc
  )

  n_after <- ncol(
    obj
  )

  basic_qc_stats[[sid]] <- data.frame(

    sample_id = sid,

    cells_before_basic_QC = n_before,

    cells_after_basic_QC = n_after,

    cells_removed_basic_QC = n_before - n_after,

    percent_retained_basic_QC = round(
      100 * n_after / n_before,
      2
    ),

    stringsAsFactors = FALSE
  )

  sample_objects[[sid]] <- obj
}

basic_qc_stats <- bind_rows(
  basic_qc_stats
)

write.csv(
  basic_qc_stats,
  file = file.path(
    table_dir,
    "basic_QC_cell_retention.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. QC summary after filtering
# ------------------------------------------------------------

if (identical(Sys.getenv("SAVE_DIAGNOSTICS"), "1")) {
  save_diagnostic(qc_plot(sample_objects, "After QC"), "QC_after")
}

qc_after <- bind_rows(

  lapply(
    sample_objects,
    summarize_qc,
    stage = "after_basic_QC"
  )
)

write.csv(
  qc_after,
  file = file.path(
    table_dir,
    "QC_summary_after_filtering.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Merge QC-passing cells
# ------------------------------------------------------------

combined <- merge(

  x = sample_objects[[1]],

  y = sample_objects[-1],

  add.cell.ids = names(
    sample_objects
  ),

  project = "MMRd",

  merge.data = FALSE
)

# Seurat v5 keeps count layers separated after merge.
# No integration is performed at this stage.

combined <- JoinLayers(
  combined
)

rm(
  sample_objects
)

gc()

# 10. Save QC-filtered object
# ------------------------------------------------------------

output_object <- file.path(
  object_dir,
  "01_QC_filtered_sObj.rds"
)

saveRDS(
  combined,
  file = output_object
)

# ------------------------------------------------------------
# 11. Save reproducibility information
# ------------------------------------------------------------

writeLines(
  capture.output(
    sessionInfo()
  ),
  con = file.path(
    result_dir,
    "sessionInfo.txt"
  )
)

# ------------------------------------------------------------
# 12. Final summary
# ------------------------------------------------------------

cat(
  "\n========================================\n"
)

cat(
  "Step 1 QC completed.\n"
)

cat(
  "Retained cells:",
  ncol(combined),
  "\n"
)

cat(
  "QC criteria:\n"
)

cat(
  "  nFeature_RNA >=",
  MIN_FEATURES,
  "\n"
)

cat(
  "  nCount_RNA >=",
  MIN_COUNTS,
  "\n"
)

cat(
  "  percent.mt <=",
  MAX_PERCENT_MT,
  "\n"
)

cat(
  "No upper nFeature_RNA cutoff was applied.\n"
)

cat(
  "Computational doublet removal was not applied in this QC run.\n"
)

cat(
  "Object saved to:\n",
  output_object,
  "\n"
)

cat(
  "========================================\n"
)
