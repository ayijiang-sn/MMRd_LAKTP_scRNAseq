here::i_am("code/06_myeloid_01_subclustering_annotation.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 6 myeloid 01: Myeloid subclustering and annotation
#
# Extract cells previously annotated as Monocyte/Macrophage,
# Granulocyte, or Dendritic cell
# Designed for Seurat v5.
# ============================================================

# ------------------------------------------------------------
# 0. Reproducibility and packages
# ------------------------------------------------------------

set.seed(12345)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)

  library(here)
})

# ------------------------------------------------------------
# 1. Analysis parameters
# ------------------------------------------------------------

MYELOID_PARENT_TYPES <- c(
  "Monocyte/Macrophage",
  "Granulocyte",
  "Dendritic cell"
)

N_HVG <- 3000
N_PCS_CALCULATED <- 30
N_PCS_USE <- 20

# Retain cluster assignments across the resolution sweep.
RESOLUTIONS <- c(
  0.2,
  0.3,
  0.4,
  0.5,
  0.6,
  0.8,
  1.0
)

# Resolution used for myeloid subcluster annotation.
FINAL_RESOLUTION <- 0.3

UMAP_N_NEIGHBORS <- 20
UMAP_MIN_DIST <- 0.3

MARKER_MIN_PCT <- 0.25
MARKER_LOGFC_THRESHOLD <- 0.25

# ------------------------------------------------------------
# 2. Project paths
# ------------------------------------------------------------

input_file <- here(
  "results",
  "03_annotation",
  "objects",
  "03_annotated_sObj.rds"
)

result_dir <- here(
  "results",
  "06_myeloid_01_subclustering_annotation"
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
# 3. Load and validate annotated object
# ------------------------------------------------------------

if (!file.exists(input_file)) {
  stop(
    "Input annotated object not found:\n",
    input_file
  )
}

combined <- readRDS(
  input_file
)

if (!"RNA" %in% Assays(combined)) {
  stop(
    "The annotated object does not contain an RNA assay."
  )
}

DefaultAssay(combined) <- "RNA"

required_metadata <- c(
  "sample_id",
  "cell_type",
  "seurat_clusters"
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(combined[[]])
)

if (length(missing_metadata) > 0) {
  stop(
    "Required metadata columns are missing: ",
    paste(
      missing_metadata,
      collapse = ", "
    )
  )
}

observed_cell_types <- unique(
  as.character(combined$cell_type)
)

missing_parent_types <- setdiff(
  MYELOID_PARENT_TYPES,
  observed_cell_types
)

if (length(missing_parent_types) > 0) {
  stop(
    "The following requested parent cell types were not found: ",
    paste(
      missing_parent_types,
      collapse = ", "
    )
  )
}

# ------------------------------------------------------------
# 4. Extract the myeloid compartment
# ------------------------------------------------------------

myeloid_cells <- subset(
  combined,
  subset = cell_type %in% MYELOID_PARENT_TYPES
)

if (ncol(myeloid_cells) == 0) {
  stop(
    "The myeloid subset contains no cells."
  )
}

# Preserve the global annotation and cluster identity explicitly.
myeloid_cells$parent_cell_type <- as.character(
  myeloid_cells$cell_type
)

myeloid_cells$global_cluster <- as.character(
  myeloid_cells$seurat_clusters
)

DefaultAssay(myeloid_cells) <- "RNA"

# Join Seurat v5 assay layers so downstream marker testing uses one
# count/data layer. This does not integrate or batch-correct samples.
if (length(Layers(myeloid_cells[["RNA"]])) > 1) {
  myeloid_cells <- JoinLayers(
    myeloid_cells,
    assay = "RNA"
  )
}

# Remove genes with no counts in the extracted compartment.
myeloid_counts <- LayerData(
  myeloid_cells,
  assay = "RNA",
  layer = "counts"
)

keep_genes <- Matrix::rowSums(myeloid_counts) > 0

cat(
  "Myeloid cells retained:",
  ncol(myeloid_cells),
  "\n"
)

cat(
  "Zero-count genes removed after subsetting:",
  sum(!keep_genes),
  "\n"
)

myeloid_cells <- subset(
  myeloid_cells,
  features = rownames(myeloid_cells)[keep_genes]
)

rm(
  combined,
  myeloid_counts,
  keep_genes
)

gc()

# ------------------------------------------------------------
# 5. Set sample order and save extracted cell counts
# ------------------------------------------------------------

sample_levels <- c(
  "WT",
  "WTPD1",
  "Mlh1Msh2dKO",
  "Mlh1Msh2dKOPD1"
)

observed_samples <- unique(
  as.character(myeloid_cells$sample_id)
)

unexpected_samples <- setdiff(
  observed_samples,
  sample_levels
)

missing_samples <- setdiff(
  sample_levels,
  observed_samples
)

if (length(unexpected_samples) > 0) {
  stop(
    "Unexpected sample IDs in the myeloid subset: ",
    paste(
      unexpected_samples,
      collapse = ", "
    )
  )
}

if (length(missing_samples) > 0) {
  warning(
    "Myeloid cells are missing from: ",
    paste(
      missing_samples,
      collapse = ", "
    )
  )
}

myeloid_cells$sample_id <- factor(
  myeloid_cells$sample_id,
  levels = sample_levels
)

myeloid_cells$parent_cell_type <- factor(
  myeloid_cells$parent_cell_type,
  levels = MYELOID_PARENT_TYPES
)

extracted_cell_counts <- myeloid_cells[[]] %>%
  dplyr::count(
    sample_id,
    parent_cell_type,
    name = "n_cells"
  ) %>%
  tidyr::complete(
    sample_id = factor(
      sample_levels,
      levels = sample_levels
    ),
    parent_cell_type = factor(
      MYELOID_PARENT_TYPES,
      levels = MYELOID_PARENT_TYPES
    ),
    fill = list(
      n_cells = 0
    )
  ) %>%
  dplyr::arrange(
    sample_id,
    parent_cell_type
  )

print(
  extracted_cell_counts
)

write.csv(
  extracted_cell_counts,
  file = file.path(
    table_dir,
    "extracted_myeloid_cell_counts.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Repeat normalization within the myeloid subset
# ------------------------------------------------------------

myeloid_cells <- NormalizeData(
  myeloid_cells,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

myeloid_cells <- FindVariableFeatures(
  myeloid_cells,
  selection.method = "vst",
  nfeatures = N_HVG,
  verbose = FALSE
)

hvg <- VariableFeatures(
  myeloid_cells
)

hvg_table <- data.frame(
  rank = seq_along(hvg),
  gene = hvg,
  mitochondrial = grepl("^mt-", hvg),
  ribosomal = grepl("^(Rpl|Rps)", hvg),
  stringsAsFactors = FALSE
)

write.csv(
  hvg_table,
  file = file.path(
    table_dir,
    "myeloid_highly_variable_genes.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Scale data and perform PCA
# ------------------------------------------------------------

# No sample integration is performed because sample_id represents
# experimental biology (genotype and treatment), not replicate batch.
myeloid_cells <- ScaleData(
  myeloid_cells,
  features = VariableFeatures(myeloid_cells),
  verbose = FALSE
)

myeloid_cells <- RunPCA(
  myeloid_cells,
  features = VariableFeatures(myeloid_cells),
  npcs = N_PCS_CALCULATED,
  seed.use = 12345,
  verbose = FALSE
)

# 8. Neighbors, resolution sweep, and UMAP
# ------------------------------------------------------------

# Remove resolution columns inherited from the global clustering step.
# The global identity remains available in myeloid_cells$global_cluster.
inherited_resolution_columns <- grep(
  "^RNA_snn_res\\.",
  colnames(myeloid_cells[[]]),
  value = TRUE
)

if (length(inherited_resolution_columns) > 0) {
  for (metadata_column in inherited_resolution_columns) {
    myeloid_cells[[metadata_column]] <- NULL
  }
}

if (N_PCS_USE > N_PCS_CALCULATED) {
  stop(
    "N_PCS_USE cannot exceed N_PCS_CALCULATED."
  )
}

myeloid_cells <- FindNeighbors(
  myeloid_cells,
  reduction = "pca",
  dims = 1:N_PCS_USE,
  verbose = FALSE
)

for (resolution_value in RESOLUTIONS) {
  myeloid_cells <- FindClusters(
    myeloid_cells,
    resolution = resolution_value,
    algorithm = 1,
    random.seed = 12345,
    verbose = FALSE
  )
}

myeloid_cells <- RunUMAP(
  myeloid_cells,
  reduction = "pca",
  dims = 1:N_PCS_USE,
  n.neighbors = UMAP_N_NEIGHBORS,
  min.dist = UMAP_MIN_DIST,
  seed.use = 12345,
  verbose = FALSE
)

# 9. Select the resolution used for annotation
# ------------------------------------------------------------

final_cluster_column <- paste0(
  "RNA_snn_res.",
  FINAL_RESOLUTION
)

if (!final_cluster_column %in% colnames(myeloid_cells[[]])) {
  stop(
    "The selected final clustering column was not found: ",
    final_cluster_column
  )
}

Idents(myeloid_cells) <- final_cluster_column

myeloid_cells$myeloid_cluster <- factor(
  Idents(myeloid_cells),
  levels = sort(
    unique(
      as.numeric(
        as.character(
          Idents(myeloid_cells)
        )
      )
    )
  )
)

Idents(myeloid_cells) <- "myeloid_cluster"

# 10. Cluster sizes and sample composition
# ------------------------------------------------------------

cluster_sizes <- myeloid_cells[[]] %>%
  dplyr::count(
    myeloid_cluster,
    name = "n_cells"
  ) %>%
  dplyr::mutate(
    percent_of_myeloid = 100 * n_cells / sum(n_cells)
  ) %>%
  dplyr::arrange(
    as.numeric(
      as.character(myeloid_cluster)
    )
  )

print(
  cluster_sizes
)

write.csv(
  cluster_sizes,
  file = file.path(
    table_dir,
    "myeloid_cluster_sizes.csv"
  ),
  row.names = FALSE
)

cluster_by_sample <- myeloid_cells[[]] %>%
  dplyr::count(
    sample_id,
    myeloid_cluster,
    name = "n_cells"
  ) %>%
  tidyr::complete(
    sample_id,
    myeloid_cluster,
    fill = list(
      n_cells = 0
    )
  ) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(
    total_myeloid_cells = sum(n_cells),
    proportion_within_sample = n_cells / total_myeloid_cells
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(
    sample_id,
    myeloid_cluster
  )

write.csv(
  cluster_by_sample,
  file = file.path(
    table_dir,
    "myeloid_cluster_composition_by_sample.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. Optional cluster marker discovery
# ------------------------------------------------------------

# The joined RNA assay is used for differential-expression testing.
DefaultAssay(myeloid_cells) <- "RNA"
Idents(myeloid_cells) <- "myeloid_cluster"

# Optional marker discovery is independent of the fixed annotation keys.
if (Sys.getenv("RUN_MARKERS") %in% c("1", "subsets")) {
  myeloid_markers <- FindAllMarkers(
    myeloid_cells,
    assay = "RNA",
    slot = "data",
    only.pos = TRUE,
    min.pct = MARKER_MIN_PCT,
    logfc.threshold = MARKER_LOGFC_THRESHOLD,
    test.use = "wilcox",
    return.thresh = 0.05,
    verbose = FALSE
  )

  myeloid_markers <- myeloid_markers %>%
    dplyr::arrange(
      cluster,
      p_val_adj,
      dplyr::desc(avg_log2FC)
    )

  write.csv(
    myeloid_markers,
    file = file.path(
      table_dir,
      "myeloid_cluster_markers_all.csv"
    ),
    row.names = FALSE
  )

  top_markers <- myeloid_markers %>%
    dplyr::filter(
      p_val_adj < 0.05
    ) %>%
    dplyr::group_by(cluster) %>%
    dplyr::slice_max(
      order_by = avg_log2FC,
      n = 20,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()

  write.csv(
    top_markers,
    file = file.path(
      table_dir,
      "myeloid_cluster_top20_markers.csv"
    ),
    row.names = FALSE
  )

  if (identical(Sys.getenv("SAVE_DIAGNOSTICS"), "1")) {
    source(here("diagnostics.R"), local = TRUE)
    save_diagnostic(marker_plot(myeloid_cells, top_markers, "myeloid"),
                    "myeloid_top20_markers",
                    height = 3 + 0.15 * length(unique(top_markers$gene)))
  }
}

# 12. Marker panels for preliminary annotation
# ------------------------------------------------------------

annotation_panel <- c(
  # Monocytes
  "Ly6c2", "Ccr2", "Chil3", "Plac8", "S100a8", "S100a9",
  # Macrophages
  "Adgre1", "Csf1r", "Fcgr1", "Cd68", "C1qa", "C1qb", "C1qc",
  # Inflammatory macrophage / monocyte-derived states
  "Il1b", "Tnf", "Nos2", "Cxcl9", "Cxcl10",
  # Resident / repair-associated macrophage states
  "Mrc1", "Cd163", "Folr2", "Lyve1", "Retnla",
  # Lipid-associated / phagocytic macrophage states
  "Apoe", "Trem2", "Lpl", "Spp1", "Gpnmb",
  # Neutrophils and granulocytic states
  "Csf3r", "Retnlg", "S100a8", "S100a9", "Ngp", "Camp",
  "Ltf", "Mmp8", "Mmp9", "Cxcr2", "Cxcr4", "Il1r2",
  # Eosinophils
  "Ccr3", "Gapt", "Siglecf", "Il5ra", "Epx", "Prg2",
  "Alox15", "Adgre4", "Il1rl1", "Serpinb2", "Sema7a", "Syne1",
  # Basophils / mast-cell-like contaminants
  "Mcpt8", "Cd200r3", "Hdc", "Ms4a2", "Fcer1a", "Cpa3",
  # Conventional DC lineage
  "Flt3", "Zbtb46", "Itgax", "Cd74", "H2-Ab1",
  # cDC1
  "Clec9a", "Xcr1", "Batf3", "Irf8", "Cadm1",
  # cDC2
  "Clec10a", "Cd209a", "Cd209d", "Sirpa", "Itgam",
  # Migratory / activated Ccr7+ DC
  "Ccr7", "Fscn1", "Lamp3", "Relb",
  # pDC
  "Siglech", "Bst2", "Tcf4", "Ly6d",
  # T cell
  "Cd3d", "Cd3e", "Trac", "Trbc1"
)

annotation_panel <- unique(
  annotation_panel
)

annotation_panel_table <- data.frame(
  gene = annotation_panel,
  present_in_object = annotation_panel %in% rownames(myeloid_cells),
  stringsAsFactors = FALSE
)

write.csv(
  annotation_panel_table,
  file = file.path(
    table_dir,
    "myeloid_annotation_marker_panel.csv"
  ),
  row.names = FALSE
)

annotation_panel_present <- annotation_panel[
  annotation_panel %in% rownames(myeloid_cells)
]

# 13. Remove contaminating cluster and annotate myeloid subtypes
# ------------------------------------------------------------

source(here("check_clusters.R"), local = TRUE)
check_clusters(myeloid_cells, "myeloid_cluster", "myeloid", annotation_panel_present, table_dir)
CONTAMINATING_CLUSTERS <- c(
  "10"
) # 10 has CD3 expression

n_cells_before_contaminant_removal <- ncol(
  myeloid_cells
)

cells_to_keep <- colnames(myeloid_cells)[
  !as.character(myeloid_cells$myeloid_cluster) %in%
    CONTAMINATING_CLUSTERS
]

myeloid_cells <- subset(
  myeloid_cells,
  cells = cells_to_keep
)

myeloid_cells$myeloid_cluster <- droplevels(
  myeloid_cells$myeloid_cluster
)

n_contaminating_cells_removed <-
  n_cells_before_contaminant_removal - ncol(myeloid_cells)

cat(
  "Cells removed as cluster 10 contamination/doublets:",
  n_contaminating_cells_removed,
  "\n"
)

myeloid_annotation_key <- data.frame(
  myeloid_cluster = c(
    "0", "1", "2", "3", "4", "5", "6",
    "7", "8", "9", "11", "12"
  ),
  myeloid_subtype = c(
    "Neu 01",
    "Mac 01",
    "Neu 02",
    "Mono",
    "Neu 03",
    "Mac 02",
    "Neu 04",
    "Eosinophil",
    "Ccr7+ DC",
    "cDC",
    "Basophil",
    "pDC"
  ),
  stringsAsFactors = FALSE
)

observed_clusters_after_filtering <- sort(
  unique(
    as.character(myeloid_cells$myeloid_cluster)
  )
)

unmapped_clusters <- setdiff(
  observed_clusters_after_filtering,
  myeloid_annotation_key$myeloid_cluster
)

missing_annotated_clusters <- setdiff(
  myeloid_annotation_key$myeloid_cluster,
  observed_clusters_after_filtering
)

if (length(unmapped_clusters) > 0) {
  stop(
    "The following retained clusters have no annotation: ",
    paste(
      unmapped_clusters,
      collapse = ", "
    )
  )
}

if (length(missing_annotated_clusters) > 0) {
  stop(
    "The annotation key contains clusters not found after filtering: ",
    paste(
      missing_annotated_clusters,
      collapse = ", "
    )
  )
}

cluster_to_subtype <- setNames(
  myeloid_annotation_key$myeloid_subtype,
  myeloid_annotation_key$myeloid_cluster
)

myeloid_cells$myeloid_subtype <- unname(
  cluster_to_subtype[
    as.character(myeloid_cells$myeloid_cluster)
  ]
)

if (anyNA(myeloid_cells$myeloid_subtype)) {
  stop(
    "Some retained myeloid cells were not assigned a subtype."
  )
}

myeloid_subtype_levels <- c(
  "Mono",
  "Mac 01",
  "Mac 02",
  "Neu 01",
  "Neu 02",
  "Neu 03",
  "Neu 04",
  "Eosinophil",
  "Basophil",
  "cDC",
  "Ccr7+ DC",
  "pDC"
)

myeloid_cells$myeloid_subtype <- factor(
  myeloid_cells$myeloid_subtype,
  levels = myeloid_subtype_levels
)

Idents(myeloid_cells) <- "myeloid_subtype"

# Store the annotation mapping and plotting order in the object for
# downstream analysis and visualization scripts.
myeloid_cells@misc$myeloid_annotation_key <- myeloid_annotation_key
myeloid_cells@misc$myeloid_subtype_levels <- myeloid_subtype_levels

# ------------------------------------------------------------
# 14. Define and save myeloid-subtype colors
# ------------------------------------------------------------

myeloid_colors <- c(
  # Monocyte / macrophage: purple
  "Mono"       = "#BFBADA",
  "Mac 01"     = "#70488F",
  "Mac 02"     = "#B291C3",

  # Neutrophil: green
  "Neu 01"     = "#98C44E",
  "Neu 02"     = "#66B446",
  "Neu 03"     = "#3FBA90",
  "Neu 04"     = "#247B3D",

  # Other granulocytes
  "Eosinophil" = "#C8D96B",
  "Basophil"   = "#5F8F7B",

  # Dendritic cell: blue
  "cDC"        = "#41BFDD",
  "Ccr7+ DC"   = "#0C4C82",
  "pDC"        = "#BCE3E3"
)

missing_subtype_colors <- setdiff(
  myeloid_subtype_levels,
  names(myeloid_colors)
)

extra_subtype_colors <- setdiff(
  names(myeloid_colors),
  myeloid_subtype_levels
)

if (length(missing_subtype_colors) > 0) {
  stop(
    "Missing colors for: ",
    paste(
      missing_subtype_colors,
      collapse = ", "
    )
  )
}

if (length(extra_subtype_colors) > 0) {
  stop(
    "Colors were defined for unused subtypes: ",
    paste(
      extra_subtype_colors,
      collapse = ", "
    )
  )
}

myeloid_colors <- myeloid_colors[
  myeloid_subtype_levels
]

myeloid_cells@misc$myeloid_subtype_colors <- myeloid_colors

# ------------------------------------------------------------
# 15. Save annotated myeloid object
# ------------------------------------------------------------

output_object <- file.path(
  object_dir,
  "06_myeloid_01_annotated_sObj.rds"
)

saveRDS(
  myeloid_cells,
  file = output_object
)

# ------------------------------------------------------------
# 16. Save reproducibility information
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
