here::i_am("code/07_CD8_01_subclustering_annotation.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 7 CD8 01: CD8 T-cell subclustering and annotation
#
# Extract cells previously annotated as CD8+ T cells, repeat
# normalization and dimensionality reduction within the subset,
# compare clustering resolutions, and apply the study annotations.
# Cluster 5 is provisionally labeled ILC1-like and is evaluated with a focused lineage marker panel.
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

CD8_PARENT_TYPE <- "CD8 T cell"

N_HVG <- 2000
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

# Resolution used for CD8 subcluster annotation.
FINAL_RESOLUTION <- 0.5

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
  "07_CD8_01_subclustering_annotation"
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
# 3. Load and validate the annotated object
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

if (!CD8_PARENT_TYPE %in% observed_cell_types) {
  stop(
    "The requested parent cell type was not found: ",
    CD8_PARENT_TYPE
  )
}

# ------------------------------------------------------------
# 4. Extract the CD8 T-cell compartment
# ------------------------------------------------------------

cd8_cells <- subset(
  combined,
  subset = cell_type == CD8_PARENT_TYPE
)

if (ncol(cd8_cells) == 0) {
  stop(
    "The CD8 T-cell subset contains no cells."
  )
}

# Preserve the global annotation and cluster identity explicitly.
cd8_cells$parent_cell_type <- as.character(
  cd8_cells$cell_type
)

cd8_cells$global_cluster <- as.character(
  cd8_cells$seurat_clusters
)

DefaultAssay(cd8_cells) <- "RNA"

# Join Seurat v5 assay layers so downstream marker testing uses one
# count/data layer. This does not integrate or batch-correct samples.
if (length(Layers(cd8_cells[["RNA"]])) > 1) {
  cd8_cells <- JoinLayers(
    cd8_cells,
    assay = "RNA"
  )
}

# Remove genes with no counts in the extracted compartment.
cd8_counts <- LayerData(
  cd8_cells,
  assay = "RNA",
  layer = "counts"
)

keep_genes <- Matrix::rowSums(cd8_counts) > 0

cat(
  "CD8 T cells retained:",
  ncol(cd8_cells),
  "\n"
)

cat(
  "Zero-count genes removed after subsetting:",
  sum(!keep_genes),
  "\n"
)

cd8_cells <- subset(
  cd8_cells,
  features = rownames(cd8_cells)[keep_genes]
)

rm(
  combined,
  cd8_counts,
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
  as.character(cd8_cells$sample_id)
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
    "Unexpected sample IDs in the CD8 subset: ",
    paste(
      unexpected_samples,
      collapse = ", "
    )
  )
}

if (length(missing_samples) > 0) {
  warning(
    "CD8 T cells are missing from: ",
    paste(
      missing_samples,
      collapse = ", "
    )
  )
}

cd8_cells$sample_id <- factor(
  cd8_cells$sample_id,
  levels = sample_levels
)

extracted_cell_counts <- cd8_cells[[]] %>%
  dplyr::count(
    sample_id,
    name = "n_cells"
  ) %>%
  tidyr::complete(
    sample_id = factor(
      sample_levels,
      levels = sample_levels
    ),
    fill = list(
      n_cells = 0
    )
  ) %>%
  dplyr::arrange(sample_id)

print(
  extracted_cell_counts
)

write.csv(
  extracted_cell_counts,
  file = file.path(
    table_dir,
    "extracted_CD8_cell_counts.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Repeat normalization within the CD8 T-cell subset
# ------------------------------------------------------------

cd8_cells <- NormalizeData(
  cd8_cells,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

cd8_cells <- FindVariableFeatures(
  cd8_cells,
  selection.method = "vst",
  nfeatures = N_HVG,
  verbose = FALSE
)

hvg <- VariableFeatures(
  cd8_cells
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
    "CD8_highly_variable_genes.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Scale data and perform PCA
# ------------------------------------------------------------

# No sample integration is performed because sample_id represents
# experimental biology (genotype and treatment), not replicate batch.
# Cell-cycle effects are retained because proliferating CD8 T cells may
# represent a biologically meaningful state.
cd8_cells <- ScaleData(
  cd8_cells,
  features = VariableFeatures(cd8_cells),
  verbose = FALSE
)

cd8_cells <- RunPCA(
  cd8_cells,
  features = VariableFeatures(cd8_cells),
  npcs = N_PCS_CALCULATED,
  seed.use = 12345,
  verbose = FALSE
)

# 8. Neighbors, resolution sweep, and UMAP
# ------------------------------------------------------------

# Remove resolution columns inherited from global clustering.
inherited_resolution_columns <- grep(
  "^RNA_snn_res\\.",
  colnames(cd8_cells[[]]),
  value = TRUE
)

if (length(inherited_resolution_columns) > 0) {
  for (metadata_column in inherited_resolution_columns) {
    cd8_cells[[metadata_column]] <- NULL
  }
}

if (N_PCS_USE > N_PCS_CALCULATED) {
  stop(
    "N_PCS_USE cannot exceed N_PCS_CALCULATED."
  )
}

cd8_cells <- FindNeighbors(
  cd8_cells,
  reduction = "pca",
  dims = 1:N_PCS_USE,
  verbose = FALSE
)

for (resolution_value in RESOLUTIONS) {
  cd8_cells <- FindClusters(
    cd8_cells,
    resolution = resolution_value,
    algorithm = 1,
    random.seed = 12345,
    verbose = FALSE
  )
}

cd8_cells <- RunUMAP(
  cd8_cells,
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

if (!final_cluster_column %in% colnames(cd8_cells[[]])) {
  stop(
    "The selected final clustering column was not found: ",
    final_cluster_column
  )
}

Idents(cd8_cells) <- final_cluster_column

cd8_cells$CD8_cluster <- factor(
  Idents(cd8_cells),
  levels = sort(
    unique(
      as.numeric(
        as.character(
          Idents(cd8_cells)
        )
      )
    )
  )
)

Idents(cd8_cells) <- "CD8_cluster"

# 10. Cluster sizes and sample composition
# ------------------------------------------------------------

cluster_sizes <- cd8_cells[[]] %>%
  dplyr::count(
    CD8_cluster,
    name = "n_cells"
  ) %>%
  dplyr::mutate(
    percent_of_CD8 = 100 * n_cells / sum(n_cells)
  ) %>%
  dplyr::arrange(
    as.numeric(
      as.character(CD8_cluster)
    )
  )

print(
  cluster_sizes
)

write.csv(
  cluster_sizes,
  file = file.path(
    table_dir,
    "CD8_cluster_sizes.csv"
  ),
  row.names = FALSE
)

cluster_by_sample <- cd8_cells[[]] %>%
  dplyr::count(
    sample_id,
    CD8_cluster,
    name = "n_cells"
  ) %>%
  tidyr::complete(
    sample_id,
    CD8_cluster,
    fill = list(
      n_cells = 0
    )
  ) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(
    total_CD8_cells = sum(n_cells),
    proportion_within_sample = n_cells / total_CD8_cells
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(
    sample_id,
    CD8_cluster
  )

write.csv(
  cluster_by_sample,
  file = file.path(
    table_dir,
    "CD8_cluster_composition_by_sample.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. Optional cluster marker discovery
# ------------------------------------------------------------

DefaultAssay(cd8_cells) <- "RNA"
Idents(cd8_cells) <- "CD8_cluster"

# Optional marker discovery is independent of the fixed annotation keys.
if (Sys.getenv("RUN_MARKERS") %in% c("1", "subsets")) {
  CD8_markers <- FindAllMarkers(
    cd8_cells,
    assay = "RNA",
    slot = "data",
    only.pos = TRUE,
    min.pct = MARKER_MIN_PCT,
    logfc.threshold = MARKER_LOGFC_THRESHOLD,
    test.use = "wilcox",
    return.thresh = 0.05,
    verbose = FALSE
  )

  CD8_markers <- CD8_markers %>%
    dplyr::arrange(
      cluster,
      p_val_adj,
      dplyr::desc(avg_log2FC)
    )

  write.csv(
    CD8_markers,
    file = file.path(
      table_dir,
      "CD8_cluster_markers_all.csv"
    ),
    row.names = FALSE
  )

  top20_markers <- CD8_markers %>%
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
    top20_markers,
    file = file.path(
      table_dir,
      "CD8_cluster_top20_markers.csv"
    ),
    row.names = FALSE
  )

  if (identical(Sys.getenv("SAVE_DIAGNOSTICS"), "1")) {
    source(here("diagnostics.R"), local = TRUE)
    save_diagnostic(marker_plot(cd8_cells, top20_markers, "CD8"),
                    "CD8_top20_markers",
                    height = 3 + 0.15 * length(unique(top20_markers$gene)))
  }
}

# 12. Marker panels for preliminary cluster assessment
# ------------------------------------------------------------

assessment_marker_panel <- c(
  # T-cell and CD8 lineage
  "Cd3d", "Cd3e", "Trac", "Cd8a", "Cd8b1",
  # Naive and memory-associated states
  "Ccr7", "Sell", "Lef1", "Tcf7", "Il7r", "Ltb",
  "Klf2", "Bcl2",
  # Activation
  "Cd44", "Cd69", "Icos", "Tnfrsf9", "Nr4a1",
  # Cytotoxic and effector programs
  "Nkg7", "Ccl5", "Gzma", "Gzmk", "Gzmb", "Prf1",
  "Ifng", "Tnf", "Fasl", "Klrk1",
  # Tissue-resident memory-like program
  "Itgae", "Itga1", "Cxcr6", "P2rx7", "Zfp683", "Runx3",
  # Dysfunction or exhaustion-associated program
  "Pdcd1", "Lag3", "Havcr2", "Tigit", "Ctla4", "Tox", "Entpd1",
  # Proliferation
  "Mki67", "Top2a", "Stmn1", "Birc5", "Ube2c",
  # Interferon response
  "Isg15", "Ifit1", "Ifit3", "Mx1", "Stat1",
  # Potential non-CD8 contaminants
  "Cd4", "Ncr1", "Klrb1c", "Ms4a1", "Cd79a",
  "Lyz2", "Adgre1", "Epcam", "Krt8", "Krt18"
)

assessment_marker_panel <- unique(
  assessment_marker_panel
)

assessment_marker_table <- data.frame(
  gene = assessment_marker_panel,
  present_in_object =
    assessment_marker_panel %in% rownames(cd8_cells),
  stringsAsFactors = FALSE
)

write.csv(
  assessment_marker_table,
  file = file.path(
    table_dir,
    "CD8_cluster_assessment_marker_panel.csv"
  ),
  row.names = FALSE
)

assessment_marker_panel_present <- assessment_marker_panel[
  assessment_marker_panel %in% rownames(cd8_cells)
]

# 13. Evaluate whether cluster 5 is NK-like or ILC1-like
# ------------------------------------------------------------

# Interpretation guide:
#   - True NK/ILC cells should have little or no Cd3d/Cd3e/Trac.
#   - NK cells commonly express Eomes, S1pr5, Zeb2, Klra8, and
#     strong cytotoxic genes.
#   - ILC1-like cells are generally Eomes-low and may express
#     Tbx21, Itga1, Cxcr6, Tnfsf10, and Cd200r1.
#   - Co-expression of TCR/CD3 genes and NK-associated genes can
#     indicate NK-like CD8 T cells or possible doublets.
#   - Trdc/Trgc genes should be checked to exclude gamma-delta T cells.

cluster5_lineage_marker_panel <- c(
  # Conventional T-cell and CD8-lineage markers
  "Cd3d", "Cd3e", "Cd3g", "Trac", "Trbc1", "Trbc2",
  "Cd8a", "Cd8b1",
  # Gamma-delta T-cell markers
  "Trdc", "Trgc1", "Trgc2",
  # Shared NK/ILC-associated markers
  "Ncr1", "Nkg7", "Klrk1", "Klrb1c", "Tyrobp", "Fcerg",
  # NK-associated markers
  "Eomes", "S1pr5", "Zeb2", "Itgam", "Klra8",
  "Xcl1", "Xcl2", "Prf1", "Gzmb",
  # ILC1-associated markers
  "Tbx21", "Itga1", "Cxcr6", "Il7r", "Tnfsf10",
  "Cd200r1", "Ccr5"
)

cluster5_lineage_marker_panel <- unique(
  cluster5_lineage_marker_panel
)

cluster5_lineage_marker_table <- data.frame(
  gene = cluster5_lineage_marker_panel,
  present_in_object =
    cluster5_lineage_marker_panel %in% rownames(cd8_cells),
  stringsAsFactors = FALSE
)

write.csv(
  cluster5_lineage_marker_table,
  file = file.path(
    table_dir,
    "CD8_cluster5_NK_ILC1_lineage_marker_panel.csv"
  ),
  row.names = FALSE
)

cluster5_lineage_markers_present <-
  cluster5_lineage_marker_panel[
    cluster5_lineage_marker_panel %in% rownames(cd8_cells)
  ]

if (length(cluster5_lineage_markers_present) == 0) {
  stop(
    "None of the cluster 5 lineage markers were found."
  )
}

if (!"5" %in% levels(cd8_cells$CD8_cluster)) {
  stop(
    "Cluster 5 was not found at the selected resolution."
  )
}

Idents(cd8_cells) <- "CD8_cluster"

cluster5_markers_vs_other <- FindMarkers(
  cd8_cells,
  ident.1 = "5",
  assay = "RNA",
  slot = "data",
  only.pos = FALSE,
  min.pct = 0.10,
  logfc.threshold = 0.10,
  test.use = "wilcox",
  verbose = FALSE
)

cluster5_markers_vs_other$gene <- rownames(
  cluster5_markers_vs_other
)

cluster5_markers_vs_other <- cluster5_markers_vs_other %>%
  dplyr::arrange(
    p_val_adj,
    dplyr::desc(avg_log2FC)
  ) %>%
  dplyr::select(
    gene,
    dplyr::everything()
  )

write.csv(
  cluster5_markers_vs_other,
  file = file.path(
    table_dir,
    "CD8_cluster5_vs_other_clusters_markers.csv"
  ),
  row.names = FALSE
)

# 14. Annotate CD8 subclusters
# ------------------------------------------------------------

source(here("check_clusters.R"), local = TRUE)
check_clusters(cd8_cells, "CD8_cluster", "CD8", unique(c(assessment_marker_panel_present,cluster5_lineage_markers_present)), table_dir)
CD8_annotation_key <- data.frame(
  CD8_cluster = c(
    "5", "2", "3", "6", "1", "0", "4"
  ),
  CD8_subtype = c(
    "ILC1-like",
    "CD8 01",
    "CD8 02",
    "CD8 03",
    "CD8 04",
    "CD8 05",
    "CD8 06"
  ),
  stringsAsFactors = FALSE
)

observed_CD8_clusters <- unique(
  as.character(cd8_cells$CD8_cluster)
)

unannotated_CD8_clusters <- setdiff(
  observed_CD8_clusters,
  CD8_annotation_key$CD8_cluster
)

unused_annotation_clusters <- setdiff(
  CD8_annotation_key$CD8_cluster,
  observed_CD8_clusters
)

if (length(unannotated_CD8_clusters) > 0) {
  stop(
    "The following CD8 clusters have no annotation: ",
    paste(
      unannotated_CD8_clusters,
      collapse = ", "
    )
  )
}

if (length(unused_annotation_clusters) > 0) {
  stop(
    "The annotation key contains clusters not present in the object: ",
    paste(
      unused_annotation_clusters,
      collapse = ", "
    )
  )
}

CD8_subtype_levels <- c(
  "ILC1-like",
  "CD8 01",
  "CD8 02",
  "CD8 03",
  "CD8 04",
  "CD8 05",
  "CD8 06"
)

cluster_to_subtype <- setNames(
  CD8_annotation_key$CD8_subtype,
  CD8_annotation_key$CD8_cluster
)

cd8_cells$CD8_subtype <- factor(
  unname(
    cluster_to_subtype[
      as.character(cd8_cells$CD8_cluster)
    ]
  ),
  levels = CD8_subtype_levels
)

if (any(is.na(cd8_cells$CD8_subtype))) {
  stop(
    "At least one cell received an NA CD8 subtype annotation."
  )
}

write.csv(
  CD8_annotation_key,
  file = file.path(
    table_dir,
    "CD8_annotation_key.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 15. Define colors for the annotated UMAP
# ------------------------------------------------------------

CD8_subtype_colors <- c(
  "ILC1-like" = "#d88180",
  "CD8 01" = "#fee900",
  "CD8 02" = "#ffce07",
  "CD8 03" = "#f8991d",
  "CD8 04" = "#e65f25",
  "CD8 05" = "#ad2524",
  "CD8 06" = "#690b14"
)

missing_CD8_colors <- setdiff(
  CD8_subtype_levels,
  names(CD8_subtype_colors)
)

if (length(missing_CD8_colors) > 0) {
  stop(
    "Missing colors for: ",
    paste(
      missing_CD8_colors,
      collapse = ", "
    )
  )
}

CD8_subtype_colors <- CD8_subtype_colors[
  CD8_subtype_levels
]

Idents(cd8_cells) <- "CD8_subtype"

# 16. Save annotated CD8 object
# ------------------------------------------------------------

cd8_cells@misc$CD8_subclustering_parameters <- list(
  n_hvg = N_HVG,
  n_pcs_calculated = N_PCS_CALCULATED,
  n_pcs_used = N_PCS_USE,
  resolutions_examined = RESOLUTIONS,
  selected_resolution = FINAL_RESOLUTION,
  umap_n_neighbors = UMAP_N_NEIGHBORS,
  umap_min_dist = UMAP_MIN_DIST,
  marker_min_pct = MARKER_MIN_PCT,
  marker_logfc_threshold = MARKER_LOGFC_THRESHOLD
)

cd8_cells@misc$CD8_annotation_key <- CD8_annotation_key
cd8_cells@misc$CD8_subtype_levels <- CD8_subtype_levels
cd8_cells@misc$CD8_subtype_colors <- CD8_subtype_colors
cd8_cells@misc$ILC_like_annotation_status <- "provisional"

saveRDS(
  cd8_cells,
  file = file.path(
    object_dir,
    "07_CD8_01_annotated_sObj.rds"
  )
)

# ------------------------------------------------------------
# 17. Save reproducibility information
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
