here::i_am("code/02_clustering.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 2: Normalization and clustering
# Designed for Seurat v5
# ============================================================

# ------------------------------------------------------------
# 0. Reproducibility
# ------------------------------------------------------------

set.seed(12345)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)

  library(patchwork)
  library(here)
})

# ------------------------------------------------------------
# 1. Project paths
# ------------------------------------------------------------

# Input object from QC step
input_file <- here(
  "results",
  "01_QC_filtering",
  "objects",
  "01_QC_filtered_sObj.rds"
)

# Output directory for clustering analysis
result_dir <- here(
  "results",
  "02_clustering"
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

# Create folders for this analysis step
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

# ------------------------------------------------------------
# 2. Load QC-filtered object
# ------------------------------------------------------------

combined <- readRDS(
  input_file
)

DefaultAssay(combined) <- "RNA"

# ------------------------------------------------------------
# Remove genes with zero counts after QC filtering
# ------------------------------------------------------------

counts <- GetAssayData(
  combined,
  assay = "RNA",
  layer = "counts"
)

keep_genes <- Matrix::rowSums(counts) > 0

cat(
  "Genes before removing zero-count features:",
  nrow(combined),
  "\n"
)

cat(
  "Zero-count genes removed:",
  sum(!keep_genes),
  "\n"
)

combined <- subset(
  combined,
  features = rownames(combined)[keep_genes]
)

cat(
  "Genes retained:",
  nrow(combined),
  "\n"
)

rm(counts, keep_genes)

# Check object
combined

cat(
  "Number of cells:",
  ncol(combined),
  "\n"
)

cat(
  "Number of genes:",
  nrow(combined),
  "\n"
)

# Check RNA layers
Layers(
  combined[["RNA"]]
)

# ------------------------------------------------------------
# 3. Normalize gene expression
# ------------------------------------------------------------

combined <- NormalizeData(
  combined,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# ------------------------------------------------------------
# 4. Identify highly variable genes
# ------------------------------------------------------------

N_HVG <- 3000

combined <- FindVariableFeatures(
  combined,
  selection.method = "vst",
  nfeatures = N_HVG,
  verbose = FALSE
)

# Extract HVGs
hvg <- VariableFeatures(
  combined
)

cat(
  "Number of highly variable genes:",
  length(hvg),
  "\n"
)

# ------------------------------------------------------------
# 5. Save HVG table for review
# ------------------------------------------------------------

hvg_table <- data.frame(
  rank = seq_along(hvg),
  gene = hvg,
  stringsAsFactors = FALSE
)

# Flag mitochondrial and ribosomal genes
hvg_table$mitochondrial <- grepl(
  "^mt-",
  hvg_table$gene
)

hvg_table$ribosomal <- grepl(
  "^(Rpl|Rps)",
  hvg_table$gene
)

write.csv(
  hvg_table,
  file = file.path(
    table_dir,
    "highly_variable_genes.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Inspect top HVGs
# ------------------------------------------------------------

head(
  hvg_table,
  30
)

cat(
  "\nMitochondrial genes among 3000 HVGs:",
  sum(hvg_table$mitochondrial),
  "\n"
)

cat(
  "Ribosomal genes among 3000 HVGs:",
  sum(hvg_table$ribosomal),
  "\n"
)

# 7. Scale highly variable genes
# ------------------------------------------------------------
# Scale only the highly variable genes used for PCA.

combined <- ScaleData(
  combined,
  features = VariableFeatures(combined),
  verbose = FALSE
)

# ------------------------------------------------------------
# 8. Principal component analysis
# ------------------------------------------------------------

# Calculate more PCs than we expect to use,
# then determine the appropriate number based on PCA diagnostics.

N_PCS_CALCULATED <- 50

combined <- RunPCA(
  combined,
  features = VariableFeatures(combined),
  npcs = N_PCS_CALCULATED,
  seed.use = 12345,
  verbose = FALSE
)

# 9. Save PCA standard deviations
# ------------------------------------------------------------

pca_sd <- Stdev(
  combined,
  reduction = "pca"
)

pca_table <- data.frame(
  PC = seq_along(pca_sd),
  standard_deviation = pca_sd
)

write.csv(
  pca_table,
  file = file.path(
    table_dir,
    "PCA_standard_deviation.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Construct nearest-neighbor graph
# ------------------------------------------------------------

# Based on the elbow plot and PCA loading review,
# use the first 30 PCs for downstream graph construction.

N_PCS_USE <- 30

combined <- FindNeighbors(
  combined,
  reduction = "pca",
  dims = 1:N_PCS_USE,
  verbose = FALSE
)

# ------------------------------------------------------------
# 11. Test multiple clustering resolutions
# ------------------------------------------------------------

# Compare cluster sizes across resolutions. The study uses resolution 0.6.

RESOLUTIONS <- c(
  0.2,
  0.4,
  0.6,
  0.8,
  1.0,
  1.2
)

combined <- FindClusters(
  combined,
  resolution = RESOLUTIONS,
  random.seed = 12345,
  verbose = FALSE
)

# ------------------------------------------------------------
# 12. Check number of clusters at each resolution
# ------------------------------------------------------------

for (res in RESOLUTIONS) {

  cluster_col <- paste0(
    "RNA_snn_res.",
    res
  )

  cat(
    "\nResolution:",
    res,
    "\n"
  )

  print(
    table(
      combined[[cluster_col]][, 1]
    )
  )
}

# 13. Save cluster-size summary
# ------------------------------------------------------------

cluster_size_list <- lapply(
  RESOLUTIONS,
  function(res) {

    cluster_col <- paste0(
      "RNA_snn_res.",
      res
    )

    tab <- table(
      combined[[cluster_col]][, 1]
    )

    data.frame(
      resolution = res,
      cluster = names(tab),
      n_cells = as.integer(tab),
      stringsAsFactors = FALSE
    )
  }
)

cluster_size_table <- bind_rows(
  cluster_size_list
)

write.csv(
  cluster_size_table,
  file = file.path(
    table_dir,
    "cluster_sizes_across_resolutions.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 14. Run UMAP
# ------------------------------------------------------------

combined <- RunUMAP(
  combined,
  reduction = "pca",
  dims = 1:N_PCS_USE,
  n.neighbors = 20,
  min.dist = 0.3,
  umap.method = "uwot",
  metric = "cosine",
  seed.use = 12345,
  verbose = FALSE
)

# 15. Select resolution for global TME clustering
# ------------------------------------------------------------

FINAL_RESOLUTION <- 0.6
# Resolution 0.6 was selected for global TME annotation to capture
# major cell populations while avoiding unnecessary over-fragmentation.
# Major lineages were subsequently subjected to dedicated subclustering.

cluster_column <- paste0(
  "RNA_snn_res.",
  FINAL_RESOLUTION
)

Idents(combined) <- cluster_column

combined$seurat_clusters <- factor(
  Idents(combined)
)

# 16. Check cluster sizes
# ------------------------------------------------------------

cluster_sizes <- as.data.frame(
  table(combined$seurat_clusters)
)

colnames(cluster_sizes) <- c(
  "cluster",
  "n_cells"
)

cluster_sizes <- cluster_sizes %>%
  mutate(
    percent_cells = round(
      100 * n_cells / sum(n_cells),
      2
    )
  ) %>%
  arrange(
    as.numeric(as.character(cluster))
  )

print(cluster_sizes)

write.csv(
  cluster_sizes,
  file = file.path(
    table_dir,
    "cluster_sizes_resolution_0.6.csv"
  ),
  row.names = FALSE
)

# 17. Identify positive marker genes for each cluster
# ------------------------------------------------------------

# Optional marker discovery is independent of the fixed annotation keys.
if (identical(Sys.getenv("RUN_MARKERS"), "1")) {
  cluster_markers <- FindAllMarkers(
    combined,
    assay = "RNA",
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = FALSE
  )

  write.csv(
    cluster_markers,
    file = file.path(
      table_dir,
      "cluster_markers_resolution_0.6.csv"
    ),
    row.names = FALSE
  )

  # ------------------------------------------------------------
  # 27. Select top 10 markers per cluster
  # ------------------------------------------------------------

  top10_markers <- cluster_markers %>%
    group_by(cluster) %>%
    slice_max(
      order_by = avg_log2FC,
      n = 10,
      with_ties = FALSE
    ) %>%
    ungroup()

  write.csv(
    top10_markers,
    file = file.path(
      table_dir,
      "top10_markers_per_cluster_resolution_0.6.csv"
    ),
    row.names = FALSE
  )

}

# Save clustered Seurat object
# ------------------------------------------------------------

saveRDS(
  combined,
  file = file.path(
    object_dir,
    "02_clustered_sObj_resolution_0.6.rds"
  )
)
