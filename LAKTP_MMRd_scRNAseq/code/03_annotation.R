here::i_am("code/03_annotation.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 3: Cell type annotation
#
# Global annotation based on resolution = 0.6 clustering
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
  library(patchwork)
  library(here)
})

# ------------------------------------------------------------
# 1. Project paths
# ------------------------------------------------------------

input_file <- here(
  "results",
  "02_clustering",
  "objects",
  "02_clustered_sObj_resolution_0.6.rds"
)

result_dir <- here(
  "results",
  "03_annotation"
)

figure_dir <- file.path(result_dir, "figures")
table_dir  <- file.path(result_dir, "tables")
object_dir <- file.path(result_dir, "objects")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load clustered object
# ------------------------------------------------------------

if (!file.exists(input_file)) {
  stop("Input clustered object not found:\n", input_file)
}

combined <- readRDS(input_file)

DefaultAssay(combined) <- "RNA"
Idents(combined) <- "seurat_clusters"

cluster_table <- table(combined$seurat_clusters)
print(cluster_table)

observed_clusters <- sort(
  unique(as.character(combined$seurat_clusters))
)

expected_clusters <- as.character(0:21)

if (!setequal(observed_clusters, expected_clusters)) {
  stop(
    "Observed cluster IDs do not match expected clusters 0-21.\n",
    "Observed clusters: ",
    paste(observed_clusters, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 3. Define marker panels for annotation
# ------------------------------------------------------------

# Define marker genes only once.
# Export marker expression by cluster for annotation review.

marker_panels <- list(
  "Pan-immune" = c(
    "Ptprc"
  ),

  "T cells" = c(
    "Cd3e",
    "Cd4",
    "Cd8a",
    "Foxp3"
  ),

  "NK cells" = c(
    "Ncr1",
    "Klrb1c",
    "Nkg7"
  ),

  "B cells" = c(
    "Cd19",
    "Cd79a",
    "Pax5"
  ),

  "Macrophages" = c(
    "Adgre1",
    "Csf1r",
    "Fcgr1",
    "Cd68",
    "C1qa"
  ),

  "Monocytes" = c(
    "Ly6c2",
    "Ccr2",
    "Chil3"
  ),

  "DC" = c(
    "Flt3",
    "Clec9a",
    "Clec10a",
    "Fscn1"
  ),

  "Neutrophils" = c(
    "Csf3r",
    "S100a8",
    "S100a9",
    "Retnlg"
  ),

  "Basophils" = c(
    "Mcpt8",
    "Cd200r3",
    "Hdc"
  ),

  "Eosinophils" = c(
    "Ccr3",
    "Siglecf",
    "Il5ra",
    "Prg2",
    "Alox15",
    "Adgre4"
  ),

  "Epithelial" = c(
    "Epcam",
    "Krt18",
    "Muc2",
    "Cftr",
    "Htr4",
    "Nlrp9b"
  ),

  "Tumor-associated epithelial" = c(
    "Psca",
    "Msln"
  ),

  "Endothelial" = c(
    "Pecam1",
    "Cdh5",
    "Kdr"
  ),

  "Fibroblasts" = c(
    "Pdgfra",
    "Dcn",
    "Dpt",
    "Col1a1"
  ),

  "Cycling" = c(
    "Mki67",
    "Top2a"
  )
)

# ------------------------------------------------------------
# 4. Check annotation markers present in the dataset
# ------------------------------------------------------------

annotation_markers <- unique(
  unlist(marker_panels, use.names = FALSE)
)

annotation_markers_present <- annotation_markers[
  annotation_markers %in% rownames(combined)
]

missing_annotation_markers <- setdiff(
  annotation_markers,
  annotation_markers_present
)

cat(
  "Annotation markers present:",
  length(annotation_markers_present),
  "\n"
)

cat(
  "Annotation markers missing:",
  length(missing_annotation_markers),
  "\n"
)

print(missing_annotation_markers)

marker_panel_table <- bind_rows(
  lapply(
    names(marker_panels),
    function(panel_name) {
      data.frame(
        panel = panel_name,
        gene = marker_panels[[panel_name]],
        present_in_object = marker_panels[[panel_name]] %in% rownames(combined),
        stringsAsFactors = FALSE
      )
    }
  )
)

write.csv(
  marker_panel_table,
  file = file.path(table_dir, "annotation_marker_panels.csv"),
  row.names = FALSE
)

# 5. Assign cell-type annotations
# ------------------------------------------------------------

source(here("check_clusters.R"), local = TRUE)
check_clusters(combined, "seurat_clusters", "global", annotation_markers_present, table_dir)
annotation_key <- data.frame(
  cluster = as.character(0:21),

  cell_type = c(
    "Monocyte/Macrophage",  # 0
    "Granulocyte",          # 1
    "Granulocyte",          # 2
    "CD4 T cell",           # 3
    "CD8 T cell",           # 4
    "Epithelial cell",      # 5
    "NK cell",              # 6
    "Tumor cell",           # 7
    "Granulocyte",          # 8
    "B cell",               # 9
    "Monocyte/Macrophage",  # 10
    "Epithelial cell",      # 11
    "Monocyte/Macrophage",  # 12
    "Dendritic cell",       # 13
    "Granulocyte",          # 14
    "CD8 T cell",           # 15
    "Epithelial cell",      # 16
    "Dendritic cell",       # 17
    "Regulatory T cell",    # 18
    "Fibroblast",           # 19
    "Endothelial cell",     # 20
    "Granulocyte"           # 21
  ),

  stringsAsFactors = FALSE
)

write.csv(
  annotation_key,
  file = file.path(table_dir, "cluster_annotation.csv"),
  row.names = FALSE
)

cluster_to_celltype <- setNames(
  annotation_key$cell_type,
  annotation_key$cluster
)

cluster_id <- as.character(
  combined$seurat_clusters
)

combined$cell_type <- unname(
  cluster_to_celltype[cluster_id]
)

if (anyNA(combined$cell_type)) {
  stop(
    "Some clusters were not assigned a cell type."
  )
}

print(
  table(
    combined$seurat_clusters,
    combined$cell_type
  )
)

# ------------------------------------------------------------
# 6. Set cell-type order
# ------------------------------------------------------------

cell_type_levels <- c(
  "Tumor cell",
  "Epithelial cell",
  "Fibroblast",
  "Endothelial cell",
  "Granulocyte",
  "Monocyte/Macrophage",
  "Dendritic cell",
  "B cell",
  "NK cell",
  "Regulatory T cell",
  "CD4 T cell",
  "CD8 T cell"
)

combined$cell_type <- factor(
  combined$cell_type,
  levels = cell_type_levels
)

# 7. Cell numbers by annotated cell type
# ------------------------------------------------------------

cell_type_counts <- combined[[]] %>%
  dplyr::count(
    cell_type,
    name = "n_cells"
  ) %>%
  dplyr::arrange(
    cell_type
  )

cell_type_counts

write.csv(
  cell_type_counts,
  file = file.path(
    table_dir,
    "cell_type_counts.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Define and store cell-type colors
# ------------------------------------------------------------

celltype_colors <- c(
  # Tumor / epithelial / stromal
  "Tumor cell"           = "#9C6744",
  "Epithelial cell"      = "#DDBEA9",
  "Fibroblast"           = "#A89B8C",
  "Endothelial cell"     = "#9A8F65",

  # Myeloid / granulocytes
  "Granulocyte"          = "#80A684",
  "Monocyte/Macrophage"  = "#8064A2",
  "Dendritic cell"       = "#64B6CB",

  # Lymphoid
  "B cell"               = "#F8C784",
  "NK cell"              = "#CC79A7",
  "Regulatory T cell"    = "#B57BB5",
  "CD4 T cell"           = "#FACEE1",
  "CD8 T cell"           = "#C04342"
)

# Check that every annotated cell type has a defined color
missing_colors <- setdiff(
  levels(combined$cell_type),
  names(celltype_colors)
)

extra_colors <- setdiff(
  names(celltype_colors),
  levels(combined$cell_type)
)

if (length(missing_colors) > 0) {
  stop(
    "Missing colors for: ",
    paste(missing_colors, collapse = ", ")
  )
}

if (length(extra_colors) > 0) {
  warning(
    "Colors defined for unused cell types: ",
    paste(extra_colors, collapse = ", ")
  )
}

# Reorder palette to match cell-type factor levels
celltype_colors <- celltype_colors[
  levels(combined$cell_type)
]

# Store palette inside the Seurat object for downstream analyses
combined@misc$cell_type_colors <- celltype_colors

# Save color palette as a table
celltype_color_table <- data.frame(
  cell_type = names(celltype_colors),
  color = unname(celltype_colors),
  stringsAsFactors = FALSE
)

write.csv(
  celltype_color_table,
  file = file.path(
    table_dir,
    "cell_type_colors.csv"
  ),
  row.names = FALSE
)

# 9. Save annotated Seurat object
# ------------------------------------------------------------

saveRDS(
  combined,
  file = file.path(
    object_dir,
    "03_annotated_sObj.rds"
  )
)

# ------------------------------------------------------------
# 10. Save reproducibility information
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
