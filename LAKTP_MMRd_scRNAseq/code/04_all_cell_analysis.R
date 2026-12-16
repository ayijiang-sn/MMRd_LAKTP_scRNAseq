here::i_am("code/04_all_cell_analysis.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 4: All-cell analysis
#
# Global visualization, cell-type composition, and expression
# of selected genes across annotated cell types.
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
  library(tidyr)
  library(scales)
  library(patchwork)
  library(here)
})

# ------------------------------------------------------------
# 1. Project paths
# ------------------------------------------------------------

# Input object from annotation step
input_file <- here(
  "results",
  "03_annotation",
  "objects",
  "03_annotated_sObj.rds"
)

# Main output directory for this step.
# Existing files with the same names will be overwritten.
result_dir <- here(
  "results",
  "04_all_cell_analysis"
)

figure_dir <- file.path(
  result_dir,
  "figures"
)

table_dir <- file.path(
  result_dir,
  "tables"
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

cat(
  "Project root:",
  here(),
  "\n"
)

# ------------------------------------------------------------
# 2. Load and validate annotated object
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

DefaultAssay(combined) <- "RNA"

required_metadata <- c(
  "sample_id",
  "cell_type"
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

if (!"umap" %in% Reductions(combined)) {
  stop(
    "UMAP reduction was not found in the annotated object."
  )
}

if (is.null(combined@misc$cell_type_colors)) {
  stop(
    "Cell-type colors were not found in ",
    "combined@misc$cell_type_colors."
  )
}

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

# ------------------------------------------------------------
# 3. Set sample order, cell-type order, and colors
# ------------------------------------------------------------

sample_levels <- c(
  "WT",
  "WTPD1",
  "Mlh1Msh2dKO",
  "Mlh1Msh2dKOPD1"
)

observed_samples <- unique(
  as.character(combined$sample_id)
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
    "Unexpected sample IDs: ",
    paste(
      unexpected_samples,
      collapse = ", "
    )
  )
}

if (length(missing_samples) > 0) {
  stop(
    "Expected samples are missing: ",
    paste(
      missing_samples,
      collapse = ", "
    )
  )
}

combined$sample_id <- factor(
  combined$sample_id,
  levels = sample_levels
)

if (!is.factor(combined$cell_type)) {
  stop(
    "combined$cell_type is not a factor. ",
    "Please check the Step 3 annotation output."
  )
}

cell_type_levels <- levels(
  combined$cell_type
)

observed_cell_types <- unique(
  as.character(combined$cell_type)
)

empty_cell_type_levels <- setdiff(
  cell_type_levels,
  observed_cell_types
)

if (length(empty_cell_type_levels) > 0) {
  warning(
    "The following cell-type levels contain no cells: ",
    paste(
      empty_cell_type_levels,
      collapse = ", "
    )
  )
}

combined$cell_type <- factor(
  combined$cell_type,
  levels = cell_type_levels
)

Idents(combined) <- "cell_type"

celltype_colors <- combined@misc$cell_type_colors

missing_colors <- setdiff(
  cell_type_levels,
  names(celltype_colors)
)

extra_colors <- setdiff(
  names(celltype_colors),
  cell_type_levels
)

if (length(missing_colors) > 0) {
  stop(
    "Missing colors for: ",
    paste(
      missing_colors,
      collapse = ", "
    )
  )
}

if (length(extra_colors) > 0) {
  warning(
    "Colors defined for unused cell types: ",
    paste(
      extra_colors,
      collapse = ", "
    )
  )
}

celltype_colors <- celltype_colors[
  cell_type_levels
]

# ------------------------------------------------------------
# 4. Figure parameters and helper functions
# ------------------------------------------------------------

# ggplot2 theme text sizes are specified in points.
# Line widths and geom text sizes are specified in millimeters.

POINTS_PER_MM <- 2.845276

FONT_SIZE_PT <- 7
LINE_WIDTH_PT <- 0.5

LINE_WIDTH_MM <- LINE_WIDTH_PT / POINTS_PER_MM
LABEL_SIZE_MM <- FONT_SIZE_PT / POINTS_PER_MM

# Violin outlines are slightly thinner than panel borders.
VIOLIN_LINE_WIDTH_MM <- 0.15

# Check that one or more requested genes are present.

check_genes_present <- function(
  object,
  genes,
  analysis_name
) {

  missing_genes <- setdiff(
    genes,
    rownames(object)
  )

  if (length(missing_genes) > 0) {
    stop(
      "The following ",
      analysis_name,
      " genes were not found in the dataset: ",
      paste(
        missing_genes,
        collapse = ", "
      )
    )
  }

  return(genes)
}

# Set the outline width for the violin layer produced by VlnPlot.

set_violin_linewidth <- function(
  plot,
  linewidth_mm = VIOLIN_LINE_WIDTH_MM
) {

  violin_layers <- which(
    vapply(
      plot$layers,
      function(layer) {
        inherits(
          layer$geom,
          "GeomViolin"
        )
      },
      logical(1)
    )
  )

  if (length(violin_layers) == 0) {
    stop(
      "No violin layer was found in the VlnPlot output."
    )
  }

  for (layer_index in violin_layers) {
    plot$layers[[layer_index]]$aes_params$linewidth <- linewidth_mm
  }

  return(plot)
}

# Apply the common publication style to a cell-type violin plot.

format_celltype_violin <- function(
  plot,
  y_label,
  show_x_axis = TRUE
) {

  plot <- set_violin_linewidth(
    plot
  )

  plot +
    labs(
      title = NULL,
      x = NULL,
      y = y_label
    ) +
    theme_classic(
      base_size = FONT_SIZE_PT
    ) +
    theme(
      plot.title = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_text(
        size = FONT_SIZE_PT,
        face = "italic",
        colour = "black",
        margin = margin(r = 3)
      ),
      axis.text.x = if (show_x_axis) {
        element_text(
          size = FONT_SIZE_PT,
          angle = 45,
          hjust = 1,
          vjust = 1,
          colour = "black"
        )
      } else {
        element_blank()
      },
      axis.text.y = element_text(
        size = FONT_SIZE_PT,
        colour = "black"
      ),
      axis.line = element_blank(),
      axis.ticks.x = if (show_x_axis) {
        element_line(
          colour = "black",
          linewidth = LINE_WIDTH_MM
        )
      } else {
        element_blank()
      },
      axis.ticks.y = element_line(
        colour = "black",
        linewidth = LINE_WIDTH_MM
      ),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = LINE_WIDTH_MM
      ),
      legend.position = "none",
      plot.margin = margin(
        t = 1.5,
        r = 1.5,
        b = if (show_x_axis) 1.5 else 0.5,
        l = 1.5,
        unit = "mm"
      )
    )
}

# ------------------------------------------------------------
# 5. UMAP of all annotated cell types
# ------------------------------------------------------------

source(here("layout.R"), local = TRUE)
plot_object <- figure_object(combined, "global", "seurat_clusters", "cell_type")

p_allcell_umap <- DimPlot(
  plot_object,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE,
  label.size = LABEL_SIZE_MM,
  label.box = FALSE,
  pt.size = 0.02,
  raster = FALSE
) +
  scale_color_manual(
    values = celltype_colors,
    drop = FALSE
  ) +
  labs(
    x = "UMAP_1",
    y = "UMAP_2"
  ) +
  coord_fixed() +
  theme_classic(
    base_size = FONT_SIZE_PT
  ) +
  theme(
    plot.title = element_blank(),
    axis.title = element_text(
      size = FONT_SIZE_PT,
      colour = "black"
    ),
    axis.text = element_text(
      size = FONT_SIZE_PT,
      colour = "black"
    ),
    axis.line = element_line(
      colour = "black",
      linewidth = LINE_WIDTH_MM
    ),
    axis.ticks = element_line(
      colour = "black",
      linewidth = LINE_WIDTH_MM
    ),
    axis.ticks.length = grid::unit(
      1.5,
      "mm"
    ),
    aspect.ratio = 1,
    plot.margin = margin(
      t = 2,
      r = 2,
      b = 2,
      l = 2,
      unit = "mm"
    )
  ) +
  NoLegend()

ggsave(
  filename = file.path(
    figure_dir,
    "UMAP_all_cell_types.pdf"
  ),
  plot = p_allcell_umap,
  width = 2.2,
  height = 2.2,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 6. Calculate cell-type composition by sample
# ------------------------------------------------------------

cell_type_composition <- combined[[]] %>%
  dplyr::count(
    sample_id,
    cell_type,
    name = "n_cells"
  ) %>%
  tidyr::complete(
    sample_id = factor(
      sample_levels,
      levels = sample_levels
    ),
    cell_type = factor(
      cell_type_levels,
      levels = cell_type_levels
    ),
    fill = list(
      n_cells = 0
    )
  ) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(
    total_cells = sum(n_cells),
    proportion = n_cells / total_cells,
    percent = proportion * 100
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(
    sample_id,
    cell_type
  )

composition_check <- cell_type_composition %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(
    total_cells = sum(n_cells),
    total_proportion = sum(proportion),
    .groups = "drop"
  )

print(
  composition_check
)

if (!all(
  abs(composition_check$total_proportion - 1) < 1e-8
)) {
  stop(
    "Cell-type proportions do not sum to 1 for every sample."
  )
}

write.csv(
  cell_type_composition,
  file = file.path(
    table_dir,
    "cell_type_composition_by_sample.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Stacked bar plot of cell-type composition
# ------------------------------------------------------------

# Figure 3C. Cell-type proportions among QC-passing cells in each sample.
p_composition <- ggplot(cell_type_composition,
                       aes(x = sample_id, y = proportion, fill = cell_type)) +
  geom_col(width = 0.88) +
  geom_text(aes(label = ifelse(proportion >= 0.03,
                              sprintf("%.0f%%", 100 * proportion), "")),
            position = position_stack(vjust = 0.5), size = 1.65) +
  scale_fill_manual(values = celltype_colors, drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, fill = NULL) +
  theme_classic(base_size = FONT_SIZE_PT) +
  theme(legend.key.height = grid::unit(3.4, "mm"),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(figure_dir, "StackedBar_all_cell_types.pdf"),
       plot = p_composition, width = 3.6, height = 2.5, useDingbats = FALSE)

# 8. Il15 and Il15ra expression across cell types
# ------------------------------------------------------------

il15_trans_presentation_genes <- c(
  "Il15",
  "Il15ra"
)

il15_trans_presentation_genes <- check_genes_present(
  object = combined,
  genes = il15_trans_presentation_genes,
  analysis_name = "IL-15 trans-presentation"
)

p_il15_trans_presentation_violin_list <- VlnPlot(
  combined,
  features = il15_trans_presentation_genes,
  group.by = "cell_type",
  cols = celltype_colors,
  pt.size = 0,
  combine = FALSE
)

p_il15_trans_presentation_violin_list <- lapply(
  seq_along(p_il15_trans_presentation_violin_list),
  function(i) {

    format_celltype_violin(
      plot = p_il15_trans_presentation_violin_list[[i]],
      y_label = il15_trans_presentation_genes[i],
      show_x_axis = i == length(
        p_il15_trans_presentation_violin_list
      )
    )
  }
)

p_il15_trans_presentation_violin <- wrap_plots(
  p_il15_trans_presentation_violin_list,
  ncol = 1,
  heights = rep(
    1,
    length(p_il15_trans_presentation_violin_list)
  )
)

ggsave(
  filename = file.path(
    figure_dir,
    "Violin_IL15_trans_presentation_by_cell_type.pdf"
  ),
  plot = p_il15_trans_presentation_violin,
  width = 4.5,
  height = 3,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 9. Il2 expression across cell types
# ------------------------------------------------------------

il2_gene <- check_genes_present(
  object = combined,
  genes = "Il2",
  analysis_name = "Il2"
)

p_il2_violin <- VlnPlot(
  combined,
  features = il2_gene,
  group.by = "cell_type",
  cols = celltype_colors,
  pt.size = 0
)

p_il2_violin <- format_celltype_violin(
  plot = p_il2_violin,
  y_label = il2_gene
)

ggsave(
  filename = file.path(
    figure_dir,
    "Violin_Il2_by_cell_type.pdf"
  ),
  plot = p_il2_violin,
  width = 4.5,
  height = 1.95,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 10. Cxcl16 expression across cell types
# ------------------------------------------------------------

cxcl16_gene <- check_genes_present(
  object = combined,
  genes = "Cxcl16",
  analysis_name = "Cxcl16"
)

p_cxcl16_violin <- VlnPlot(
  combined,
  features = cxcl16_gene,
  group.by = "cell_type",
  cols = celltype_colors,
  pt.size = 0
)

p_cxcl16_violin <- format_celltype_violin(
  plot = p_cxcl16_violin,
  y_label = cxcl16_gene
)

ggsave(
  filename = file.path(
    figure_dir,
    "Violin_Cxcl16_by_cell_type.pdf"
  ),
  plot = p_cxcl16_violin,
  width = 3,
  height = 1.8,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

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
