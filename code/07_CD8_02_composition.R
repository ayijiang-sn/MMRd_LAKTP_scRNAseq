here::i_am("code/07_CD8_02_composition.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 7 CD8 02: Visualization and composition analysis
#
# Generate the annotated CD8 UMAP and compare CD8-subtype
# composition within retained CD8-lineage cells and among all
# retained cells in each sample.
#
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
  library(scales)
  library(here)
})

# ------------------------------------------------------------
# 1. Project paths
# ------------------------------------------------------------

CD8_input_file <- here(
  "results",
  "07_CD8_01_subclustering_annotation",
  "objects",
  "07_CD8_01_annotated_sObj.rds"
)

# The full annotated object is used only to obtain the total
# number of retained cells in each sample.
all_cell_input_file <- here(
  "results",
  "03_annotation",
  "objects",
  "03_annotated_sObj.rds"
)

result_dir <- here(
  "results",
  "07_CD8_02_composition"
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
# 2. Load and validate the annotated CD8 object
# ------------------------------------------------------------

if (!file.exists(CD8_input_file)) {
  stop(
    "Annotated CD8 object not found:\n",
    CD8_input_file
  )
}

cd8_cells <- readRDS(
  CD8_input_file
)

if (!"RNA" %in% Assays(cd8_cells)) {
  stop(
    "The annotated CD8 object does not contain an RNA assay."
  )
}

DefaultAssay(cd8_cells) <- "RNA"

required_CD8_metadata <- c(
  "sample_id",
  "CD8_cluster",
  "CD8_subtype"
)

missing_CD8_metadata <- setdiff(
  required_CD8_metadata,
  colnames(cd8_cells[[]])
)

if (length(missing_CD8_metadata) > 0) {
  stop(
    "Required CD8 metadata columns are missing: ",
    paste(
      missing_CD8_metadata,
      collapse = ", "
    )
  )
}

if (!"umap" %in% Reductions(cd8_cells)) {
  stop(
    "The annotated CD8 object does not contain a UMAP reduction."
  )
}

if (is.null(cd8_cells@misc$CD8_subtype_levels)) {
  stop(
    "CD8_subtype_levels were not found in the object."
  )
}

if (is.null(cd8_cells@misc$CD8_subtype_colors)) {
  stop(
    "CD8_subtype_colors were not found in the object."
  )
}

# ------------------------------------------------------------
# 3. Set sample order, subtype order, and colors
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
    "Unexpected sample IDs in the CD8 object: ",
    paste(
      unexpected_samples,
      collapse = ", "
    )
  )
}

if (length(missing_samples) > 0) {
  stop(
    "Expected samples are missing from the CD8 object: ",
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

CD8_subtype_levels <-
  cd8_cells@misc$CD8_subtype_levels

observed_CD8_subtypes <- unique(
  as.character(cd8_cells$CD8_subtype)
)

unexpected_CD8_subtypes <- setdiff(
  observed_CD8_subtypes,
  CD8_subtype_levels
)

empty_CD8_subtype_levels <- setdiff(
  CD8_subtype_levels,
  observed_CD8_subtypes
)

if (length(unexpected_CD8_subtypes) > 0) {
  stop(
    "Unexpected CD8 subtypes: ",
    paste(
      unexpected_CD8_subtypes,
      collapse = ", "
    )
  )
}

if (length(empty_CD8_subtype_levels) > 0) {
  warning(
    "The following CD8 subtype levels contain no cells: ",
    paste(
      empty_CD8_subtype_levels,
      collapse = ", "
    )
  )
}

cd8_cells$CD8_subtype <- factor(
  cd8_cells$CD8_subtype,
  levels = CD8_subtype_levels
)

Idents(cd8_cells) <- "CD8_subtype"

CD8_colors <-
  cd8_cells@misc$CD8_subtype_colors

missing_colors <- setdiff(
  CD8_subtype_levels,
  names(CD8_colors)
)

extra_colors <- setdiff(
  names(CD8_colors),
  CD8_subtype_levels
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
    "Colors defined for unused subtypes: ",
    paste(
      extra_colors,
      collapse = ", "
    )
  )
}

CD8_colors <- CD8_colors[
  CD8_subtype_levels
]

# ------------------------------------------------------------
# 4. Figure parameters
# ------------------------------------------------------------

# ggplot2 theme text sizes are specified in points.
# Seurat label sizes and ggplot2 line widths are specified in mm.
POINTS_PER_MM <- 2.845276

FONT_SIZE_PT <- 7
LINE_WIDTH_PT <- 0.5

LINE_WIDTH_MM <- LINE_WIDTH_PT / POINTS_PER_MM
LABEL_SIZE_MM <- FONT_SIZE_PT / POINTS_PER_MM

# ------------------------------------------------------------
# 5. UMAP of annotated CD8 subtypes
# ------------------------------------------------------------

source(here("layout.R"), local = TRUE)
plot_object <- figure_object(cd8_cells, "CD8", "CD8_cluster", "CD8_subtype")

p_CD8_umap <- DimPlot(
  plot_object,
  reduction = "umap",
  group.by = "CD8_subtype",
  label = TRUE,
  repel = TRUE,
  label.size = LABEL_SIZE_MM,
  label.box = FALSE,
  pt.size = 0.05,
  raster = FALSE
) +
  scale_color_manual(
    values = CD8_colors,
    breaks = CD8_subtype_levels,
    drop = FALSE
  ) +
  labs(
    x = "UMAP 1",
    y = "UMAP 2"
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
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = LINE_WIDTH_MM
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
    "UMAP_CD8_subtypes.pdf"
  ),
  plot = p_CD8_umap,
  width = 2,
  height = 2,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 6. Obtain total cell numbers from the full annotated object
# ------------------------------------------------------------

if (!file.exists(all_cell_input_file)) {
  stop(
    "Full annotated object not found:\n",
    all_cell_input_file
  )
}

combined <- readRDS(
  all_cell_input_file
)

if (!"sample_id" %in% colnames(combined[[]])) {
  stop(
    "sample_id is missing from the full annotated object."
  )
}

observed_all_cell_samples <- unique(
  as.character(combined$sample_id)
)

unexpected_all_cell_samples <- setdiff(
  observed_all_cell_samples,
  sample_levels
)

missing_all_cell_samples <- setdiff(
  sample_levels,
  observed_all_cell_samples
)

if (length(unexpected_all_cell_samples) > 0) {
  stop(
    "Unexpected sample IDs in the full annotated object: ",
    paste(
      unexpected_all_cell_samples,
      collapse = ", "
    )
  )
}

if (length(missing_all_cell_samples) > 0) {
  stop(
    "Expected samples are missing from the full annotated object: ",
    paste(
      missing_all_cell_samples,
      collapse = ", "
    )
  )
}

all_cell_counts <- combined[[]] %>%
  dplyr::mutate(
    sample_id = factor(
      sample_id,
      levels = sample_levels
    )
  ) %>%
  dplyr::count(
    sample_id,
    name = "n_all_cells"
  ) %>%
  tidyr::complete(
    sample_id = factor(
      sample_levels,
      levels = sample_levels
    ),
    fill = list(
      n_all_cells = 0
    )
  )

if (any(all_cell_counts$n_all_cells == 0)) {
  stop(
    "At least one sample has zero cells in the full annotated object."
  )
}

rm(combined)
gc()

# ------------------------------------------------------------
# 7. Calculate both CD8-subtype proportions
# ------------------------------------------------------------

CD8_composition <- cd8_cells[[]] %>%
  dplyr::count(
    sample_id,
    CD8_subtype,
    name = "n_cells"
  ) %>%
  tidyr::complete(
    sample_id = factor(
      sample_levels,
      levels = sample_levels
    ),
    CD8_subtype = factor(
      CD8_subtype_levels,
      levels = CD8_subtype_levels
    ),
    fill = list(
      n_cells = 0
    )
  ) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(
    n_retained_CD8_lineage_cells = sum(n_cells),
    within_CD8_proportion =
      n_cells / n_retained_CD8_lineage_cells
  ) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(
    all_cell_counts,
    by = "sample_id"
  ) %>%
  dplyr::mutate(
    proportion_of_all_cells = n_cells / n_all_cells,
    within_CD8_percent = 100 * within_CD8_proportion,
    percent_of_all_cells = 100 * proportion_of_all_cells
  ) %>%
  dplyr::arrange(
    sample_id,
    CD8_subtype
  )

composition_check <- CD8_composition %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(
    n_retained_CD8_lineage_cells =
      unique(n_retained_CD8_lineage_cells),
    n_all_cells = unique(n_all_cells),
    sum_within_CD8 = sum(within_CD8_proportion),
    sum_proportion_of_all_cells =
      sum(proportion_of_all_cells),
    .groups = "drop"
  )

print(
  composition_check
)

if (any(
  composition_check$n_retained_CD8_lineage_cells == 0
)) {
  stop(
    "At least one sample has zero retained CD8-lineage cells."
  )
}

if (!all(
  abs(composition_check$sum_within_CD8 - 1) < 1e-8
)) {
  stop(
    "Within-CD8 proportions do not sum to 1 for every sample."
  )
}

if (any(
  composition_check$sum_proportion_of_all_cells > 1 + 1e-8
)) {
  stop(
    "CD8-lineage-cell counts exceed all-cell counts in one or more samples."
  )
}

write.csv(
  CD8_composition,
  file = file.path(
    table_dir,
    "CD8_subtype_composition_by_sample.csv"
  ),
  row.names = FALSE
)

write.csv(
  composition_check,
  file = file.path(
    table_dir,
    "CD8_composition_check.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Stacked barplots with a shared legend
# ------------------------------------------------------------

barplot_theme <- theme_classic(
  base_size = FONT_SIZE_PT
) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(
      size = FONT_SIZE_PT,
      colour = "black",
      margin = margin(r = 3)
    ),
    axis.text.x = element_text(
      size = FONT_SIZE_PT,
      angle = 45,
      hjust = 1,
      vjust = 1,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = FONT_SIZE_PT,
      colour = "black"
    ),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(
      size = FONT_SIZE_PT,
      colour = "black"
    ),
    legend.key.size = grid::unit(
      2.2,
      "mm"
    ),
    legend.spacing.y = grid::unit(
      0.3,
      "mm"
    ),
    plot.margin = margin(
      t = 2,
      r = 2,
      b = 2,
      l = 2,
      unit = "mm"
    )
  )

p_within_CD8 <- ggplot(
  CD8_composition,
  aes(
    x = sample_id,
    y = within_CD8_proportion,
    fill = CD8_subtype
  )
) +
  geom_col(
    width = 0.82
  ) +
  scale_fill_manual(
    values = CD8_colors,
    breaks = CD8_subtype_levels,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = scales::percent_format(
      accuracy = 1
    ),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  labs(
    x = NULL,
    y = "Within-CD8 T cell proportion",
    fill = NULL
  ) +
  barplot_theme

p_proportion_all_cells <- ggplot(
  CD8_composition,
  aes(
    x = sample_id,
    y = proportion_of_all_cells,
    fill = CD8_subtype
  )
) +
  geom_col(
    width = 0.82
  ) +
  scale_fill_manual(
    values = CD8_colors,
    breaks = CD8_subtype_levels,
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = scales::percent_format(
      accuracy = 1
    ),
    expand = expansion(
      mult = c(0, 0.05)
    )
  ) +
  labs(
    x = NULL,
    y = "Proportion of all cells",
    fill = NULL
  ) +
  barplot_theme

p_CD8_composition <-
  (p_within_CD8 | p_proportion_all_cells) +
  plot_layout(
    guides = "collect",
    widths = c(1, 1)
  ) &
  theme(
    legend.position = "right"
  )

ggsave(
  filename = file.path(
    figure_dir,
    "StackedBar_CD8_subtype_composition.pdf"
  ),
  plot = p_CD8_composition,
  width = 3,
  height = 2.4,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 9. Marker DotPlot of annotated CD8 subtypes
# ------------------------------------------------------------

# Figure 3K shows CD8 markers followed by
# genes used to assess the provisional ILC1-like population.
CD8_marker_genes <- c(
  # Naive / TCF7 axis
  "Ccr7","Sell","Tcf7",
  # Progenitor exhausted
  "Bach2",
  # Activation/memory
  "Cd44","Il2rb","Il7r",
  # Cytotoxic
  "Gzmb","Gzmk","Prf1","Fasl","Tnfsf10","Ifng",
  # Terminally exhausted
  "Tox","Pdcd1","Ctla4","Lag3","Tigit","Havcr2",
  # TRM
  "Itgae","Itga1","Itga4","Cxcr6",
  # Proliferating
  "Mki67",
  #ILC1-like markers
  "Ncr1",
  "Tbx21",
  # CD8
  "Cd8a"
)

CD8_marker_genes_present <- intersect(
  CD8_marker_genes,
  rownames(cd8_cells)
)

CD8_marker_genes_missing <- setdiff(
  CD8_marker_genes,
  CD8_marker_genes_present
)

if (length(CD8_marker_genes_missing) > 0) {
  warning(
    "The following CD8 marker genes are absent and will not be plotted: ",
    paste(
      CD8_marker_genes_missing,
      collapse = ", "
    )
  )
}

if (length(CD8_marker_genes_present) == 0) {
  stop(
    "None of the requested CD8 marker genes are present in the object."
  )
}

p_CD8_marker_dotplot <- DotPlot(
  cd8_cells,
  features = CD8_marker_genes_present,
  group.by = "CD8_subtype",
  assay = "RNA",
  cols = c(
    "lightgray",
    "blue"
  ),
  scale = TRUE,
  dot.scale = 4
) +
  coord_flip() +
  scale_x_discrete(limits = rev) +
  labs(
    x = NULL,
    y = "CD8 subtypes",
    color = "Average expression",
    size = "Percent expressed"
  ) +
  labs(
    x = NULL,
    y = "CD8 subtypes",
    color = "Average expression",
    size = "Percent expressed"
  ) +
  theme_classic(
    base_size = FONT_SIZE_PT
  ) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_text(
      size = FONT_SIZE_PT,
      colour = "black",
      margin = margin(t = 3)
    ),

    axis.title.y = element_blank(),

    axis.text.x = element_text(
      size = FONT_SIZE_PT,
      angle = 45,
      hjust = 1,
      vjust = 1,
      colour = "black"
    ),

    axis.text.y = element_text(
      size = FONT_SIZE_PT,
      face = "italic",
      colour = "black"
    ),

    axis.line = element_blank(),
    axis.ticks = element_blank(),

    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = LINE_WIDTH_MM
    ),

    # Compact legends
    legend.position = "right",
    legend.box = "vertical",
    legend.direction = "vertical",

    legend.title = element_text(
      size = 5.5,
      colour = "black"
    ),

    legend.text = element_text(
      size = 5,
      colour = "black"
    ),

    legend.key.width = grid::unit(
      3,
      "mm"
    ),

    legend.key.height = grid::unit(
      2.5,
      "mm"
    ),

    legend.spacing.x = grid::unit(
      0.5,
      "mm"
    ),

    legend.spacing.y = grid::unit(
      0,
      "mm"
    ),

    legend.box.spacing = grid::unit(
      0.5,
      "mm"
    ),

    legend.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 0,
      unit = "mm"
    ),

    legend.box.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 0,
      unit = "mm"
    ),

    plot.margin = margin(
      t = 1,
      r = 1,
      b = 1,
      l = 1,
      unit = "mm"
    )
  ) +
  guides(
    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0,
      direction = "vertical",
      barwidth = grid::unit(1.5, "mm"),
      barheight = grid::unit(12, "mm"),
      ticks = TRUE,
      order = 1
    ),

    size = guide_legend(
      title.position = "top",
      title.hjust = 0,
      direction = "vertical",
      override.aes = list(alpha = 1),
      keywidth = grid::unit(3, "mm"),
      keyheight = grid::unit(2.5, "mm"),
      ncol = 1,
      order = 2
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "DotPlot_CD8_subtype_markers.pdf"
  ),
  plot = p_CD8_marker_dotplot,
  width = 2.4,
  height = 3.9,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

write.csv(
  p_CD8_marker_dotplot$data,
  file = file.path(
    table_dir,
    "DotPlot_CD8_subtype_markers_data.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    gene = CD8_marker_genes,
    present_in_object = CD8_marker_genes %in%
      CD8_marker_genes_present
  ),
  file = file.path(
    table_dir,
    "CD8_subtype_marker_panel.csv"
  ),
  row.names = FALSE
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

# ------------------------------------------------------------
# 11. Final summary
# ------------------------------------------------------------

cat("\n========================================\n")
cat("Step 7 CD8 composition analysis completed.\n")
cat("CD8-lineage cells:", ncol(cd8_cells), "\n")
cat("CD8 subtypes:", length(CD8_subtype_levels), "\n")
cat("Samples:", length(sample_levels), "\n")
cat("Results saved to:\n", result_dir, "\n")
cat("========================================\n")
