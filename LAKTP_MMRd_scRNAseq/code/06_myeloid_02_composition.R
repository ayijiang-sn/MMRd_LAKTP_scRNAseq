here::i_am("code/06_myeloid_02_composition.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 6 myeloid 02: Visualization and composition analysis
#
# Generate the annotated myeloid UMAP and compare myeloid-subtype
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

myeloid_input_file <- here(
  "results",
  "06_myeloid_01_subclustering_annotation",
  "objects",
  "06_myeloid_01_annotated_sObj.rds"
)

# The full annotated object is required only to obtain the total
# number of cells in each sample.
all_cell_input_file <- here(
  "results",
  "03_annotation",
  "objects",
  "03_annotated_sObj.rds"
)

result_dir <- here(
  "results",
  "06_myeloid_02_composition"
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
# 2. Load and validate the annotated myeloid object
# ------------------------------------------------------------

if (!file.exists(myeloid_input_file)) {
  stop(
    "Annotated myeloid object not found:\n",
    myeloid_input_file
  )
}

myeloid_cells <- readRDS(
  myeloid_input_file
)

if (!"RNA" %in% Assays(myeloid_cells)) {
  stop(
    "The annotated myeloid object does not contain an RNA assay."
  )
}

DefaultAssay(myeloid_cells) <- "RNA"

required_myeloid_metadata <- c(
  "sample_id",
  "myeloid_cluster",
  "myeloid_subtype"
)

missing_myeloid_metadata <- setdiff(
  required_myeloid_metadata,
  colnames(myeloid_cells[[]])
)

if (length(missing_myeloid_metadata) > 0) {
  stop(
    "Required myeloid metadata columns are missing: ",
    paste(
      missing_myeloid_metadata,
      collapse = ", "
    )
  )
}

if (!"umap" %in% Reductions(myeloid_cells)) {
  stop(
    "The annotated myeloid object does not contain a UMAP reduction."
  )
}

if (is.null(myeloid_cells@misc$myeloid_subtype_levels)) {
  stop(
    "myeloid_subtype_levels were not found in the object."
  )
}

if (is.null(myeloid_cells@misc$myeloid_subtype_colors)) {
  stop(
    "myeloid_subtype_colors were not found in the object."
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
    "Unexpected sample IDs in the myeloid object: ",
    paste(
      unexpected_samples,
      collapse = ", "
    )
  )
}

if (length(missing_samples) > 0) {
  stop(
    "Expected samples are missing from the myeloid object: ",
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

myeloid_subtype_levels <-
  myeloid_cells@misc$myeloid_subtype_levels

observed_myeloid_subtypes <- unique(
  as.character(myeloid_cells$myeloid_subtype)
)

unexpected_myeloid_subtypes <- setdiff(
  observed_myeloid_subtypes,
  myeloid_subtype_levels
)

empty_myeloid_subtype_levels <- setdiff(
  myeloid_subtype_levels,
  observed_myeloid_subtypes
)

if (length(unexpected_myeloid_subtypes) > 0) {
  stop(
    "Unexpected myeloid subtypes: ",
    paste(
      unexpected_myeloid_subtypes,
      collapse = ", "
    )
  )
}

if (length(empty_myeloid_subtype_levels) > 0) {
  warning(
    "The following subtype levels contain no cells: ",
    paste(
      empty_myeloid_subtype_levels,
      collapse = ", "
    )
  )
}

myeloid_cells$myeloid_subtype <- factor(
  myeloid_cells$myeloid_subtype,
  levels = myeloid_subtype_levels
)

Idents(myeloid_cells) <- "myeloid_subtype"

myeloid_colors <-
  myeloid_cells@misc$myeloid_subtype_colors

missing_colors <- setdiff(
  myeloid_subtype_levels,
  names(myeloid_colors)
)

extra_colors <- setdiff(
  names(myeloid_colors),
  myeloid_subtype_levels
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

myeloid_colors <- myeloid_colors[
  myeloid_subtype_levels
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
# 5. UMAP of annotated myeloid subtypes
# ------------------------------------------------------------

source(here("layout.R"), local = TRUE)
plot_object <- figure_object(myeloid_cells, "myeloid", "myeloid_cluster", "myeloid_subtype")

p_myeloid_umap <- DimPlot(
  plot_object,
  reduction = "umap",
  group.by = "myeloid_subtype",
  label = TRUE,
  repel = TRUE,
  label.size = LABEL_SIZE_MM,
  label.box = FALSE,
  pt.size = 0.02,
  raster = FALSE
) +
  scale_color_manual(
    values = myeloid_colors,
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
    "UMAP_myeloid_subtypes.pdf"
  ),
  plot = p_myeloid_umap,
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
# 7. Calculate both myeloid-subtype proportions
# ------------------------------------------------------------

myeloid_composition <- myeloid_cells[[]] %>%
  dplyr::count(
    sample_id,
    myeloid_subtype,
    name = "n_cells"
  ) %>%
  tidyr::complete(
    sample_id = factor(
      sample_levels,
      levels = sample_levels
    ),
    myeloid_subtype = factor(
      myeloid_subtype_levels,
      levels = myeloid_subtype_levels
    ),
    fill = list(
      n_cells = 0
    )
  ) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(
    n_retained_myeloid_cells = sum(n_cells),
    within_myeloid_proportion =
      n_cells / n_retained_myeloid_cells
  ) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(
    all_cell_counts,
    by = "sample_id"
  ) %>%
  dplyr::mutate(
    proportion_of_all_cells = n_cells / n_all_cells,
    within_myeloid_percent =
      100 * within_myeloid_proportion,
    percent_of_all_cells =
      100 * proportion_of_all_cells
  ) %>%
  dplyr::arrange(
    sample_id,
    myeloid_subtype
  )

composition_check <- myeloid_composition %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(
    n_retained_myeloid_cells =
      unique(n_retained_myeloid_cells),
    n_all_cells = unique(n_all_cells),
    sum_within_myeloid =
      sum(within_myeloid_proportion),
    sum_proportion_of_all_cells =
      sum(proportion_of_all_cells),
    .groups = "drop"
  )

print(
  composition_check
)

if (!all(
  abs(composition_check$sum_within_myeloid - 1) < 1e-8
)) {
  stop(
    "Within-myeloid proportions do not sum to 1 for every sample."
  )
}

if (any(
  composition_check$sum_proportion_of_all_cells > 1 + 1e-8
)) {
  stop(
    "Myeloid-cell counts exceed all-cell counts in one or more samples."
  )
}

write.csv(
  myeloid_composition,
  file = file.path(
    table_dir,
    "myeloid_subtype_composition_by_sample.csv"
  ),
  row.names = FALSE
)

write.csv(
  composition_check,
  file = file.path(
    table_dir,
    "myeloid_composition_check.csv"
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

    # Remove axis lines
    axis.line = element_blank(),

    # Remove tick marks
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

p_within_myeloid <- ggplot(
  myeloid_composition,
  aes(
    x = sample_id,
    y = within_myeloid_proportion,
    fill = myeloid_subtype
  )
) +
  geom_col(
    width = 0.82
  ) +
  scale_fill_manual(
    values = myeloid_colors,
    breaks = myeloid_subtype_levels,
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
    y = "Within-myeloid proportion",
    fill = NULL
  ) +
  barplot_theme

p_proportion_all_cells <- ggplot(
  myeloid_composition,
  aes(
    x = sample_id,
    y = proportion_of_all_cells,
    fill = myeloid_subtype
  )
) +
  geom_col(
    width = 0.82
  ) +
  scale_fill_manual(
    values = myeloid_colors,
    breaks = myeloid_subtype_levels,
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

p_myeloid_composition <-
  (p_within_myeloid | p_proportion_all_cells) +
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
    "StackedBar_myeloid_subtype_composition.pdf"
  ),
  plot = p_myeloid_composition,
  width = 3,
  height = 2.4,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 9. Marker DotPlot of annotated myeloid subtypes
# ------------------------------------------------------------

# Marker order for Figure S6A.

myeloid_marker_genes <- c(
  "Siglech",
  "Ly6d",
  "Zbtb46",
  "Ccr7",
  "Fscn1",
  "Clec10a",
  "Cd209a",
  "Cd209d",
  "Mcpt8",
  "Cpa3",
  "Ccr3",
  "Gapt",
  "Siglecf",
  "Il5ra",
  "Epx",
  "Alox15",
  "Il1rl1",
  "Serpinb2",
  "Sema7a",
  "Syne1",
  "S100a8",
  "Retnlg",
  "Adgre1",
  "Csf1r",
  "Kit",
  "Cd68",
  "Cd74",
  "Ptgs1",
  "Nfkb2",
  "Fnip2",
  "Ccl4",
  "Sgms2",
  "Il36g",
  "Mmp12",
  "Ipcef1",
  "Mmp8",
  "Mmp9",
  "Icam1",
  "Gbp2",
  "Il6",
  "Edn1",
  "Nos2",
  "Retnla",
  "Lpl",
  "C1qa",
  "C1qb",
  "C1qc",
  "Mertk",
  "Trem2",
  "Ms4a7",
  "Ly6c2",
  "Ly6a",
  "Zfyve9",
  "Cxcl16"
)

myeloid_marker_table <- data.frame(
  gene = myeloid_marker_genes,
  present_in_object =
    myeloid_marker_genes %in% rownames(myeloid_cells),
  stringsAsFactors = FALSE
)

write.csv(
  myeloid_marker_table,
  file = file.path(
    table_dir,
    "myeloid_subtype_marker_panel.csv"
  ),
  row.names = FALSE
)

myeloid_marker_genes_present <- myeloid_marker_genes[
  myeloid_marker_genes %in% rownames(myeloid_cells)
]

missing_myeloid_marker_genes <- setdiff(
  myeloid_marker_genes,
  myeloid_marker_genes_present
)

if (length(myeloid_marker_genes_present) == 0) {
  stop(
    "None of the selected myeloid marker genes were found."
  )
}

if (length(missing_myeloid_marker_genes) > 0) {
  warning(
    "The following myeloid marker genes were not found ",
    "and will not be plotted: ",
    paste(
      missing_myeloid_marker_genes,
      collapse = ", "
    )
  )
}

Idents(myeloid_cells) <- "myeloid_subtype"

p_myeloid_markers <- DotPlot(
  myeloid_cells,
  features = myeloid_marker_genes_present,
  group.by = "myeloid_subtype",
  assay = "RNA",
  cols = c(
    "lightgrey",
    "blue"
  ),
  scale = TRUE,
  dot.scale = 4
) +
  labs(
    x = NULL,
    y = "Myeloid subclusters",
    color = "Average expression",
    size = "Percent expressed"
  ) +
  theme_classic(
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
      face = "italic",
      colour = "black"
    ),
    axis.text.y = element_text(
      size = FONT_SIZE_PT,
      colour = "black"
    ),
    axis.ticks = element_line(
      colour = "black",
      linewidth = LINE_WIDTH_MM
    ),
    axis.line = element_blank(),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = LINE_WIDTH_MM
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_text(
      size = FONT_SIZE_PT,
      colour = "black"
    ),
    legend.text = element_text(
      size = FONT_SIZE_PT,
      colour = "black"
    ),
    legend.key.height = grid::unit(
      2.5,
      "mm"
    ),
    legend.key.width = grid::unit(
      8,
      "mm"
    ),
    plot.margin = margin(
      t = 2,
      r = 2,
      b = 2,
      l = 2,
      unit = "mm"
    )
  ) +
  guides(
    size = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      order = 1
    ),
    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",
      barwidth = grid::unit(
        18,
        "mm"
      ),
      barheight = grid::unit(
        2.5,
        "mm"
      ),
      order = 2
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "DotPlot_myeloid_subtype_markers.pdf"
  ),
  plot = p_myeloid_markers,
  width = 7,
  height = 3.2,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# Save the data used to draw the DotPlot.
write.csv(
  p_myeloid_markers$data,
  file = file.path(
    table_dir,
    "DotPlot_myeloid_subtype_markers_data.csv"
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

cat(
  "\n========================================\n"
)

cat(
  "Step 6 myeloid 02 composition analysis completed.\n"
)

cat(
  "Annotated myeloid cells analyzed:",
  ncol(myeloid_cells),
  "\n"
)

cat(
  "Number of myeloid subtypes:",
  length(myeloid_subtype_levels),
  "\n"
)

cat(
  "UMAP saved to:\n",
  file.path(
    figure_dir,
    "UMAP_myeloid_subtypes.pdf"
  ),
  "\n"
)

cat(
  "Combined barplots saved to:\n",
  file.path(
    figure_dir,
    "StackedBar_myeloid_subtype_composition.pdf"
  ),
  "\n"
)

cat(
  "Marker DotPlot saved to:\n",
  file.path(
    figure_dir,
    "DotPlot_myeloid_subtype_markers.pdf"
  ),
  "\n"
)

cat(
  "Composition table saved to:\n",
  file.path(
    table_dir,
    "myeloid_subtype_composition_by_sample.csv"
  ),
  "\n"
)

cat(
  "========================================\n"
)
