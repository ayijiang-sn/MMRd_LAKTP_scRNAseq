here::i_am("code/06_myeloid_04_DC_IL15_expression.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 6 myeloid 04: Il15 and Il15ra expression in DC subtypes
#
# Retain cDC, Ccr7+ DC, and pDC from the annotated myeloid object
# and visualize normalized RNA expression with violin plots.
# ============================================================

# ------------------------------------------------------------
# 0. Reproducibility and packages
# ------------------------------------------------------------

set.seed(12345)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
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

result_dir <- here(
  "results",
  "06_myeloid_04_DC_IL15_expression"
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
# 2. Analysis parameters
# ------------------------------------------------------------

DC_subtype_levels <- c(
  "cDC",
  "Ccr7+ DC",
  "pDC"
)

DC_subtype_colors <- c(
  "cDC" = "#41BFDD",
  "Ccr7+ DC" = "#0C4C82",
  "pDC" = "#BCE3E3"
)

# Mouse gene symbols are case-sensitive.
DC_IL15_genes <- c(
  "Il15",
  "Il15ra"
)

POINTS_PER_MM <- 2.845276
FONT_SIZE_PT <- 7
LINE_WIDTH_PT <- 0.5
LINE_WIDTH_MM <- LINE_WIDTH_PT / POINTS_PER_MM

# ------------------------------------------------------------
# 3. Load and validate the annotated myeloid object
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

required_metadata <- c(
  "myeloid_subtype",
  "sample_id"
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(myeloid_cells[[]])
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

observed_myeloid_subtypes <- unique(
  as.character(myeloid_cells$myeloid_subtype)
)

missing_DC_subtypes <- setdiff(
  DC_subtype_levels,
  observed_myeloid_subtypes
)

if (length(missing_DC_subtypes) > 0) {
  stop(
    "Expected DC subtypes are missing: ",
    paste(
      missing_DC_subtypes,
      collapse = ", "
    )
  )
}

DefaultAssay(myeloid_cells) <- "RNA"

# Join Seurat v5 RNA layers before fetching normalized expression.
# This does not integrate or batch-correct the samples.
if (length(Layers(myeloid_cells[["RNA"]])) > 1) {
  myeloid_cells <- JoinLayers(
    myeloid_cells,
    assay = "RNA"
  )
}

if (!"data" %in% Layers(myeloid_cells[["RNA"]])) {
  stop(
    "The RNA assay does not contain a normalized data layer."
  )
}

missing_IL15_genes <- setdiff(
  DC_IL15_genes,
  rownames(myeloid_cells[["RNA"]])
)

if (length(missing_IL15_genes) > 0) {
  stop(
    "Genes were not found in the RNA assay: ",
    paste(
      missing_IL15_genes,
      collapse = ", "
    )
  )
}

# ------------------------------------------------------------
# 4. Retain the three DC subtypes and extract expression
# ------------------------------------------------------------

DC_cells_to_keep <- colnames(myeloid_cells)[
  as.character(myeloid_cells$myeloid_subtype) %in%
    DC_subtype_levels
]

DC_cells <- subset(
  myeloid_cells,
  cells = DC_cells_to_keep
)

rm(myeloid_cells)
gc()

if (ncol(DC_cells) == 0) {
  stop(
    "No cDC, Ccr7+ DC, or pDC cells remained after filtering."
  )
}

DC_cells$myeloid_subtype <- factor(
  DC_cells$myeloid_subtype,
  levels = DC_subtype_levels
)

DC_expression_data <- FetchData(
  DC_cells,
  vars = c(
    "myeloid_subtype",
    "sample_id",
    DC_IL15_genes
  ),
  layer = "data"
) %>%
  tibble::rownames_to_column(
    var = "cell_barcode"
  ) %>%
  dplyr::mutate(
    myeloid_subtype = factor(
      myeloid_subtype,
      levels = DC_subtype_levels
    )
  )

write.csv(
  DC_expression_data,
  file = file.path(
    table_dir,
    "DC_Il15_Il15ra_normalized_expression_per_cell.csv"
  ),
  row.names = FALSE
)

DC_expression_long <- DC_expression_data %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(DC_IL15_genes),
    names_to = "gene",
    values_to = "normalized_expression"
  )

DC_expression_summary <- DC_expression_long %>%
  dplyr::group_by(
    myeloid_subtype,
    gene
  ) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_expressing = sum(normalized_expression > 0),
    percent_expressing = 100 * mean(normalized_expression > 0),
    mean_expression = mean(normalized_expression),
    median_expression = median(normalized_expression),
    .groups = "drop"
  ) %>%
  dplyr::arrange(
    gene,
    myeloid_subtype
  )

write.csv(
  DC_expression_summary,
  file = file.path(
    table_dir,
    "DC_Il15_Il15ra_expression_summary.csv"
  ),
  row.names = FALSE
)

print(DC_expression_summary)

# ------------------------------------------------------------
# 5. Violin-plot theme
# ------------------------------------------------------------

DC_violin_theme <- theme_classic(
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
    axis.ticks = element_line(
      colour = "black",
      linewidth = LINE_WIDTH_MM
    ),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = LINE_WIDTH_MM
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    plot.margin = margin(
      t = 2,
      r = 2,
      b = 2,
      l = 2,
      unit = "mm"
    )
  )

# ------------------------------------------------------------
# 6. Function for one gene-specific violin plot
# ------------------------------------------------------------

make_DC_violin_plot <- function(
    plot_data,
    gene_name,
    show_x_axis = TRUE) {
  gene_plot_data <- plot_data %>%
    dplyr::filter(
      gene == gene_name
    )

  p <- ggplot(
    gene_plot_data,
    aes(
      x = myeloid_subtype,
      y = normalized_expression,
      fill = myeloid_subtype
    )
  ) +
    geom_violin(
      scale = "width",
      trim = TRUE,
      colour = "black",
      linewidth = LINE_WIDTH_MM,
      na.rm = TRUE
    ) +
    geom_boxplot(
      width = 0.16,
      outlier.shape = NA,
      fill = NA,
      colour = "black",
      linewidth = LINE_WIDTH_MM,
      na.rm = TRUE
    ) +
    scale_fill_manual(
      values = DC_subtype_colors,
      breaks = DC_subtype_levels,
      drop = FALSE
    ) +
    scale_x_discrete(
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(
          0,
          0.05
        )
      )
    ) +
    labs(
      x = NULL,
      y = bquote(italic(.(gene_name)))
    ) +
    DC_violin_theme

  if (!show_x_axis) {
    p <- p +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        plot.margin = margin(
          t = 2,
          r = 2,
          b = 0.5,
          l = 2,
          unit = "mm"
        )
      )
  } else {
    p <- p +
      theme(
        plot.margin = margin(
          t = 0.5,
          r = 2,
          b = 2,
          l = 2,
          unit = "mm"
        )
      )
  }

  return(p)
}

# ------------------------------------------------------------
# 7. Plot Il15 and Il15ra expression
# ------------------------------------------------------------

p_DC_Il15_shared <- make_DC_violin_plot(
  plot_data = DC_expression_long,
  gene_name = "Il15",
  show_x_axis = FALSE
)

p_DC_Il15ra_shared <- make_DC_violin_plot(
  plot_data = DC_expression_long,
  gene_name = "Il15ra",
  show_x_axis = TRUE
)

p_DC_IL15_combined <-
  p_DC_Il15_shared /
  p_DC_Il15ra_shared +
  plot_layout(
    ncol = 1,
    heights = c(
      1,
      1
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "Violin_DC_Il15_Il15ra_expression.pdf"
  ),
  plot = p_DC_IL15_combined,
  width = 1.5,
  height = 2.6,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 8. Save reproducibility information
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
# 9. Final summary
# ------------------------------------------------------------

cat("\n========================================\n")
cat("Step 6 myeloid DC Il15/Il15ra analysis completed.\n")
cat("Retained DC cells:", ncol(DC_cells), "\n")
cat(
  "DC subtypes:",
  paste(
    DC_subtype_levels,
    collapse = ", "
  ),
  "\n"
)
cat("Figures saved to:\n", figure_dir, "\n")
cat("Tables saved to:\n", table_dir, "\n")
cat("========================================\n")
