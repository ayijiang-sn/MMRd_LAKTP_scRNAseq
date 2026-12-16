here::i_am("code/05_tumor_cell_analysis.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 5: Tumor-cell analysis
#
# Extract annotated tumor cells and visualize interferon-
# stimulated gene expression across the four samples.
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
  "05_tumor_cell_analysis"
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

if (!"Tumor cell" %in% unique(as.character(combined$cell_type))) {
  stop(
    "No cells annotated as 'Tumor cell' were found."
  )
}

# ------------------------------------------------------------
# 3. Extract tumor cells
# ------------------------------------------------------------

tumor_cells <- subset(
  combined,
  subset = cell_type == "Tumor cell"
)

DefaultAssay(tumor_cells) <- "RNA"

if (ncol(tumor_cells) == 0) {
  stop(
    "Tumor-cell subset contains no cells."
  )
}

# The full annotated object is no longer needed.
rm(combined)
gc()

cat(
  "Tumor cells retained:",
  ncol(tumor_cells),
  "\n"
)

# ------------------------------------------------------------
# 4. Set sample order and summarize tumor-cell numbers
# ------------------------------------------------------------

sample_levels <- c(
  "WT",
  "WTPD1",
  "Mlh1Msh2dKO",
  "Mlh1Msh2dKOPD1"
)

observed_samples <- unique(
  as.character(tumor_cells$sample_id)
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
    "Unexpected sample IDs in the tumor-cell subset: ",
    paste(
      unexpected_samples,
      collapse = ", "
    )
  )
}

if (length(missing_samples) > 0) {
  stop(
    "Tumor cells are missing from the following samples: ",
    paste(
      missing_samples,
      collapse = ", "
    )
  )
}

tumor_cells$sample_id <- factor(
  tumor_cells$sample_id,
  levels = sample_levels
)

Idents(tumor_cells) <- "sample_id"

tumor_cell_counts <- tumor_cells[[]] %>%
  dplyr::count(
    sample_id,
    name = "n_tumor_cells"
  ) %>%
  dplyr::arrange(sample_id)

print(
  tumor_cell_counts
)

write.csv(
  tumor_cell_counts,
  file = file.path(
    table_dir,
    "tumor_cell_counts_by_sample.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Define ISG panel
# ------------------------------------------------------------
# Representative interferon-response genes, including canonical
# antiviral ISGs and IFN-associated chemokines relevant to tumor
# immune activation.

isg_genes <- c(
  "Stat1",
  "Irf1",
  "Irf7",
  "Isg15",
  "Ifit1",
  "Ifit2",
  "Ifit3",
  "Mx1",
  "Oas1a",
  "Oas2",
  "Rsad2",
  "Usp18",
  "Gbp2",
  "Cxcl9",
  "Cxcl10"
)

isg_panel_table <- data.frame(
  gene = isg_genes,
  present_in_object = isg_genes %in% rownames(tumor_cells),
  stringsAsFactors = FALSE
)

write.csv(
  isg_panel_table,
  file = file.path(
    table_dir,
    "tumor_ISG_panel.csv"
  ),
  row.names = FALSE
)

isg_genes_present <- isg_genes[
  isg_genes %in% rownames(tumor_cells)
]

missing_isg_genes <- setdiff(
  isg_genes,
  isg_genes_present
)

if (length(isg_genes_present) == 0) {
  stop(
    "None of the selected ISG genes were found in the tumor-cell object."
  )
}

if (length(missing_isg_genes) > 0) {
  warning(
    "The following ISG genes were not found and will not be plotted: ",
    paste(
      missing_isg_genes,
      collapse = ", "
    )
  )
}

cat(
  "ISG genes included:",
  length(isg_genes_present),
  "of",
  length(isg_genes),
  "\n"
)

# ------------------------------------------------------------
# 6. ISG DotPlot across samples
# ------------------------------------------------------------

POINTS_PER_MM <- 2.845276

FONT_SIZE_PT <- 7
LINE_WIDTH_PT <- 0.5
LINE_WIDTH_MM <- LINE_WIDTH_PT / POINTS_PER_MM

p_tumor_isg <- DotPlot(
  tumor_cells,
  features = isg_genes_present,
  group.by = "sample_id",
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
    y = NULL,
    color = "Average expression",
    size = "Percent expressed"
  ) +
  theme_classic(
    base_size = FONT_SIZE_PT
  ) +
  theme(
    plot.title = element_blank(),
    axis.title = element_blank(),

    # Gene names
    axis.text.x = element_text(
      size = FONT_SIZE_PT,
      face = "italic",
      angle = 45,
      hjust = 1,
      vjust = 1,
      colour = "black"
    ),

    # Sample names
    axis.text.y = element_text(
      size = FONT_SIZE_PT,
      angle = 30,
      hjust = 1,
      vjust = 0.5,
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

    # Compact legends below the plot
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",

    legend.title = element_text(
      size = 5.5,
      colour = "black",
      lineheight = 0.9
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
      0.4,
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
    size = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1,
      order = 1,

      keywidth = grid::unit(
        3,
        "mm"
      ),

      keyheight = grid::unit(
        2.5,
        "mm"
      ),

      override.aes = list(
        alpha = 1
      )
    ),

    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",

      label.theme = element_text(
        size = 5,
        angle = 45,
        hjust = 1,
        vjust = 1,
        colour = "black"
      ),

      barwidth = grid::unit(
        12,
        "mm"
      ),

      barheight = grid::unit(
        1.3,
        "mm"
      ),

      ticks = TRUE,
      order = 2
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "DotPlot_tumor_ISG_by_sample_horizontal.pdf"
  ),
  plot = p_tumor_isg,
  width = 2.7,
  height = 1.6,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# Save the data used to draw the DotPlot.
write.csv(
  p_tumor_isg$data,
  file = file.path(
    table_dir,
    "DotPlot_tumor_ISG_by_sample_data.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Save tumor-cell object
# ------------------------------------------------------------

output_object <- file.path(
  object_dir,
  "05_tumor_cells_sObj.rds"
)

saveRDS(
  tumor_cells,
  file = output_object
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

cat(
  "\n========================================\n"
)

cat(
  "Step 5 tumor-cell analysis completed.\n"
)

cat(
  "Tumor cells retained:",
  ncol(tumor_cells),
  "\n"
)

cat(
  "Number of samples:",
  length(sample_levels),
  "\n"
)

cat(
  "ISG genes plotted:",
  length(isg_genes_present),
  "of",
  length(isg_genes),
  "\n"
)

cat(
  "Tumor-cell object saved to:\n",
  output_object,
  "\n"
)

cat(
  "Figures saved to:\n",
  figure_dir,
  "\n"
)

cat(
  "Tables saved to:\n",
  table_dir,
  "\n"
)

cat(
  "========================================\n"
)
