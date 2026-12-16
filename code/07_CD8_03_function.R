here::i_am("code/07_CD8_03_function.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 7 CD8 03: Cytotoxic-effector gene expression
#
# Remove the provisional ILC1-like population and compare the
# expression of selected effector and NKG2D-related genes in the
# total retained CD8 population across four experimental samples.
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

result_dir <- here(
  "results",
  "07_CD8_03_function"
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

required_metadata <- c(
  "sample_id",
  "CD8_subtype"
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(cd8_cells[[]])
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

# ------------------------------------------------------------
# 3. Define sample and CD8-subtype order
# ------------------------------------------------------------

sample_levels <- c(
  "WT",
  "WTPD1",
  "Mlh1Msh2dKO",
  "Mlh1Msh2dKOPD1"
)

CD8_subtype_levels <- c(
  "CD8 01",
  "CD8 02",
  "CD8 03",
  "CD8 04",
  "CD8 05",
  "CD8 06"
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

observed_CD8_subtypes <- unique(
  as.character(cd8_cells$CD8_subtype)
)

missing_CD8_subtypes <- setdiff(
  CD8_subtype_levels,
  observed_CD8_subtypes
)

if (length(missing_CD8_subtypes) > 0) {
  stop(
    "Expected CD8 subtypes are missing: ",
    paste(
      missing_CD8_subtypes,
      collapse = ", "
    )
  )
}

# ------------------------------------------------------------
# 4. Remove ILC1-like cells and retain CD8 01-CD8 06
# ------------------------------------------------------------

# Keeping only the six explicitly defined CD8 subtypes removes
# cells annotated as either ILC1-like or the earlier ILC-like label.
CD8_cells_to_keep <- colnames(cd8_cells)[
  as.character(cd8_cells$CD8_subtype) %in%
    CD8_subtype_levels
]

cd8_only <- subset(
  cd8_cells,
  cells = CD8_cells_to_keep
)

if (ncol(cd8_only) == 0) {
  stop(
    "No cells remained after retaining CD8 01-CD8 06."
  )
}

cd8_only$sample_id <- factor(
  cd8_only$sample_id,
  levels = sample_levels
)

cd8_only$CD8_subtype <- factor(
  cd8_only$CD8_subtype,
  levels = CD8_subtype_levels
)

retained_subtypes <- unique(
  as.character(cd8_only$CD8_subtype)
)

unexpected_retained_subtypes <- setdiff(
  retained_subtypes,
  CD8_subtype_levels
)

if (length(unexpected_retained_subtypes) > 0) {
  stop(
    "Non-CD8 subtypes remained after subsetting: ",
    paste(
      unexpected_retained_subtypes,
      collapse = ", "
    )
  )
}

# ------------------------------------------------------------
# 5. Count retained total CD8 cells by sample
# ------------------------------------------------------------

CD8_sample_counts <- cd8_only[[]] %>%
  dplyr::count(
    sample_id,
    name = "n_cells",
    .drop = FALSE
  ) %>%
  dplyr::arrange(sample_id)

print(
  CD8_sample_counts
)

if (any(CD8_sample_counts$n_cells == 0)) {
  stop(
    "At least one sample contains zero retained CD8 cells."
  )
}

write.csv(
  CD8_sample_counts,
  file = file.path(
    table_dir,
    "CD8_cell_counts_by_sample.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Define cytotoxic-effector genes
# ------------------------------------------------------------

# Mouse gene symbols:
# TRAIL = Tnfsf10; FASL = Fasl; ICAM-1 = Icam1.
CD8_effector_genes <- c(
  "Gzma",
  "Gzmb",
  "Gzmk",
  "Prf1",
  "Ifng",
  "Tnf",
  "Tnfsf10",
  "Fasl",
  "Icam1"
)

CD8_effector_genes_present <- intersect(
  CD8_effector_genes,
  rownames(cd8_only)
)

CD8_effector_genes_missing <- setdiff(
  CD8_effector_genes,
  CD8_effector_genes_present
)

if (length(CD8_effector_genes_missing) > 0) {
  warning(
    "The following effector genes are absent and will not be plotted: ",
    paste(
      CD8_effector_genes_missing,
      collapse = ", "
    )
  )
}

if (length(CD8_effector_genes_present) == 0) {
  stop(
    "None of the requested effector genes are present in the object."
  )
}

write.csv(
  data.frame(
    display_name = c(
      "GZMA",
      "GZMB",
      "GZMK",
      "IFN-gamma",
      "PFN",
      "TNF",
      "TRAIL",
      "FASL",
      "ICAM-1"
    ),
    mouse_gene_symbol = CD8_effector_genes,
    present_in_object = CD8_effector_genes %in%
      CD8_effector_genes_present
  ),
  file = file.path(
    table_dir,
    "CD8_effector_gene_panel.csv"
  ),
  row.names = FALSE
)

# NKG2D receptor complex and related NK-like receptor genes.
CD8_NKG2D_related_genes <- c(
  "Klrk1",
  "Hcst",
  "Tyrobp",
  "Klrc2",
  "Klrc3",
  "Klrd1"
)

CD8_NKG2D_related_genes_present <- intersect(
  CD8_NKG2D_related_genes,
  rownames(cd8_only)
)

CD8_NKG2D_related_genes_missing <- setdiff(
  CD8_NKG2D_related_genes,
  CD8_NKG2D_related_genes_present
)

if (length(CD8_NKG2D_related_genes_missing) > 0) {
  warning(
    "The following NKG2D-related genes are absent and will not be plotted: ",
    paste(
      CD8_NKG2D_related_genes_missing,
      collapse = ", "
    )
  )
}

if (length(CD8_NKG2D_related_genes_present) == 0) {
  stop(
    "None of the requested NKG2D-related genes are present in the object."
  )
}

write.csv(
  data.frame(
    mouse_gene_symbol = CD8_NKG2D_related_genes,
    present_in_object = CD8_NKG2D_related_genes %in%
      CD8_NKG2D_related_genes_present
  ),
  file = file.path(
    table_dir,
    "CD8_NKG2D_related_gene_panel.csv"
  ),
  row.names = FALSE
)

# Chemokine receptors involved in CD8 T-cell recruitment,
# trafficking, retention, and differentiation.
CD8_chemokine_receptor_genes <- c(
  "Ccr2",
  "Ccr5",
  "Ccr6",
  "Ccr7",
  "Ccr8",
  "Cxcr3",
  "Cxcr4",
  "Cxcr5",
  "Cxcr6",
  "Cx3cr1",
  "Gpr183"
)

CD8_chemokine_receptor_genes_present <- intersect(
  CD8_chemokine_receptor_genes,
  rownames(cd8_only)
)

CD8_chemokine_receptor_genes_missing <- setdiff(
  CD8_chemokine_receptor_genes,
  CD8_chemokine_receptor_genes_present
)

if (length(CD8_chemokine_receptor_genes_missing) > 0) {
  warning(
    "The following chemokine-receptor genes are absent and will not be plotted: ",
    paste(
      CD8_chemokine_receptor_genes_missing,
      collapse = ", "
    )
  )
}

if (length(CD8_chemokine_receptor_genes_present) == 0) {
  stop(
    "None of the requested chemokine-receptor genes are present in the object."
  )
}

write.csv(
  data.frame(
    mouse_gene_symbol = CD8_chemokine_receptor_genes,
    present_in_object = CD8_chemokine_receptor_genes %in%
      CD8_chemokine_receptor_genes_present
  ),
  file = file.path(
    table_dir,
    "CD8_chemokine_receptor_gene_panel.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Figure parameters
# ------------------------------------------------------------

POINTS_PER_MM <- 2.845276

FONT_SIZE_PT <- 7
LINE_WIDTH_PT <- 0.5
LINE_WIDTH_MM <- LINE_WIDTH_PT / POINTS_PER_MM

# ------------------------------------------------------------
# 8. Effector-gene DotPlot for total CD8 cells by sample
# ------------------------------------------------------------
p_CD8_effector_dotplot <- DotPlot(
  cd8_only,
  features = CD8_effector_genes_present,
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

    axis.text.x = element_text(
      size = FONT_SIZE_PT,
      face = "italic",
      angle = 45,
      hjust = 1,
      vjust = 1,
      colour = "black"
    ),

    axis.text.y = element_text(
      size = 6,
      colour = "black"
    ),

    axis.line = element_blank(),
    axis.ticks = element_blank(),

    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = LINE_WIDTH_MM
    ),

    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),

    # Place legends vertically on the right
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",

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
      2.5,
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
      0.5,
      "mm"
    ),

    legend.box.spacing = grid::unit(
      0.8,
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
      ncol = 1,
      order = 1,

      keywidth = grid::unit(
        2.5,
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
      direction = "vertical",

      label.theme = element_text(
        size = 5,
        angle = 0,
        hjust = 0,
        vjust = 0.5,
        colour = "black"
      ),

      barwidth = grid::unit(
        1.3,
        "mm"
      ),

      barheight = grid::unit(
        12,
        "mm"
      ),

      ticks = TRUE,
      order = 2
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "DotPlot_total_CD8_effector_genes_by_sample.pdf"
  ),
  plot = p_CD8_effector_dotplot,
  width = 2.8,
  height = 1.1,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

write.csv(
  p_CD8_effector_dotplot$data,
  file = file.path(
    table_dir,
    "DotPlot_total_CD8_effector_genes_by_sample_data.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. NKG2D-related DotPlot for total CD8 cells by sample
# ------------------------------------------------------------

p_CD8_NKG2D_related_dotplot <- DotPlot(
  cd8_only,
  features = CD8_NKG2D_related_genes_present,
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
  p_CD8_effector_dotplot$theme +
  guides(
    size = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1,
      order = 1,
      keywidth = grid::unit(3, "mm"),
      keyheight = grid::unit(2.5, "mm"),
      override.aes = list(alpha = 1)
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
      barwidth = grid::unit(15, "mm"),
      barheight = grid::unit(1.3, "mm"),
      ticks = TRUE,
      order = 2
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "DotPlot_total_CD8_NKG2D_related_genes_by_sample.pdf"
  ),
  plot = p_CD8_NKG2D_related_dotplot,
  width = 2.6,
  height = 1.1,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

write.csv(
  p_CD8_NKG2D_related_dotplot$data,
  file = file.path(
    table_dir,
    "DotPlot_total_CD8_NKG2D_related_genes_by_sample_data.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Chemokine-receptor DotPlot for total CD8 cells by sample
# ------------------------------------------------------------

p_CD8_chemokine_receptor_dotplot <- DotPlot(
  cd8_only,
  features = CD8_chemokine_receptor_genes_present,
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
  p_CD8_effector_dotplot$theme +
  guides(
    size = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      ncol = 1,
      order = 1,
      keywidth = grid::unit(
        2.5,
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
      direction = "vertical",
      label.theme = element_text(
        size = 5,
        angle = 0,
        hjust = 0,
        vjust = 0.5,
        colour = "black"
      ),
      barwidth = grid::unit(
        1.3,
        "mm"
      ),
      barheight = grid::unit(
        12,
        "mm"
      ),
      ticks = TRUE,
      order = 2
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "DotPlot_total_CD8_chemokine_receptors_by_sample.pdf"
  ),
  plot = p_CD8_chemokine_receptor_dotplot,
  width = 3,
  height = 1.1,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

write.csv(
  p_CD8_chemokine_receptor_dotplot$data,
  file = file.path(
    table_dir,
    "DotPlot_total_CD8_chemokine_receptors_by_sample_data.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. Prepare per-cell expression data for boxplots
# ------------------------------------------------------------

group_colors <- c(
  "WT"             = "#F1F6F6",
  "WTPD1"          = "#C3E8E8",
  "Mlh1Msh2dKO"    = "#60C0E0",
  "Mlh1Msh2dKOPD1" = "#20457B"
)

get_long_expression_data <- function(
  object,
  genes
) {
  expression_data <- FetchData(
    object,
    vars = c(
      "sample_id",
      genes
    ),
    layer = "data",
    clean = FALSE
  ) %>%
    tibble::rownames_to_column(
      var = "cell_id"
    ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(genes),
      names_to = "gene",
      values_to = "expression"
    ) %>%
    dplyr::mutate(
      sample_id = factor(
        sample_id,
        levels = sample_levels
      ),
      gene = factor(
        gene,
        levels = genes
      )
    )

  expression_data
}

CD8_effector_expression <- get_long_expression_data(
  cd8_only,
  CD8_effector_genes_present
)

CD8_NKG2D_related_expression <- get_long_expression_data(
  cd8_only,
  CD8_NKG2D_related_genes_present
)

CD8_chemokine_receptor_expression <- get_long_expression_data(
  cd8_only,
  CD8_chemokine_receptor_genes_present
)

write.csv(
  CD8_effector_expression,
  file = file.path(
    table_dir,
    "PerCell_total_CD8_effector_gene_expression.csv"
  ),
  row.names = FALSE
)

write.csv(
  CD8_NKG2D_related_expression,
  file = file.path(
    table_dir,
    "PerCell_total_CD8_NKG2D_related_gene_expression.csv"
  ),
  row.names = FALSE
)

write.csv(
  CD8_chemokine_receptor_expression,
  file = file.path(
    table_dir,
    "PerCell_total_CD8_chemokine_receptor_expression.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. Save reproducibility information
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
