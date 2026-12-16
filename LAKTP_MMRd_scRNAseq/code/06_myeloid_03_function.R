here::i_am("code/06_myeloid_03_function.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 6 myeloid 03: Functional-program analysis
#
# Calculate per-cell transcriptional scores for:
#   1. the phagocytosis program
#   2. the T-cell-supporting program
#
# Project both scores onto the annotated myeloid UMAP and
# summarize their distributions across samples.
#
# These scores represent transcriptional programs and should
# not be interpreted as direct functional measurements.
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
  "06_myeloid_03_function"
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

# ------------------------------------------------------------
# 3. Set sample and myeloid-subtype order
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

if (!is.null(myeloid_cells@misc$myeloid_subtype_levels)) {
  myeloid_subtype_levels <-
    myeloid_cells@misc$myeloid_subtype_levels
} else {
  myeloid_subtype_levels <- unique(
    as.character(myeloid_cells$myeloid_subtype)
  )
}

unexpected_myeloid_subtypes <- setdiff(
  unique(as.character(myeloid_cells$myeloid_subtype)),
  myeloid_subtype_levels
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

myeloid_cells$myeloid_subtype <- factor(
  myeloid_cells$myeloid_subtype,
  levels = myeloid_subtype_levels
)

Idents(myeloid_cells) <- "myeloid_subtype"

# ------------------------------------------------------------
# 4. Figure and AddModuleScore parameters
# ------------------------------------------------------------

# ggplot2 theme text sizes are specified in points.
# ggplot2 line widths are specified in mm.
POINTS_PER_MM <- 2.845276

FONT_SIZE_PT <- 7
LINE_WIDTH_PT <- 0.5
LINE_WIDTH_MM <- LINE_WIDTH_PT / POINTS_PER_MM

MODULE_SCORE_NBIN <- 24
MODULE_SCORE_CTRL <- 100
MODULE_SCORE_SEED <- 12345

# ------------------------------------------------------------
# 5. Define and validate functional-program gene sets
# ------------------------------------------------------------

myeloid_phagocytosis_program_genes <- c(
  # Fc gamma receptors: opsonized target recognition
  "Fcgr1",
  "Fcgr2b",
  "Fcgr3",

  # Scavenger and engulfment receptors
  "Cd36",
  "Msr1",
  "Marco",
  "Mertk",
  "Axl",
  "Trem2",

  # Complement and integrin-mediated recognition
  "Itgam",
  "Itgax",
  "C3ar1",
  "C5ar1",
  "C1qa",
  "C1qb",
  "C1qc",
  "C3",

  # NADPH oxidase complex
  "Cyba",
  "Cybb",
  "Ncf1",
  "Ncf2",
  "Ncf4",

  # Phagosome maturation and lysosomal proteolysis
  "Ctsa",
  "Ctsb",
  "Ctsd",
  "Ctsl",
  "Ctss",
  "Ctsz",
  "Lamp1",
  "Rab5a",
  "Rab7"
)

myeloid_tcell_supporting_program_genes <- c(
  # MHC-I antigen processing and presentation
  "H2-K1",
  "H2-D1",
  "B2m",
  "Tap1",
  "Tap2",

  # MHC-II antigen processing and presentation
  "H2-Aa",
  "H2-Ab1",
  "H2-Eb1",
  "Cd74",

  # Co-stimulatory ligands
  "Cd40",
  "Cd70",
  "Cd80",
  "Cd86",
  "Icosl",
  "Tnfsf9",

  # Cytokines supporting T-cell responses
  "Il12a",
  "Il12b",
  "Il15",
  "Il15ra",
  "Il18",
  "Il27",
  "Tnf",

  # Effector T-cell-recruiting chemokines
  "Cxcl9",
  "Cxcl10",
  "Cxcl11",
  "Cxcl16"
)

all_function_genes <- unique(
  c(
    myeloid_phagocytosis_program_genes,
    myeloid_tcell_supporting_program_genes
  )
)

function_gene_availability <- data.frame(
  gene = all_function_genes,
  program = ifelse(
    all_function_genes %in%
      myeloid_phagocytosis_program_genes,
    "Phagocytosis",
    "T-cell supporting"
  ),
  present_in_object =
    all_function_genes %in% rownames(myeloid_cells),
  stringsAsFactors = FALSE
)

# Mark genes included in both programs explicitly.
shared_function_genes <- intersect(
  myeloid_phagocytosis_program_genes,
  myeloid_tcell_supporting_program_genes
)

if (length(shared_function_genes) > 0) {
  function_gene_availability$program[
    function_gene_availability$gene %in%
      shared_function_genes
  ] <- "Phagocytosis; T-cell supporting"
}

write.csv(
  function_gene_availability,
  file = file.path(
    table_dir,
    "myeloid_function_gene_availability.csv"
  ),
  row.names = FALSE
)

myeloid_phagocytosis_genes_present <-
  myeloid_phagocytosis_program_genes[
    myeloid_phagocytosis_program_genes %in%
      rownames(myeloid_cells)
  ]

myeloid_tcell_supporting_genes_present <-
  myeloid_tcell_supporting_program_genes[
    myeloid_tcell_supporting_program_genes %in%
      rownames(myeloid_cells)
  ]

missing_myeloid_phagocytosis_genes <- setdiff(
  myeloid_phagocytosis_program_genes,
  myeloid_phagocytosis_genes_present
)

missing_myeloid_tcell_supporting_genes <- setdiff(
  myeloid_tcell_supporting_program_genes,
  myeloid_tcell_supporting_genes_present
)

if (length(myeloid_phagocytosis_genes_present) < 5) {
  stop(
    "Fewer than five phagocytosis-program genes were found."
  )
}

if (length(myeloid_tcell_supporting_genes_present) < 5) {
  stop(
    "Fewer than five T-cell-supporting program genes were found."
  )
}

if (length(missing_myeloid_phagocytosis_genes) > 0) {
  warning(
    "Phagocytosis-program genes not found and omitted: ",
    paste(
      missing_myeloid_phagocytosis_genes,
      collapse = ", "
    )
  )
}

if (length(missing_myeloid_tcell_supporting_genes) > 0) {
  warning(
    "T-cell-supporting program genes not found and omitted: ",
    paste(
      missing_myeloid_tcell_supporting_genes,
      collapse = ", "
    )
  )
}

# ------------------------------------------------------------
# 6. Calculate per-cell module scores
# ------------------------------------------------------------

myeloid_cells <- AddModuleScore(
  object = myeloid_cells,
  features = list(
    myeloid_phagocytosis_genes_present
  ),
  assay = "RNA",
  nbin = MODULE_SCORE_NBIN,
  ctrl = MODULE_SCORE_CTRL,
  name = "Myeloid_Phagocytosis_Temp",
  seed = MODULE_SCORE_SEED,
  search = FALSE
)

myeloid_cells$myeloid_phagocytosis_score <-
  myeloid_cells$Myeloid_Phagocytosis_Temp1

myeloid_cells[["Myeloid_Phagocytosis_Temp1"]] <- NULL

myeloid_cells <- AddModuleScore(
  object = myeloid_cells,
  features = list(
    myeloid_tcell_supporting_genes_present
  ),
  assay = "RNA",
  nbin = MODULE_SCORE_NBIN,
  ctrl = MODULE_SCORE_CTRL,
  name = "Myeloid_Tcell_Supporting_Temp",
  seed = MODULE_SCORE_SEED,
  search = FALSE
)

myeloid_cells$myeloid_tcell_supporting_score <-
  myeloid_cells$Myeloid_Tcell_Supporting_Temp1

myeloid_cells[["Myeloid_Tcell_Supporting_Temp1"]] <- NULL

# ------------------------------------------------------------
# 7. Project functional-program scores onto the UMAP
# ------------------------------------------------------------

function_umap_theme <- theme_classic(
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

    # Place each color legend below its UMAP
    legend.position = "bottom",
    legend.direction = "horizontal",

    legend.title = element_text(
      size = 5.5,
      colour = "black",
      lineheight = 0.9
    ),

    legend.text = element_text(
      size = 5.5,
      colour = "black"
    ),

    legend.spacing.y = grid::unit(
      0.5,
      "mm"
    ),

    legend.margin = margin(
      t = 0.5,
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
  )

function_colorbar_guide <- guides(
  color = guide_colorbar(
    direction = "horizontal",

    title.position = "top",
    title.hjust = 0.5,

    title.theme = element_text(
      size = 5.5,
      lineheight = 0.9
    ),

    barwidth = grid::unit(
      16,
      "mm"
    ),

    barheight = grid::unit(
      1.5,
      "mm"
    ),

    ticks = TRUE,

    frame.colour = "black",
    frame.linewidth = LINE_WIDTH_MM
  )
)

source(here("layout.R"), local = TRUE)
plot_object <- figure_object(myeloid_cells, "myeloid", "myeloid_cluster", "myeloid_subtype")

p_myeloid_phagocytosis_umap <- FeaturePlot(
  plot_object,
  features = "myeloid_phagocytosis_score",
  reduction = "umap",
  cols = c(
    "lightgrey",
    "blue"
  ),
  min.cutoff = "q05",
  max.cutoff = "q95",
  pt.size = 0.05,
  order = TRUE,
  raster = FALSE,
  combine = FALSE
)[[1]] +
  labs(
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Phagocytosis program score"
  ) +
  coord_fixed() +
  function_umap_theme +
  function_colorbar_guide

p_myeloid_tcell_supporting_umap <- FeaturePlot(
  plot_object,
  features = "myeloid_tcell_supporting_score",
  reduction = "umap",
  cols = c(
    "lightgrey",
    "blue"
  ),
  min.cutoff = "q05",
  max.cutoff = "q95",
  pt.size = 0.05,
  order = TRUE,
  raster = FALSE,
  combine = FALSE
)[[1]] +
  labs(
    x = "UMAP 1",
    y = "UMAP 2",
    color = "T-cell supporting program score"
  ) +
  coord_fixed() +
  function_umap_theme +
  function_colorbar_guide

p_myeloid_function_umaps <-
  p_myeloid_phagocytosis_umap |
  p_myeloid_tcell_supporting_umap

ggsave(
  filename = file.path(
    figure_dir,
    "UMAP_myeloid_function_program_scores.pdf"
  ),
  plot = p_myeloid_function_umaps,
  width = 3,
  height = 2,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 8. Compare score distributions across samples
# ------------------------------------------------------------

function_score_data <- myeloid_cells[[]] %>%
  dplyr::select(
    sample_id,
    myeloid_subtype,
    myeloid_phagocytosis_score,
    myeloid_tcell_supporting_score
  )

function_score_data$cell_barcode <- rownames(
  function_score_data
)

function_score_data <- function_score_data %>%
  dplyr::select(
    cell_barcode,
    dplyr::everything()
  )

write.csv(
  function_score_data,
  file = file.path(
    table_dir,
    "myeloid_function_scores_per_cell.csv"
  ),
  row.names = FALSE
)

# Use the same sample colors throughout both boxplots.
group_colors <- c(
  "WT" = "#F1F6F6",
  "WTPD1" = "#C3E8E8",
  "Mlh1Msh2dKO" = "#60C0E0",
  "Mlh1Msh2dKOPD1" = "#20457B"
)

if (!identical(names(group_colors), sample_levels)) {
  stop(
    "The names and order of group_colors must match sample_levels."
  )
}

# Phagocytosis is evaluated only in Mac 01 cells.
phagocytosis_boxplot_subtypes <- "Mac 01"

# The T-cell-supporting program is evaluated in Mac 01 and
# conventional or migratory dendritic cells.
tcell_supporting_boxplot_subtypes <- c(
  "Mac 01",
  "Ccr7+ DC",
  "cDC"
)

required_boxplot_subtypes <- unique(
  c(
    phagocytosis_boxplot_subtypes,
    tcell_supporting_boxplot_subtypes
  )
)

missing_boxplot_subtypes <- setdiff(
  required_boxplot_subtypes,
  unique(as.character(function_score_data$myeloid_subtype))
)

if (length(missing_boxplot_subtypes) > 0) {
  stop(
    "The following subtypes required for the boxplots are missing: ",
    paste(
      missing_boxplot_subtypes,
      collapse = ", "
    )
  )
}

phagocytosis_boxplot_data <- function_score_data %>%
  dplyr::filter(
    myeloid_subtype %in% phagocytosis_boxplot_subtypes
  ) %>%
  droplevels()

tcell_supporting_boxplot_data <- function_score_data %>%
  dplyr::filter(
    myeloid_subtype %in% tcell_supporting_boxplot_subtypes
  ) %>%
  droplevels()

write.csv(
  phagocytosis_boxplot_data,
  file = file.path(
    table_dir,
    "myeloid_phagocytosis_score_Mac01_per_cell.csv"
  ),
  row.names = FALSE
)

write.csv(
  tcell_supporting_boxplot_data,
  file = file.path(
    table_dir,
    "myeloid_Tcell_supporting_score_Mac01_Ccr7DC_cDC_per_cell.csv"
  ),
  row.names = FALSE
)

function_boxplot_theme <- theme_classic(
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

    # Remove the default left and bottom axis lines
    axis.line = element_blank(),

    axis.ticks = element_line(
      colour = "black",
      linewidth = LINE_WIDTH_MM
    ),

    # Add a complete border around the plotting panel
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = LINE_WIDTH_MM
    ),

    legend.position = "none",

    plot.margin = margin(
      t = 2,
      r = 2,
      b = 2,
      l = 2,
      unit = "mm"
    )
  )

p_phagocytosis_Mac01_boxplot <- ggplot(
  phagocytosis_boxplot_data,
  aes(
    x = sample_id,
    y = myeloid_phagocytosis_score,
    fill = sample_id
  )
) +
  geom_boxplot(
    width = 0.62,
    outlier.shape = NA,
    alpha = 0.85,
    colour = "black",
    linewidth = LINE_WIDTH_MM
  ) +
  geom_point(
    position = position_jitter(
      width = 0.16,
      height = 0,
      seed = 12345
    ),
    shape = 21,
    size = 0.45,
    stroke = 0.1,
    alpha = 0.55,
    colour = "black"
  ) +
  scale_fill_manual(
    values = group_colors,
    breaks = sample_levels,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Phagocytosis program score\n(Mac 01)"
  ) +
  function_boxplot_theme

p_tcell_supporting_selected_boxplot <- ggplot(
  tcell_supporting_boxplot_data,
  aes(
    x = sample_id,
    y = myeloid_tcell_supporting_score,
    fill = sample_id
  )
) +
  geom_boxplot(
    width = 0.62,
    outlier.shape = NA,
    alpha = 0.85,
    colour = "black",
    linewidth = LINE_WIDTH_MM
  ) +
  geom_point(
    position = position_jitter(
      width = 0.16,
      height = 0,
      seed = 12345
    ),
    shape = 21,
    size = 0.45,
    stroke = 0.1,
    alpha = 0.55,
    colour = "black"
  ) +
  scale_fill_manual(
    values = group_colors,
    breaks = sample_levels,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "T-cell supporting program score\n(Mac 01 + Ccr7+ DC + cDC)"
  ) +
  function_boxplot_theme

ggsave(
  filename = file.path(
    figure_dir,
    "Boxplot_phagocytosis_score_Mac01.pdf"
  ),
  plot = p_phagocytosis_Mac01_boxplot,
  width = 1.7,
  height = 2.4,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

ggsave(
  filename = file.path(
    figure_dir,
    "Boxplot_Tcell_supporting_score_Mac01_Ccr7DC_cDC.pdf"
  ),
  plot = p_tcell_supporting_selected_boxplot,
  width = 1.7,
  height = 2.4,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# 9. Plot Cxcl16 expression across myeloid subtypes
# ------------------------------------------------------------

# Use the same subtype colors as in the myeloid annotation and
# composition figures. Extra named colors are harmless when a
# subtype is not present in the final annotated object.
myeloid_subtype_colors <- c(
  "Mono" = "#BFBADA",
  "Mac 01" = "#B291C3",
  "Mac 02" = "#9F4D9E",
  "Mac 03" = "#5F2C83",
  "Neu 01" = "#98C44E",
  "Neu 02" = "#66B446",
  "Neu 03" = "#3FBA90",
  "Neu 04" = "#247B3D",
  "cDC" = "#41BFDD",
  "Ccr7+ DC" = "#0C4C82",
  "pDC" = "#BCE3E3",
  "Eosinophil" = "#E6A35C",
  "Basophil" = "#D8758A"
)

missing_myeloid_colors <- setdiff(
  myeloid_subtype_levels,
  names(myeloid_subtype_colors)
)

if (length(missing_myeloid_colors) > 0) {
  stop(
    "Colors are missing for the following myeloid subtypes: ",
    paste(
      missing_myeloid_colors,
      collapse = ", "
    )
  )
}

if (!"Cxcl16" %in% rownames(myeloid_cells)) {
  stop(
    "Cxcl16 was not found in the RNA assay."
  )
}

cxcl16_violin_data <- FetchData(
  object = myeloid_cells,
  vars = c(
    "Cxcl16",
    "myeloid_subtype"
  ),
  layer = "data"
)

cxcl16_violin_data$cell_barcode <- rownames(
  cxcl16_violin_data
)

cxcl16_violin_data$myeloid_subtype <- factor(
  cxcl16_violin_data$myeloid_subtype,
  levels = myeloid_subtype_levels
)

cxcl16_violin_data <- cxcl16_violin_data %>%
  dplyr::select(
    cell_barcode,
    myeloid_subtype,
    Cxcl16
  )

write.csv(
  cxcl16_violin_data,
  file = file.path(
    table_dir,
    "Cxcl16_expression_by_myeloid_subtype_per_cell.csv"
  ),
  row.names = FALSE
)

p_Cxcl16_myeloid_violin <- ggplot(
  cxcl16_violin_data,
  aes(
    x = myeloid_subtype,
    y = Cxcl16,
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
    width = 0.12,
    outlier.shape = NA,
    fill = NA,
    colour = "black",
    linewidth = LINE_WIDTH_MM,
    na.rm = TRUE
  ) +
  scale_fill_manual(
    values = myeloid_subtype_colors,
    breaks = myeloid_subtype_levels,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Cxcl16 expression"
  ) +
  theme_classic(
    base_size = FONT_SIZE_PT
  ) +
  theme(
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
    legend.position = "none",
    plot.margin = margin(
      t = 2,
      r = 2,
      b = 2,
      l = 2,
      unit = "mm"
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "Violin_Cxcl16_expression_by_myeloid_subtype.pdf"
  ),
  plot = p_Cxcl16_myeloid_violin,
  width = 3,
  height = 1.4,
  units = "in",
  dpi = 600,
  useDingbats = FALSE
)

# ------------------------------------------------------------
# 10. Save the myeloid object containing module scores
# ------------------------------------------------------------

myeloid_cells@misc$myeloid_phagocytosis_program_genes <-
  myeloid_phagocytosis_genes_present

myeloid_cells@misc$myeloid_tcell_supporting_program_genes <-
  myeloid_tcell_supporting_genes_present

myeloid_cells@misc$module_score_parameters <- list(
  method = "Seurat::AddModuleScore",
  assay = "RNA",
  nbin = MODULE_SCORE_NBIN,
  ctrl = MODULE_SCORE_CTRL,
  seed = MODULE_SCORE_SEED
)

saveRDS(
  myeloid_cells,
  file = file.path(
    object_dir,
    "06_myeloid_03_function_sObj.rds"
  )
)

# ------------------------------------------------------------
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

# ------------------------------------------------------------
# 12. Final summary
# ------------------------------------------------------------

cat(
  "\n========================================\n"
)

cat(
  "Step 6 myeloid 03 functional-program analysis completed.\n"
)

cat(
  "Myeloid cells analyzed:",
  ncol(myeloid_cells),
  "\n"
)

cat(
  "Phagocytosis genes used:",
  length(myeloid_phagocytosis_genes_present),
  "of",
  length(myeloid_phagocytosis_program_genes),
  "\n"
)

cat(
  "T-cell-supporting genes used:",
  length(myeloid_tcell_supporting_genes_present),
  "of",
  length(myeloid_tcell_supporting_program_genes),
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
  "Scored object saved to:\n",
  file.path(
    object_dir,
    "06_myeloid_03_function_sObj.rds"
  ),
  "\n"
)

cat(
  "========================================\n"
)
