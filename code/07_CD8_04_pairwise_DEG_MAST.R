here::i_am("code/07_CD8_04_pairwise_DEG_MAST.R")

# ============================================================
# MMRd mouse tumor TME 10x scRNA-seq
# Step 7 CD8 04: Pairwise differential-expression analysis
#
# Exclude the ILC1-like population, retain CD8 01-CD8 06, and
# compare genotypes within treatment using the MAST hurdle model.
#
# The inputs identify one count matrix per condition.
# Cell-level P values are exploratory and must
# not be interpreted as replicate-level statistical inference.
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
  library(ggrepel)
  library(scattermore)
  library(patchwork)
  library(here)
})

if (!requireNamespace("MAST", quietly = TRUE)) {
  stop(
    "The MAST package is required. Install it with:\n",
    "BiocManager::install(\"MAST\")"
  )
}

# ------------------------------------------------------------
# 1. Analysis parameters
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

# S7A and S7B compare genotypes within each treatment.
comparison_table <- data.frame(
  comparison = c("Mlh1Msh2dKO_vs_WT", "Mlh1Msh2dKOPD1_vs_WTPD1"),
  group_1 = c("Mlh1Msh2dKO", "Mlh1Msh2dKOPD1"),
  group_2 = c("WT", "WTPD1")
)

MIN_PCT <- 0.10
LOGFC_THRESHOLD_TEST <- 0

FDR_THRESHOLD <- 0.05
ABS_LOG2FC_THRESHOLD <- 0.25

POINTS_PER_MM <- 2.845276
FONT_SIZE_PT <- 7
LINE_WIDTH_PT <- 0.5
LINE_WIDTH_MM <- LINE_WIDTH_PT / POINTS_PER_MM

# Number of labeled genes selected independently from each direction.
# With 15 per direction, each volcano plot contains up to 30 labels.
VOLCANO_LABELS_PER_DIRECTION <- 15

volcano_colors <- c(
  "Higher_in_group_1" = "#D55E00",
  "Higher_in_group_2" = "#0072B2",
  "Not_significant" = "lightgrey"
)

# ------------------------------------------------------------
# 2. Project paths
# ------------------------------------------------------------

CD8_input_file <- here(
  "results",
  "07_CD8_01_subclustering_annotation",
  "objects",
  "07_CD8_01_annotated_sObj.rds"
)

result_dir <- here(
  "results",
  "07_CD8_04_pairwise_DEG_MAST"
)

figure_dir <- file.path(
  result_dir,
  "figures"
)

table_dir <- file.path(
  result_dir,
  "tables"
)

all_result_dir <- file.path(
  table_dir,
  "all_tested_genes"
)

significant_result_dir <- file.path(
  table_dir,
  "significant_DEGs"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  all_result_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  significant_result_dir,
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
# 3. Load and validate the annotated CD8 object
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
  "CD8_subtype",
  "nFeature_RNA"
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

# ------------------------------------------------------------
# 4. Remove ILC1-like cells and retain CD8 01-CD8 06
# ------------------------------------------------------------

# Selecting only these six labels excludes both "ILC1-like" and
# the older provisional label "ILC-like" if either is present.
CD8_cells_to_keep <- colnames(cd8_cells)[
  as.character(cd8_cells$CD8_subtype) %in%
    CD8_subtype_levels
]

cd8_only <- subset(
  cd8_cells,
  cells = CD8_cells_to_keep
)

rm(cd8_cells)
gc()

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

retained_samples <- unique(
  as.character(cd8_only$sample_id)
)

missing_samples_after_filtering <- setdiff(
  sample_levels,
  retained_samples
)

if (length(missing_samples_after_filtering) > 0) {
  stop(
    "Samples without retained CD8 cells: ",
    paste(
      missing_samples_after_filtering,
      collapse = ", "
    )
  )
}

# Join Seurat v5 RNA layers before differential-expression testing.
# This does not integrate or batch-correct the samples.
if (length(Layers(cd8_only[["RNA"]])) > 1) {
  cd8_only <- JoinLayers(
    cd8_only,
    assay = "RNA"
  )
}

if (!"data" %in% Layers(cd8_only[["RNA"]])) {
  stop(
    "The RNA assay does not contain a normalized data layer."
  )
}

# ------------------------------------------------------------
# 5. Prepare identities and cellular-detection-rate covariate
# ------------------------------------------------------------

Idents(cd8_only) <- "sample_id"

# MAST can be sensitive to differences in cellular detection rate.
# A standardized nFeature_RNA covariate is included in each model.
cd8_only$cngeneson <- as.numeric(
  scale(cd8_only$nFeature_RNA)
)

if (any(!is.finite(cd8_only$cngeneson))) {
  stop(
    "The standardized cellular-detection-rate covariate contains non-finite values."
  )
}

cell_counts <- cd8_only[[]] %>%
  dplyr::count(
    sample_id,
    name = "n_CD8_cells",
    .drop = FALSE
  ) %>%
  tidyr::complete(
    sample_id = factor(
      sample_levels,
      levels = sample_levels
    ),
    fill = list(
      n_CD8_cells = 0
    )
  ) %>%
  dplyr::arrange(sample_id)

print(cell_counts)

if (any(cell_counts$n_CD8_cells == 0)) {
  stop(
    "At least one sample contains zero retained CD8 cells."
  )
}

write.csv(
  cell_counts,
  file = file.path(
    table_dir,
    "CD8_cell_counts_used_for_MAST.csv"
  ),
  row.names = FALSE
)

write.csv(
  comparison_table,
  file = file.path(
    table_dir,
    "MAST_pairwise_comparison_design.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Run the two genotype contrasts
# ------------------------------------------------------------

all_results_list <- vector(
  mode = "list",
  length = nrow(comparison_table)
)

significant_results_list <- vector(
  mode = "list",
  length = nrow(comparison_table)
)

comparison_summary_list <- vector(
  mode = "list",
  length = nrow(comparison_table)
)

names(all_results_list) <- comparison_table$comparison
names(significant_results_list) <- comparison_table$comparison
names(comparison_summary_list) <- comparison_table$comparison

for (comparison_index in seq_len(nrow(comparison_table))) {
  comparison_name <- comparison_table$comparison[comparison_index]
  group_1 <- comparison_table$group_1[comparison_index]
  group_2 <- comparison_table$group_2[comparison_index]

  cat(
    "\nRunning MAST comparison:",
    comparison_name,
    "\n"
  )

  DEG_result <- FindMarkers(
    cd8_only,
    ident.1 = group_1,
    ident.2 = group_2,
    assay = "RNA",
    slot = "data",
    test.use = "MAST",
    latent.vars = "cngeneson",
    min.pct = MIN_PCT,
    logfc.threshold = LOGFC_THRESHOLD_TEST,
    only.pos = FALSE,
    verbose = FALSE
  )

  if (nrow(DEG_result) == 0) {
    warning(
      "No genes were returned for ",
      comparison_name,
      "."
    )

    next
  }

  DEG_result$gene <- rownames(DEG_result)

  logFC_column <- intersect(
    c(
      "avg_log2FC",
      "avg_logFC"
    ),
    colnames(DEG_result)
  )

  if (length(logFC_column) != 1) {
    stop(
      "Could not uniquely identify the average log-fold-change column for ",
      comparison_name,
      "."
    )
  }

  DEG_result <- DEG_result %>%
    dplyr::mutate(
      comparison = comparison_name,
      group_1 = .env$group_1,
      group_2 = .env$group_2,
      p_val_FDR = p.adjust(
        p_val,
        method = "BH"
      ),
      avg_log2FC_for_plot = .data[[logFC_column]],
      direction = dplyr::case_when(
        .data[[logFC_column]] > 0 ~ paste0(
          "Higher_in_",
          group_1
        ),
        .data[[logFC_column]] < 0 ~ paste0(
          "Higher_in_",
          group_2
        ),
        TRUE ~ "No_change"
      )
    ) %>%
    dplyr::select(
      comparison,
      group_1,
      group_2,
      gene,
      dplyr::everything()
    ) %>%
    dplyr::arrange(
      p_val_FDR,
      dplyr::desc(
        abs(.data[[logFC_column]])
      )
    )

  significant_DEGs <- DEG_result %>%
    dplyr::filter(
      p_val_FDR < FDR_THRESHOLD,
      abs(.data[[logFC_column]]) >=
        ABS_LOG2FC_THRESHOLD
    )

  all_results_list[[comparison_name]] <- DEG_result
  significant_results_list[[comparison_name]] <-
    significant_DEGs

  comparison_summary_list[[comparison_name]] <- data.frame(
    comparison = comparison_name,
    group_1 = group_1,
    group_2 = group_2,
    n_group_1 = sum(Idents(cd8_only) == group_1),
    n_group_2 = sum(Idents(cd8_only) == group_2),
    n_genes_tested = nrow(DEG_result),
    n_significant_total = nrow(significant_DEGs),
    n_higher_in_group_1 = sum(
      significant_DEGs[[logFC_column]] > 0
    ),
    n_higher_in_group_2 = sum(
      significant_DEGs[[logFC_column]] < 0
    ),
    stringsAsFactors = FALSE
  )

  write.csv(
    DEG_result,
    file = file.path(
      all_result_dir,
      paste0(
        "MAST_all_genes_",
        comparison_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  write.csv(
    significant_DEGs,
    file = file.path(
      significant_result_dir,
      paste0(
        "MAST_significant_DEGs_",
        comparison_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  volcano_data <- DEG_result %>%
    dplyr::mutate(
      minus_log10_FDR = -log10(
        pmax(
          p_val_FDR,
          .Machine$double.xmin
        )
      ),
      significance = dplyr::case_when(
        p_val_FDR < FDR_THRESHOLD &
          avg_log2FC_for_plot >= ABS_LOG2FC_THRESHOLD ~
          "Higher_in_group_1",
        p_val_FDR < FDR_THRESHOLD &
          avg_log2FC_for_plot <= -ABS_LOG2FC_THRESHOLD ~
          "Higher_in_group_2",
        TRUE ~ "Not_significant"
      ),
      significance = factor(
        significance,
        levels = c(
          "Not_significant",
          "Higher_in_group_2",
          "Higher_in_group_1"
        )
      )
    )

  upregulated_labels <- volcano_data %>%
    dplyr::filter(
      significance == "Higher_in_group_1"
    ) %>%
    dplyr::arrange(
      p_val_FDR,
      dplyr::desc(avg_log2FC_for_plot)
    ) %>%
    dplyr::slice_head(
      n = VOLCANO_LABELS_PER_DIRECTION
    )

  downregulated_labels <- volcano_data %>%
    dplyr::filter(
      significance == "Higher_in_group_2"
    ) %>%
    dplyr::arrange(
      p_val_FDR,
      avg_log2FC_for_plot
    ) %>%
    dplyr::slice_head(
      n = VOLCANO_LABELS_PER_DIRECTION
    )

  volcano_label_data <- dplyr::bind_rows(
    upregulated_labels,
    downregulated_labels
  )

  if (nrow(upregulated_labels) < VOLCANO_LABELS_PER_DIRECTION) {
    warning(
      comparison_name,
      ": only ",
      nrow(upregulated_labels),
      " significant genes were higher in ",
      group_1,
      "; fewer than 15 upregulated genes will be labeled."
    )
  }

  if (nrow(downregulated_labels) < VOLCANO_LABELS_PER_DIRECTION) {
    warning(
      comparison_name,
      ": only ",
      nrow(downregulated_labels),
      " significant genes were higher in ",
      group_2,
      "; fewer than 15 downregulated genes will be labeled."
    )
  }

  write.csv(
    volcano_label_data %>%
      dplyr::select(
        comparison,
        group_1,
        group_2,
        gene,
        avg_log2FC_for_plot,
        p_val_FDR,
        significance
      ),
    file = file.path(
      table_dir,
      paste0(
        "Volcano_labeled_genes_",
        comparison_name,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  p_volcano <- ggplot(
    volcano_data,
    aes(
      x = avg_log2FC_for_plot,
      y = minus_log10_FDR,
      color = significance
    )
  ) +
    # Rasterize only the gene-point layer without requiring Cairo.
    # Text, axes, borders, threshold lines, and legends remain vector.
    scattermore::geom_scattermore(
      # Point radius in raster pixels.
      pointsize = 7,
      alpha = 0.75,
      pixels = c(
        1800,
        1560
      ),
      interpolate = FALSE
    ) +
    geom_vline(
      xintercept = c(
        -ABS_LOG2FC_THRESHOLD,
        ABS_LOG2FC_THRESHOLD
      ),
      linetype = "dashed",
      colour = "black",
      linewidth = LINE_WIDTH_MM
    ) +
    geom_hline(
      yintercept = -log10(FDR_THRESHOLD),
      linetype = "dashed",
      colour = "black",
      linewidth = LINE_WIDTH_MM
    ) +
    ggrepel::geom_text_repel(
      data = volcano_label_data,
      aes(label = gene),
      size = 5.5 / POINTS_PER_MM,
      colour = "black",
      box.padding = 0.25,
      point.padding = 0.15,
      min.segment.length = 0,
      segment.colour = "grey50",
      segment.size = LINE_WIDTH_MM,
      force = 2,
      force_pull = 0.5,
      max.time = 10,
      max.iter = 100000,
      max.overlaps = Inf,
      xlim = c(-Inf, Inf),
      ylim = c(0, Inf),
      seed = 12345,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = volcano_colors,
      breaks = c(
        "Higher_in_group_1",
        "Higher_in_group_2",
        "Not_significant"
      ),
      labels = c(
        paste0("Higher in ", group_1),
        paste0("Higher in ", group_2),
        "Not significant"
      ),
      drop = FALSE
    ) +
    labs(
      title = paste0(group_1, " vs ", group_2),
      x = expression("Average log"[2] * " fold change"),
      y = expression(-log[10] * " FDR"),
      color = NULL
    ) +
    theme_classic(
      base_size = FONT_SIZE_PT
    ) +
    theme(
      plot.title = element_text(
        size = FONT_SIZE_PT,
        face = "plain",
        hjust = 0.5,
        colour = "black"
      ),
      axis.title = element_text(
        size = FONT_SIZE_PT,
        colour = "black"
      ),
      axis.text = element_text(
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
      legend.position = "bottom",
      legend.text = element_text(
        size = 7,
        colour = "black"
      ),
      legend.key.height = grid::unit(2.5, "mm"),
      legend.key.width = grid::unit(3, "mm"),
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
      paste0(
        "Volcano_MAST_",
        comparison_name,
        ".pdf"
      )
    ),
    plot = p_volcano,
    width = 3.9,
    height = 2.6,
    units = "in",
    dpi = 600,
    useDingbats = FALSE
  )
}

# ------------------------------------------------------------
# 7. Combine and save cross-comparison results
# ------------------------------------------------------------

all_results_combined <- dplyr::bind_rows(
  all_results_list
)

significant_results_combined <- dplyr::bind_rows(
  significant_results_list
)

comparison_summary <- dplyr::bind_rows(
  comparison_summary_list
)

write.csv(
  all_results_combined,
  file = file.path(
    table_dir,
    "MAST_all_pairwise_results_combined.csv"
  ),
  row.names = FALSE
)

write.csv(
  significant_results_combined,
  file = file.path(
    table_dir,
    "MAST_significant_DEGs_all_comparisons.csv"
  ),
  row.names = FALSE
)

write.csv(
  comparison_summary,
  file = file.path(
    table_dir,
    "MAST_pairwise_DEG_summary.csv"
  ),
  row.names = FALSE
)

print(comparison_summary)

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
cat("Step 7 CD8 pairwise MAST analysis completed.\n")
cat("ILC1-like cells were excluded.\n")
cat("Retained CD8 cells:", ncol(cd8_only), "\n")
cat("Pairwise comparisons:", nrow(comparison_table), "\n")
cat("MAST covariate: standardized nFeature_RNA.\n")
cat(
  "Significance threshold: FDR <",
  FDR_THRESHOLD,
  "and absolute log2FC >=",
  ABS_LOG2FC_THRESHOLD,
  "\n"
)
cat(
  "WARNING: one count matrix per condition. ",
  "cell-level P values are exploratory.\n"
)
cat("Results saved to:\n", result_dir, "\n")
cat("Figures saved to:\n", figure_dir, "\n")
cat("Tables saved to:\n", table_dir, "\n")
cat("========================================\n")
