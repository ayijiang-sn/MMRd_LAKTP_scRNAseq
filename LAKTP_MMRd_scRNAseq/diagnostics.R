# Optional diagnostics are returned as ggplot objects for interactive review.
# In batch mode, write them outside results/ only when explicitly requested.
qc_plot <- function(objects, stage) {
  metrics <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")
  meta <- do.call(rbind, lapply(objects, function(x) x[[]][, c("sample_id", metrics)]))
  meta$sample_id <- factor(meta$sample_id, levels = names(objects))
  long <- tidyr::pivot_longer(meta, cols = dplyr::all_of(metrics),
                              names_to = "metric", values_to = "value")
  ggplot2::ggplot(long, ggplot2::aes(sample_id, value)) +
    ggplot2::geom_violin(fill = "#91BED0", scale = "width", trim = TRUE) +
    ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA) +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) +
    ggplot2::labs(title = stage, x = NULL, y = NULL) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
}

marker_plot <- function(object, markers, label) {
  if (!nrow(markers)) stop("No markers passed the selection criteria for ", label)
  genes <- unique(as.character(markers$gene))
  Seurat::DotPlot(object, features = genes, assay = "RNA") +
    ggplot2::coord_flip() +
    ggplot2::labs(title = paste(label, "cluster markers"), x = NULL, y = "Cluster") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
}

save_diagnostic <- function(plot, name, height = 7) {
  out <- here::here("diagnostics")
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(file.path(out, paste0(name, ".pdf")), plot = plot,
                  width = 10, height = height, units = "in", limitsize = FALSE)
}
