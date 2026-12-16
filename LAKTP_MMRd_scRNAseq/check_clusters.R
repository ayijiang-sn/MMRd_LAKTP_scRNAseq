# Summary of marker abundance before assigning labels, including excluded clusters.
check_clusters <- function(object, column, tag, genes, output) {
  cl <- as.character(object[[column, drop = TRUE]])
  stopifnot(length(cl) == ncol(object), !anyNA(cl), length(genes) > 0)
  x <- GetAssayData(object, assay = "RNA", layer = "data")[genes, , drop = FALSE]
  ids <- sort(unique(as.integer(cl)))
  review <- do.call(rbind, lapply(ids, function(k) {
    y <- x[, cl == k, drop = FALSE]
    data.frame(cluster = k, gene = rownames(y), n = ncol(y),
               detected_pct = Matrix::rowMeans(y > 0) * 100,
               mean_log_normalized = Matrix::rowMeans(y))
  }))
  write.csv(review, file.path(output, "marker_review.csv"), row.names = FALSE)
  ref <- read.csv(here::here("validation", paste0(tag, "_counts.csv")))
  observed <- table(factor(object$sample_id, levels = names(ref)[-1]),
                    factor(cl, levels = ref$cluster))
  if (sum(observed) != ncol(object) || !all(t(observed) == as.matrix(ref[-1])))
    stop("Cluster counts changed for ", tag, ". Review marker_review.csv before assigning fixed labels.")
}
