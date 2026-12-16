# Return a plotting copy only. The computational object keeps its de novo UMAP.
figure_object <- function(x, tag, cluster, label) {
  mode <- match.arg(Sys.getenv("UMAP_LAYOUT", "paper"), c("paper", "computed"))
  if (mode == "computed") return(x)
  ref <- read.csv(here::here("reference", paste0(tag, ".csv")), colClasses = c(rep("character",4),rep("numeric",2)))
  ids <- colnames(x)
  if (anyDuplicated(ids) || anyDuplicated(ref$barcode) || !setequal(ids,ref$barcode))
    stop("Barcode mismatch in ",tag,". Do not reuse reference coordinates.")
  ref <- ref[match(ids,ref$barcode),]
  meta <- x[[]][ids,,drop=FALSE]
  for (key in c("sample","cluster","annotation")) {
    col <- switch(key, sample="sample_id", cluster=cluster, annotation=label)
    if (!identical(as.character(meta[[col]]),ref[[key]]))
      stop("Reference mismatch in ",tag," for ",key,". Review before plotting.")
  }
  xy <- as.matrix(ref[,c("UMAP_1","UMAP_2")])
  stopifnot(all(is.finite(xy)))
  rownames(xy) <- ids
  x[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings=xy, key="UMAP_", assay="RNA")
  message(tag, " paper UMAP verified for ",length(ids)," cells")
  x
}
