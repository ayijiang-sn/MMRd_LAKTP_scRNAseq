# Recalculate Seurat DotPlot statistics independently from counts.
suppressPackageStartupMessages(library(Seurat))
input <- function(pattern) {
  files <- list.files("results", recursive = TRUE, full.names = TRUE)
  path <- files[basename(files) == pattern]
  stopifnot(length(path) == 1L)
  path
}
audit <- function(obj, group, filenames, keep = rep(TRUE, ncol(obj))) {
  mat <- GetAssayData(obj, assay = "RNA", layer = "counts")[,keep,drop=FALSE]
  lib <- Matrix::colSums(mat)
  stopifnot(all(lib > 0))
  group <- as.character(group[keep])
  for (f in filenames) {
    d <- read.csv(input(f))
    for (id in unique(d$id)) {
      i <- d$id == id
      j <- group == id
      stopifnot(any(j))
      counts <- as.matrix(mat[d$features.plot[i],j,drop=FALSE])
      avg <- rowMeans(sweep(counts, 2, lib[j], "/") * 10000)
      pct <- rowMeans(counts > 0) * 100
      stopifnot(max(abs(avg - d$avg.exp[i])) < 1e-7,
                max(abs(pct - d$pct.exp[i])) < 1e-7)
    }
    message("Verified ", nrow(d), " entries in ", f)
  }
}
cd <- readRDS(input("07_CD8_01_annotated_sObj.rds"))
audit(cd, cd$CD8_subtype, "DotPlot_CD8_subtype_markers_data.csv")
audit(cd, cd$sample_id, paste0("DotPlot_total_CD8_",
      c("effector_genes","NKG2D_related_genes","chemokine_receptors"),
      "_by_sample_data.csv"), cd$CD8_subtype != "ILC1-like")
tm <- readRDS(input("05_tumor_cells_sObj.rds"))
audit(tm, tm$sample_id, "DotPlot_tumor_ISG_by_sample_data.csv")
my <- readRDS(input("06_myeloid_01_annotated_sObj.rds"))
audit(my, my$myeloid_subtype, "DotPlot_myeloid_subtype_markers_data.csv")
