# Run from the project root. Each step gets a fresh R session.
stopifnot(file.exists("manifest.csv"), file.exists("panels.csv"))
packages <- c("here", "Seurat", "SeuratObject", "Matrix", "dplyr", "tidyr",
              "tibble", "ggplot2", "ggrepel", "patchwork", "scales", "scattermore", "MAST")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
stopifnot(packageVersion("Seurat") >= "5.0.0")
scripts <- sort(list.files("code", pattern = "\\.R$", full.names = TRUE))
stopifnot(length(scripts) == 13L)
for (script in scripts) {
  message("Running ", script)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", "-e", shQuote(sprintf("source('%s')", script))))
  if (status != 0L) stop("Failed at ", script, ". Check messages above before continuing.")
}
source("verify.R")
