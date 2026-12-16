# Run from the project root after generation.
panels <- read.csv("panels.csv")
files <- list.files("results", pattern = "\\.pdf$", full.names = TRUE, recursive = TRUE)
stopifnot(nrow(panels) == 22L, !anyDuplicated(basename(files)),
          setequal(basename(files), panels$pdf), all(file.size(files) > 1000))
panels$path <- files[match(panels$pdf, basename(files))]
write.csv(panels, "results/figure_index.csv", row.names = FALSE)
read_table <- function(name) {
  paths <- list.files("results", recursive = TRUE, full.names = TRUE)
  hit <- paths[basename(paths) == name]
  stopifnot(length(hit) == 1L)
  read.csv(hit)
}
a <- read_table("cell_type_composition_by_sample.csv")
q <- read.csv("validation/QC.csv")
stopifnot(nrow(a) == 48, sum(a$n_cells) == 10945,
          all(abs(tapply(a$proportion, a$sample_id, sum) - 1) < 1e-8),
          all(a$total_cells == q$retained[match(a$sample_id,q$sample_id)]))
cd <- a[a$cell_type == "CD8 T cell", ]
stopifnot(all(cd$n_cells[match(q$sample_id, cd$sample_id)] == c(117,112,494,362)))
m <- read_table("MAST_all_pairwise_results_combined.csv")
stopifnot(length(unique(m$comparison)) == 2L)
for (x in split(m, m$comparison)) {
  stopifnot(max(abs(p.adjust(x$p_val, "BH") - x$p_val_FDR), na.rm = TRUE) < 1e-7,
            sum(x$gene == "Cxcr6") == 1L)
}
message("Verified output inventory, global proportions, CD8 counts and both BH adjustments.")
