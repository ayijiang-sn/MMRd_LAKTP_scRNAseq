# Resolve the 12 processed GEO files without moving or renaming them.
resolve_inputs <- function(root = ".", geo = Sys.getenv("GEO_DIR")) {
  m <- read.csv(file.path(root, "manifest.csv"), colClasses = "character")
  ids <- c("WT", "WTPD1", "Mlh1Msh2dKO", "Mlh1Msh2dKOPD1")
  roles <- c(barcodes = "barcodes.tsv.gz", features = "features.tsv.gz", matrix = "matrix.mtx.gz")
  expected <- paste0("LAKTP_", rep(ids, each = 3), "_", rep(roles, 4))
  stopifnot(nrow(m) == 12L, setequal(m$geo, expected))
  m <- m[match(expected, m$geo), ]
  stopifnot(all(m$sample_id == rep(ids, each = 3)))
  if (!nzchar(geo)) geo <- file.path(root, "data")
  files <- list.files(geo, pattern = "[.]gz$", recursive = TRUE, full.names = TRUE)
  clean <- sub("^GSM[0-9]+_", "", basename(files))
  paths <- vapply(expected, function(name) {
    hits <- files[clean == name]
    if (length(hits) != 1L) stop("Expected one ", name, " under ", geo, ". Found ", length(hits))
    hits
  }, character(1), USE.NAMES = FALSE)
  bad <- which(unname(tools::md5sum(paths)) != m$md5)
  if (length(bad)) stop("MD5 mismatch. Check the downloaded files: ", paste(paths[bad], collapse = ", "))
  data.frame(sample_id = ids, barcodes = paths[seq(1,12,3)],
             features = paths[seq(2,12,3)], matrix = paths[seq(3,12,3)])
}
