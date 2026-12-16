# Processed Cell Ranger matrices

All four samples are included. Each sample has three files named with the prefix in the [sample table](../README.md#samples-and-expected-cell-counts) followed by one of these suffixes.

- `matrix.mtx.gz` contains gene-by-cell UMI counts.
- `features.tsv.gz` identifies the matrix rows.
- `barcodes.tsv.gz` identifies the matrix columns.

Keep the files compressed. The importer checks their MD5 values against [manifest.csv](../manifest.csv). Recompressing a file can change its checksum.

To use an external copy, set `GEO_DIR` to its directory before running the workflow. Subdirectories and optional GEO prefixes such as `GSM1234567_` are supported. Use only one copy of each file in the selected directory.
