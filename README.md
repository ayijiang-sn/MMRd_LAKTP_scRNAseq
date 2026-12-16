# Single-cell RNA sequencing of LAKTP mouse tumors

This repository contains the R workflow for comparing the tumor microenvironment of control (sgNT) and *Mlh1*/*Msh2* double-knockout (DKO) LAKTP tumors, with and without anti-PD-1 treatment. It covers cell composition, interferon-stimulated gene expression in tumor cells, myeloid populations, and CD8⁺ T-cell states.

The workflow starts with filtered Cell Ranger count matrices and generates **23 manuscript panels in 22 PDF files**. Figures 3G and 3H share one PDF. See [panels.csv](panels.csv) for the panel-to-file mapping. FASTQ processing and final figure assembly are outside the scope of this repository.

## Quick start

Run all commands from the project root, the directory containing `run_all.R` and `manifest.csv`. Keep the `code/`, `reference/`, and `validation/` directories in place.

### 1. Install R packages

The original analysis used R 4.5.2 and Seurat 5.5.1 on macOS (Apple silicon). The Linux reanalysis used R 4.5.0 and Seurat 5.2.1. We recommend at least 16 GB of RAM.

For a fresh R installation, run the following in R. These commands install compatible packages available from the configured repositories. For the versions used in the study, see [Software environments](#software-environments).

```r
install.packages(c(
  "Seurat", "SeuratObject", "Matrix", "here", "dplyr", "tidyr", "tibble",
  "ggplot2", "patchwork", "scales", "scattermore", "ggrepel", "BiocManager"
))
BiocManager::install("MAST")
```

### 2. Use the included data

The repository includes all 12 processed files for the four samples in [data/](data/). **No separate data download is required.** Keep the individual files compressed. Each sample has a filtered count matrix, a feature list, and a barcode list. The importer verifies their MD5 checksums against [manifest.csv](manifest.csv) before starting the analysis.

Raw FASTQ files are outside the scope of this workflow. For optional external input locations, see the [data notes](data/README.md).

<!-- Add the GEO Series accession and link when available. -->

### 3. Run the workflow

From a terminal, run the full analysis with the following command.

```bash
Rscript --vanilla run_all.R
```

Alternatively, run the workflow from R. Uncomment the first line if the data are stored outside `data/`.

```r
# Sys.setenv(GEO_DIR = "/absolute/path/to/files")
source("run_all.R")
```

To check the inputs and run quality control (QC) only, use `source("code/01_import_qc.R")` in R.

The driver runs each numbered script in a separate R process. **Rerunning the workflow overwrites previous outputs.** Save a copy of `results/` before comparing runs.

### 4. Check the results

- `results/01_QC_filtering/tables/` contains sample assignments and cell counts before and after QC.
- `results/figure_index.csv` lists the figure outputs from the full workflow.

## Optional QC and marker plots

The standard workflow writes QC tables and cluster summaries. It generates only the manuscript figures by default. The optional plots below are for reviewing filtering and annotation decisions. They are saved in `diagnostics/`, separate from the manuscript figure index.

| Environment settings | Additional output |
|---|---|
| `SAVE_DIAGNOSTICS=1` | Before- and after-QC plots of detected genes, UMIs, mitochondrial percentage, and ribosomal percentage by sample |
| `RUN_MARKERS=subsets` | Positive marker tables for myeloid and CD8⁺ clusters, including the top 20 genes per cluster |
| `RUN_MARKERS=subsets` and `SAVE_DIAGNOSTICS=1` | Both outputs above and two cluster marker dot plots |
| `RUN_MARKERS=1` | Marker tables for all three clustering analyses, including the memory-intensive global screen |

To generate all four diagnostic plots without running the global marker screen, use this command in a terminal.

```bash
SAVE_DIAGNOSTICS=1 RUN_MARKERS=subsets Rscript --vanilla run_all.R
```

For QC plots alone, run `SAVE_DIAGNOSTICS=1 Rscript --vanilla code/01_import_qc.R`. In R, set the same options with `Sys.setenv()` before sourcing a script. Use `Sys.unsetenv(c("RUN_MARKERS", "SAVE_DIAGNOSTICS"))` to restore the defaults.

For each subset, the dot plot uses the union of up to 20 positive markers per cluster ranked by average log₂ fold change after filtering for adjusted P < 0.05. These plots show the clusters before lineage exclusions. Their genes are selected from the data and differ from the curated panels in Figures 3K and S6A. Marker discovery does not change the fixed annotations.

## Samples and expected cell counts

The script ID `WT` corresponds to the non-targeting guide control (sgNT). The last column includes CD8⁺ clusters 01–06 after exclusion of the provisional ILC1-like population.

| Filename prefix | Script ID | Manuscript group | Input | After QC | Broad CD8⁺ group | CD8⁺ 01–06 |
|---|---|---|---:|---:|---:|---:|
| `LAKTP_WT_` | `WT` | sgNT | 3,872 | 3,659 | 117 | 99 |
| `LAKTP_WTPD1_` | `WTPD1` | sgNT + anti-PD-1 | 2,283 | 2,136 | 112 | 90 |
| `LAKTP_Mlh1Msh2dKO_` | `Mlh1Msh2dKO` | DKO | 3,235 | 3,125 | 494 | 448 |
| `LAKTP_Mlh1Msh2dKOPD1_` | `Mlh1Msh2dKOPD1` | DKO + anti-PD-1 | 2,125 | 2,025 | 362 | 343 |
| **Total** | | | **11,515** | **10,945** | **1,085** | **980** |

## Figure 3 UMAP layouts

By default, Figures 3B, 3E, 3G, 3H, and 3I use **archived UMAP coordinates** from the original annotated Seurat objects in order to preserve the manuscript layouts. The plotting scripts verify the sample, cluster, and annotation for every cell barcode against the reference tables in [reference/](reference/). Only the plotting copies receive the archived coordinates. The workflow retains the newly analyzed counts, clustering, annotations, and gene program scores.

To plot the UMAP coordinates computed during the current run, use the following commands in R.

```r
Sys.setenv(UMAP_LAYOUT = "computed")
source("run_all.R")
```

To restore the default in the same R session, run `Sys.unsetenv("UMAP_LAYOUT")`. Both analyses used UMAP seed `12345`. Recomputed embeddings can differ in orientation and local structure across software environments even with the same seed.

## Analysis details

### Quality control and annotation

Scripts 01–03 retain cells with at least 200 detected genes, at least 500 unique molecular identifiers (UMIs), and at most 25% mitochondrial counts. No upper gene-count cutoff or computational doublet filter was applied.

The clustering resolutions are 0.6 for all cells, 0.3 for myeloid cells, and 0.5 for the broad CD8⁺ group. Before applying the study's fixed cluster annotations, the workflow checks cluster and sample counts against the reanalysis and exports `marker_review.csv`. If inputs or package versions change, review marker expression to verify cell identities. Matching counts alone cannot establish identity.

### Cell populations and figure panels

| Scripts | Analysis | Population and interpretation |
|---|---|---|
| 04–05 | Cell composition and tumor interferon response | Cell-type percentages use all QC-passing cells in each sample as the denominator. Small unlabeled segments contribute to the totals. |
| 06 | Myeloid populations | Of 5,565 myeloid cells, 5,471 were retained after excluding cluster 10, which contained 94 cells with evidence of T-cell contamination. |
| 07 | CD8⁺ T-cell states | Figures 3C and 3I–K include the 105 provisional ILC1-like cells. Figures 3L, 4A, and S7A–C exclude them and use the remaining 980 cells. |

Figure S6A shows 53 markers detected in the myeloid subset. *Epx* was absent from its feature set. Figure S6B uses Mac 01. Figure S6C pools Mac 01, *Ccr7*⁺ DCs, and cDCs. Figure S9B includes cDCs, *Ccr7*⁺ DCs, and pDCs. Transcript abundance alone cannot establish IL-15 trans-presentation.

### Differential expression in CD8⁺ T cells

Figures S7A and S7B compare DKO with sgNT separately in untreated and anti-PD-1-treated samples. The analysis uses MAST with standardized `nFeature_RNA` as a covariate and `min.pct = 0.10`. Within each contrast, the workflow applies the Benjamini–Hochberg correction across genes returned by the test. Volcano plots use `p_val_FDR` for coloring, with FDR < 0.05 and absolute log₂ fold change ≥ 0.25. Seurat's `p_val_adj` is reported separately.

**Unit of analysis.** The processed data identify one matrix per condition. These exploratory cell-level comparisons do not establish statistical significance across individual mice.

## Reproducibility and validation

The Linux reanalysis was tested in stages on the four processed matrices. For all three Seurat objects (all cells, myeloid cells, and the broad CD8⁺ group), count matrices, cell barcodes, sample assignments, cluster IDs at the selected resolutions, and cell annotations matched the original objects. The full driver was syntax-checked separately. The optional diagnostic plots are independent of these comparisons.

The default workflow checks the 22 expected PDF filenames, cell-type percentages, CD8⁺ cell counts, and both sets of adjusted P values. To independently check dot sizes and unscaled mean expression for 989 plotted points, run the following command after the analysis.

```bash
Rscript validate_expression.R
```

Dot colors represent expression scaled within each gene. Interpret color differences cautiously when comparing only a few groups.

The optional global `FindAllMarkers` screen exceeded available memory during testing. Use `RUN_MARKERS=subsets` to skip it while retaining the two subset screens. The cluster 5 lineage comparison runs by default.

### Software environments

- [reference/sessions/](reference/sessions/) contains the original R session reports. The reports do not identify the analysis step associated with each session.
- [validation/versions.csv](validation/versions.csv) records package versions for the Linux reanalysis.

<!-- Add the manuscript citation and DOI or preprint link when available. -->
