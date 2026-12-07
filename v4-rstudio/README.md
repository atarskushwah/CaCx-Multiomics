# CaCx Multiomics v4.0

## Reproduce the analysis

Open **CaCx-v4.Rproj** in RStudio. The reference run used R 4.6.1 and Bioconductor 3.23 on macOS. Use that R release for the closest numerical agreement. In the project console run:

```r
source("setup.R")    # once on a fresh installation
source("run_all.R")
```

Setup restores the versions in `renv.lock` to a project-specific library. Package installation requires internet access and may require R build tools where binary packages are unavailable. Hallmark enrichment requires access to the human MSigDB 2026.1.Hs collection through msigdbr on first use. Run from a writable project directory. The scripts process one sparse specimen matrix at a time. Graphics use a Cairo-capable R build for compressed TIFF export.

The local deliverables include the four E-MTAB-12305 count matrices, feature and barcode files, specimen metadata and the 289 TCGA-CESC masked somatic mutation files. The GitHub checkout downloads missing public inputs from EMBL-EBI and GDC through `prepare_inputs.R`. Scripts 01 and 09 check the input digests against the original manifests. Files remain under `inputs/`. If a digest fails, remove the named damaged copy and rerun. The compact bulk analyses start from the supplied analysis matrices, gene rankings and clinical variables.

## What changed in v4.0

We translated the single-cell analysis and candidate somatic-mutation recount into R. We used four invasive cervical squamous carcinoma specimens (T1–T4) to assess ten predefined genes. Specimen-level expression and detection give equal weight to eligible specimens. Marker-based classification excludes the ten targets. A second classification uses per-specimen singular value decomposition and k-means at 15, 25 and 35 clusters. R and Python cluster assignments can differ with their numerical implementations. The manuscript and revised Figure 5 report the R estimates.

| Scripts | Analysis and outputs |
| --- | --- |
| 01–02 | Verify the 12 single-cell files, QC retention and individual-cell marker labels. |
| 03–04 | Reproduce per-specimen expression, detection and paired marker-based contrasts. |
| 05–06 | Recalculate cluster labels, sensitivity to the 10/20/30-cell thresholds, eligible specimen sets and paired effects. |
| 07 | Export the manuscript Figure 5 as PDF, PNG and TIFF to `results/07_figure5_revised/`. |
| 08 | Assemble S14–S18 in `results/08_single_cell_supplement/`. Start with `Index.csv`. |
| 09 | Recount four genes across 289 masked mutation files and check S12. |
| 10–11 | Refit the compact bulk stage, microenvironment, survival, shared-probe, network, bootstrap, cutpoint and Hallmark analyses. |

Each numbered script can also be sourced in order after package setup and input preparation. The bulk subprocesses use the project library. Successful runs write a session record to `results/run_sessionInfo.txt`. The delivered results include an earlier Figure 5 layout in `07_figure5/` for comparison. Script 07 generates the revised manuscript figure.

## Verification and scope

Expected checkpoints include 29,418 retained cells from 46,428 barcodes, 40 unique target-feature matches, 29,418 exact individual-cell label matches, and 24 eligible Figure 5 pairs. Mutation counts are DES 1, CNN1 0, OGN 5 and LGALS7B 1. Nine of 25 stage associations meet 5% FDR before histology adjustment and zero after it. Eight of 64 network associations meet 5% FDR in the fully adjusted model.

The 20-cell cluster-based DES/CNN1 comparison is supported by T2 alone. OGN varies across specimens. Both galectins show higher epithelial than fibroblast expression in all three eligible specimens. These comparisons are descriptive. Histology and donor coverage limit generalisation. Raw-read alignment, the historical OncoDB queries and the original bulk tumour–normal fit are outside the eleven-script rerun. S1–S13 and the archived numerical references are supplied as source material.

The local `manuscripts/` folder holds the unchanged v3.0 Word manuscript, the citation-updated v4.0 manuscript and the earlier supplementary workbook. The repository branch distributes the analysis project. The local manuscript package is intended for author review.

Repository: https://github.com/atarskushwah/CaCx-Multiomics  
Analysis branch: `v4-rstudio-reproduction`, based on `single-cell-extension-review`.
