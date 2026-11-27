# Cellular and molecular heterogeneity in invasive cervical cancer

Analysis data, code, figures and numerical results for the journal manuscript by Tanmay Singh Naruka, Manyata Srivastava, Shishir Singh, Monisha Banerjee and Atar Singh Kushwah. Each analysis has its own eligible population. The definitive stage analysis includes 250 stage-mapped primary tumours. The definitive ESTIMATE analysis includes all 304 primary tumours. Eight of 64 candidate–marker associations meet the 5% BH threshold under the corrected full network model in 176 complete cases.

## Reproduce the reported analyses

Use the repository root as the working directory. The compact analyses use the supplied CSVs. Install R packages matching [the tested versions](provenance/R-versions.txt). The stage, network, external cohort and shared-probe tests can run offline. Enrichment requires the human Hallmark 2026.1.Hs collection through msigdbr, either from its cache or on first download. The bootstrap fits 200 resamples per model.

```sh
Rscript --vanilla scripts/core.R
Rscript --vanilla scripts/network.R
Rscript --vanilla scripts/concordance.R
Rscript --vanilla scripts/scan.R
Rscript --vanilla scripts/hallmark.R
Rscript --vanilla scripts/check.R
```

The first five commands write to `reproduced/`. The last compares the recalculated results with [the supplementary tables](tables/Index.csv). It checks estimates, model-specific probabilities, uncertainty intervals at reported precision, test families, eligibility counts and enrichment results. The four plotting datasets and publication artwork are in [figures](figures). To regenerate all plots, run the following from a copy of the figure directory.

```sh
cd figures
Rscript --vanilla Plot_figures.R
```

## Navigate the deposit

| Directory or file | Contents |
|---|---|
| [analysis-data](analysis-data) | Analysis-specific expression, clinical variables, tissue-composition measures, gene rankings and marker-pair definitions. Rows correspond to observations within each file. |
| [Data dictionary](DATA_DICTIONARY.md) | Variable definitions, scales, missing-value conventions, populations and how inputs were formed. |
| [Data access](DATA_ACCESS.md) | Public cohort identifiers, raw-file manifests, count reconstruction and access to platform and gene-set annotations. |
| [scripts](scripts) | Executable statistical, raw-data preparation and verification code for this revision. |
| [source-scripts](source-scripts) | Project scripts for the authors’ raw-data workflows. Historical directory and output names are retained for traceability. |
| [tables](tables) | One machine-readable CSV per worksheet. S11 contains all 64 pairs under each covariate model. |
| [provenance](provenance) | Input identifiers and digests, tested software, source-result exports, historical versus corrected network inference, claim ledger, reconciliation and bibliographic records. |
| [figures](figures) | Three main figures and Supplementary Figure S1 in PNG and PDF, matched plot inputs, R source and captions. |
| [File manifest](SHA256SUMS.txt) | SHA-256 digests of the release files. Run `shasum -a 256 -c SHA256SUMS.txt` in a fresh checkout before regenerating artwork. |

The 299-tumour historical stage summary can be checked at the level of its published test statistics. The original 299-sample expression-to-stage alignment and the panel-selection protocol were unavailable. The archived OncoDB summaries overlap TCGA. Original providers govern access to their resources. The public manuscript deposit is hosted at [atarskushwah/CaCx-Multiomics](https://github.com/atarskushwah/CaCx-Multiomics).
