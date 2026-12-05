# Cervical cancer single-cell extension — review release

## Question and scope
Independent public-tissue assessment of DES, CNN1, OGN, LGALS7B, LGALS7, KRT5, KRT6A, PKP1, S100A8 and S100A9. The submitted bulk study is unchanged. This is an exploratory cell-resolved analysis, not definitive validation.

## Data and provenance
ArrayExpress E-MTAB-12305: https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12305
Original study: Li & Hua, Front Immunol 2022; DOI 10.3389/fimmu.2022.897366.
Only four invasive neoplasm specimens T1–T4 (SDRF Sample 6–9) are included; adjacent normal, HSIL and metastatic lymph node specimens are excluded. Source SDRF and SHA256 checksums are in provenance/. All twelve count/barcode/feature downloads are complete. The public files do not establish a separate donor identifier or original cell assignments, so the specimen is the replication unit. Do not assume patient independence beyond the available metadata. OMIX001005 download returned HTTP 404 on the tested URL; GSE308792 is immune-only and unsuitable for this comparison.

## Reproduce
Python environment versions are in requirements.txt. From the repository root:
```sh
python -m pip install -r single-cell-extension/requirements.txt
bash single-cell-extension/run.sh /absolute/path/data /absolute/path/results
```
The download script resumes interrupted downloads and verifies gzip integrity; the wrapper verifies exact input checksums before analysis. No raw sequencing or synthetic data are used for the reported results.

## Methods
Counts were kept sparse; cells with >=200 UMIs, >=200 detected features and <=10% mitochondrial UMIs were retained. These exploratory thresholds are not the original study's complete QC pipeline. Counts per 10,000 total UMI (CP10K) were computed per cell. All ten genes had one matching feature in each sample. Cell-level lineage scores are mean log1p(CP10K) of fixed marker panels excluding all ten candidate genes. The winning score must be >=0.25 and exceed the runner-up by >=0.15; otherwise the cell is unassigned. The contractile class combines smooth muscle/pericyte-like markers and is not a pure subtype. Independent specimen-level clustering uses the 2,000 most variable log-normalized genes excluding the target genes and mitochondrial genes, truncated SVD (30 components), K-means (15, 25, 35 clusters; seed 42), and mean lineage score for classification. This shares the marker panel with cell scoring and is a methodological sensitivity analysis, not independent biological replication. No UMAP is claimed; the embedding displays SVD coordinates. Mean CP10K and percent detected are calculated per specimen and class. Eligible matched comparisons require 10, 20 or 30 cells per specimen/class. No cell-level hypothesis tests or formal p-values are reported because there are too few eligible specimens. Effects are descriptive, with no pseudoreplication.

## Results (real data)
46,428 input barcodes; 29,418 pass QC (63.36%). At >=20 cells/class, cell-score comparisons show DES and CNN1 higher in contractile than epithelial populations in 2/2 eligible specimens, OGN higher in fibroblast than epithelial populations in 3/3, and LGALS7/LGALS7B higher in epithelial than fibroblast populations in 3/3. The clustering analysis finds only one sufficiently represented contractile specimen (T2), consistently across all three cluster counts. OGN direction is 2/3 at k15 and 3/3 at k25/k35, with the difference largely driven by T2. LGALS7 and LGALS7B direction is 3/3 across clustering resolutions. These results support a provisional lineage-associated distribution, not confirmed cellular origin or functional mechanisms.

## Review outputs
- qc.csv, gene_availability.csv: eligibility and feature checks.
- sample_expression.csv, summary_min*.csv: all ten targets across cell-scoring labels.
- marker_labels.csv.gz: barcode-level inferred labels.
- cluster_expression.csv, cluster_marker_scores.csv, cluster_labels.csv.gz: cluster sensitivity and audit.
- paired_specimen_effects.csv, paired_sensitivity_summary.csv: every matched comparison, threshold and direction.
- exploratory_dotplot.pdf, cluster_embedding.pdf, paired_expression.pdf/png: review figures.

## Limitations and manuscript decision
Original barcode annotations, explicit donor linkage, ambient RNA correction, doublet detection and reference-based label transfer have not been established. The marker-score labels are provisional and may be affected by ambient RNA or mixed-lineage cells. Distinct gene features do not verify unique paralogue read mapping. The data consist of squamous cancers; no adenocarcinoma extrapolation is justified. The original manuscript should remain unchanged until review. A robust claim of independent stromal validation needs stronger cell annotation and a second adequately replicated cohort, especially for the contractile population.

## Reproduction audit and manuscript artwork
The complete pipeline was run again from checksum-verified inputs on 5 December 2026. All ten numerical CSV files and two compressed barcode-label CSV files reproduced within relative tolerance 1e-9 and absolute tolerance 1e-10.
```sh
bash single-cell-extension/run.sh /absolute/path/data /absolute/path/reproduced
python single-cell-extension/verify.py single-cell-extension/results /absolute/path/reproduced
```
Figure 5 is generated by figure5.py. The supplementary data crosswalk is in SUPPLEMENTARY_DATA.md. Original count files are downloaded from the source repository (not committed as oversized Git blobs). The exact source filenames and hashes are in provenance/input-sha256.txt. Python 3.12.16 was used.
