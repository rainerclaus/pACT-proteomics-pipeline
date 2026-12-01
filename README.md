# pACT proteomics pipeline

R analysis pipeline for mass-spectrometry proteomics of paediatric adrenocortical
tumours (pACT) and adjacent non-tumour adrenal cortex, from the DIA-NN
protein-group matrix to every figure panel and supplementary table.

The repository keeps the full development history: each commit is one saved
version of the script, dated by the version it represents, from the first
pipeline in February 2026 to the version used for the manuscript figures in
October 2026. The [version history](#version-history) below maps each commit to
its original file name.

## Associated publications

- Claus R, et al. *eBioMedicine* (2026, in press). Companion whole-proteome
  study; Sections 0–9: data processing, differential abundance, histological
  subtypes and the proteomic clusters C1–C4.
- Claus R, et al. Steroidogenesis manuscript (in preparation). Section 10: the
  72-protein steroid-metabolising panel.

## Structure

`pACT_proteomics_pipeline.R` runs top to bottom in numbered sections:

| Section | Content |
|---|---|
| 0 | Configuration, packages, file paths, per-section output folders |
| 1–4 | Load and align data; QC; dual-filter protein filtering (strict / liberal); log2 transformation and imputation |
| 5 | Global exploration |
| 6 | Tumour versus control differential abundance and enrichment |
| 7 | Supervised subgroup analysis (ACC / ACA / ACX) |
| 8 | Unsupervised subgroup discovery (consensus clustering, NMF) |
| 9 | Translational and therapeutic analyses |
| 10 | Steroid-metabolising enzyme profiling (72-protein panel), including the histological-subtype comparison (10.12d), endocrine-phenotype prediction (10.23), conclusion-level indices (10.24–10.31) and same-patient replicate concordance (10.32–10.34) |

Section 10 requires Sections 0–8 to have run; it does not depend on Section 9.

`tools/report_package_versions.R` prints the installed version of every package
the steroidogenesis analyses use, in the order of the manuscript's Key
Resources Table, followed by `sessionInfo()`.

## Running the pipeline

1. Set `BASE_DIR` in Section 0.1 to your project folder.
2. Place the inputs below at the paths defined in Section 0.1.
3. Run the script top to bottom. Results are written to per-section folders
   under `OUTDIR`; plots from Section 10 are drawn to the active graphics device.

Set `PUBLICATION_RUN <- TRUE` before running for the full number of
permutations and random panels; the default uses fewer for speed. All
resampling uses fixed seeds (`set.seed(42)`).

### Inputs (not included)

| Path (Section 0.1) | Content |
|---|---|
| `data/report.pg_matrix_correct.tsv` | DIA-NN protein-group matrix, tab-separated |
| `sample_information/sample_info.csv` | Sample annotation, semicolon-separated |
| `sample_information/replicate_groups.csv` | Same-patient sample groups for 10.32, comma-separated; columns `PatientGroup, Sample, SampleID, Site, Date, ReplicateType` |

### Software

Developed in R (4.3–4.6). Required packages: dplyr, tidyr, tibble, purrr,
forcats, rlang, ggplot2, ggrepel, ggnewscale, ggtext, ggalluvial, ggtern, gridExtra, scales,
RColorBrewer, pheatmap, limma, ConsensusClusterPlus, NMF, cluster, umap,
clusterProfiler, enrichplot, ReactomePA, DOSE, msigdbr, org.Hs.eg.db,
ActivePathways, survival, survminer, glmnet, igraph, vegan, pROC, randomForest,
nnet, caret, dunn.test, openxlsx. The exact versions used for the
steroidogenesis manuscript are listed in its Key Resources Table.

## Data availability

No data are included in this repository. The mass-spectrometry data will be
deposited in a public repository (accession to be added). Clinical data
originate from the German MET registry and are available under the registry's
data-access procedures.

### Patient-level annotation removed before publication

Three versions (2026-08-06 replicate concordance, 2026-08-29, 2026-10-01) had a
table of same-patient samples written directly into the code, including
sampling dates, tumour and metastasis sites, diagnoses and registry numbers.
Before publication this was removed from all three: the 2026-08-06 version
loses an annotation column that the code never read, and the two later
versions read the table from `replicate_groups.csv` instead. Reading the file
gives a table identical to the hard-coded one. Nothing else in the history was
altered.

## Version history

Three versions from 19 March 2026 were saved mid-edit and do not parse in R;
they are kept as saved.

| Date | Tag | Original file name | Summary |
|---|---|---|---|
| 2026-02-14 | v0.1.0 | `14-02-2026_proteomics_clean_and_commented.R` | Initial pipeline, Sections 0–8 |
| 2026-02-22 | | `22-02-2026_proteomics_clean_and_commented_extensive_documentation.R` | Extensive documentation; Sections 9 and 10 added |
| 2026-02-24 | | `24-02-2026_proteomics_clean_and_commented_extensive_documentation.R` | Streamlined variant without Section 10 and convergence scoring |
| 2026-03-19 | | `19-03-2026_proteomics_clean_and_commented_fixed.R` | Convergence scoring restored; actionable targets (does not parse) |
| 2026-03-19 | | `19-03-2026_proteomics_clean_and_commented_fixed_rev.R` | Whitespace only (does not parse) |
| 2026-03-19 | | `19-03-2026_proteomics_clean_and_commented_fixed_BE_control_terminology_rev.R` | Figure labels "Control" / "Tumour" (does not parse) |
| 2026-03-19 | | `19-03-2026_Section10_steroid_enzymes.R` | Standalone Section 10 module |
| 2026-03-20 | v0.2.0 | `20-03-2026_proteomics_Section1-10_clean_and_commented.R` | Section 10 merged into the pipeline |
| 2026-06-17 | | `17-06-2026_proteomics_Section1-10_clean_and_commented.R` | Expert-concordance scoring; the THS gap (10.23.10–12) |
| 2026-06-17 | | `17-06-2026_proteomics_Section1-10_clean_and_commented_postSAW.R` | Fixes from expert review |
| 2026-06-18 | | `18-06-2026_proteomics_Section1-11.R` | Section 11 (DLK1) added |
| 2026-06-19 | | `19-06-2026_proteomics_Section1-11_with_inventory.R` | Output folders per section; script inventory |
| 2026-06-20 | v0.3.0 | `20-06-2026_proteomics_Section1-11_complementary.R` | Section 11 rebuilt |
| 2026-06-20 | | `20-06-2026_proteomics_Section1-11_complementary_fixed.R` | Graphics-device robustness |
| 2026-08-06 | v0.4.0 | `30-07-2026_proteomics_Section1-11_complementary_fixed.R` | "Control" terminology; Section 10 audit; subtype comparison; urine metabolome removed |
| 2026-08-06 | | `30-07-2026_proteomics_Section1-11_complementary_fixed_including_duplicate_analyses.R` | Replicate concordance (10.32–10.34) |
| 2026-08-29 | | `29-08-2026_proteomics_Section1-11_complementary_fixed_including_duplicate_analyses.R` | Section 11 removed; replicate classes re-annotated |
| 2026-10-01 | | `01-10-2026_proteomics_Section1-11_complementary_fixed_including_duplicate_analyses.R` | Version used for the manuscript figures |
| 2026-12-01 | v1.0.0 | — | Documentation, citation metadata, licence |

The two files named 30-07-2026 contain changes recorded up to 6 August 2026 and
are dated accordingly. A second copy of the
`..._BE_control_terminology_rev` file (`..._rev_2.R`) was byte-identical and is
not a separate commit.

## Citation

If you use this code, please cite the associated publications and this
repository (see `CITATION.cff`).

## Licence

MIT; see `LICENSE`.
