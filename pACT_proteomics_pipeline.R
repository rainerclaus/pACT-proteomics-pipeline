############################################################
##                                                        ##
##  PROTEOMICS ANALYSIS PIPELINE                          ##
##  Adrenocortical Tumour (ACT) proteomic profiling       ##
##                                                        ##
##  Covers:                                               ##
##    - Data loading, QC, and filtering                   ##
##    - Tumor vs normal differential expression           ##
##    - Pathway / gene-set enrichment (GO, KEGG, etc.)    ##
##    - Supervised tumor subgroup analysis (ACC/ACA/ACX)  ##
##    - Unsupervised consensus clustering + NMF           ##
##    - Clinical association & survival                   ##
##    - Adrenal zonation inference                        ##
##    - Minimal IHC marker panel selection                ##
##                                                        ##
############################################################

############################################################
##                                                        ##
##  SECTION 0 — CONFIGURATION & LIBRARIES                 ##
##                                                        ##
############################################################

# Load all required packages silently.  Key dependencies:
#   dplyr / tidyr     — data wrangling and reshaping
#   ggplot2 / ggrepel — plotting and non-overlapping labels
#   limma             — linear models for differential expression
#   pheatmap          — annotated heatmaps
#   umap              — non-linear dimensionality reduction
#   clusterProfiler / enrichplot / org.Hs.eg.db
#                     — GO, KEGG over-representation & GSEA
#   ReactomePA        — Reactome pathway enrichment
#   msigdbr           — MSigDB gene-set collections (Hallmark, C6, C2)
#   DOSE              — Disease Ontology & DisGeNET enrichment
#   ConsensusClusterPlus — consensus clustering (CCP)
#   NMF               — non-negative matrix factorisation rank survey
#   cluster           — silhouette analysis
#   survival / survminer — Kaplan-Meier & log-rank tests
#   ggalluvial / ggnewscale — alluvial diagrams with dual fills
#   ggtern            — ternary composition plots
#   vegan             — ecological diversity (unused here but loaded)
#   RColorBrewer      — colour palettes for heatmaps and plots
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(limma)
  library(pheatmap)
  library(umap)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(RColorBrewer)
  library(ReactomePA)
  library(enrichplot)
  library(ggtext)
  library(ggnewscale)
  library(vegan)
  library(ggtern)
  library(msigdbr)
  library(DOSE)
  library(ConsensusClusterPlus)
  library(NMF)
  library(cluster)
  library(survival)
  library(survminer)
  library(ggalluvial)
  library(glmnet)
})

# Global random seed for reproducibility of UMAP, CCP, NMF, and permutation tests.
set.seed(42)

# ---- 0.1  File paths ----
# BASE_DIR   — root of the project directory tree
# PATH_EXPR  — tab-separated protein-group matrix exported by DIA-NN / Spectronaut
#              (rows = protein groups, first columns = annotation, remaining = samples)
# PATH_PHENO — sample information CSV (semicolon-delimited) with at least
#              file_name, sample_type, and optionally Diagnosis, Ki67, OS, etc.
# OUTDIR     — all results (CSVs, PDFs, PNGs) are written here
BASE_DIR  <- normalizePath("~/Dokumente/projects/", mustWork = FALSE)
PATH_EXPR  <- file.path(BASE_DIR, "proteomic_data_ACT_final_analysis/RaC/data/report.pg_matrix.tsv")
PATH_PHENO <- file.path(BASE_DIR, "proteomic_data_ACT_final_analysis/RaC/sample_information/sample_info.csv")
OUTDIR     <- file.path(BASE_DIR, "proteomic_data_ACT_final_analysis/RaC/results_new/")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ---- 0.2  Column name mapping ----
# COL_GENE_SYMBOL  — column in the expression file that holds gene symbols
# FIRST_EXPR_COL   — first numeric expression column index (columns 1..5 are annotation)
# COL_SAMPLE_ID    — column in phenotype file used to match expression columns
# COL_GROUP        — column encoding sample type: "normal", "tumor", or "empty"
# COL_DIAGNOSIS    — optional column with numeric diagnosis codes (1=ACC, 2=ACA, 3=ACX, 4=other)
COL_GENE_SYMBOL <- "Genes"
FIRST_EXPR_COL  <- 6

COL_SAMPLE_ID   <- "file_name"
COL_GROUP       <- "sample_type"    # normal / tumor / empty (controls)
COL_DIAGNOSIS   <- "Diagnosis"      # optional

# ---- 0.3  Analysis parameters ----
# MIN_PRESENCE_PER_PROTEIN — minimum fraction of samples in EACH group where a
#                            protein must be detected (non-NA) to pass filtering.
#                            Applied independently per group to avoid bias.
# MIN_PRESENCE_PER_SAMPLE  — samples with fewer detected proteins than this
#                            fraction are flagged during QC (not removed automatically).
# LOG_PSEUDOCOUNT          — value added before log2 to avoid log(0).
# Z_FOR_VISUALIZATION      — if TRUE, row-wise z-score normalisation is applied
#                            for heatmaps and UMAP; limma always uses log2 values.
# DE_FDR / DE_LOGFC        — significance thresholds for differential expression.
# ROBUST_EBAYES            — if TRUE, limma uses robust empirical Bayes shrinkage
#                            (recommended for proteomics with potential outliers).
MIN_PRESENCE_PER_PROTEIN <- 0.50
MIN_PRESENCE_PER_SAMPLE  <- 0.50
LOG_PSEUDOCOUNT          <- 1
Z_FOR_VISUALIZATION      <- TRUE
DE_FDR                   <- 0.05
DE_LOGFC                 <- 1
ENRICH_LOGFC             <- DE_LOGFC
ROBUST_EBAYES            <- TRUE
MIN_VALID_VALUES_DE      <- 3     # min non-NA values per group for DE inclusion
IMPUTE_WIDTH             <- 0.3   # width of imputation Gaussian (fraction of sd)
IMPUTE_DOWNSHIFT         <- 1.8   # downshift of imputation Gaussian (multiples of sd)

# ---- 0.4  Color palettes ----
GROUP_COLORS_QC <- c(normal = "blue", tumor = "red", empty = "grey50")
GROUP_COLORS_TN <- c(normal = "blue", tumor = "red")

############################################################
##                                                        ##
##  HELPER FUNCTIONS                                      ##
##                                                        ##
############################################################

# canon_id()
#   Canonicalise sample identifiers for robust matching between
#   the expression matrix column names and the phenotype table.
#   Applies make.names() and strips leading "X" added by R.

canon_id <- function(x) {
  x <- as.character(x)
  x <- make.names(x)
  x <- sub("^X", "", x)
  x
}

# zscore_rows_na_safe()
#   Row-wise z-score normalisation that tolerates NA values.
#   Rows with zero variance are set to 0.  Remaining NAs are
#   optionally replaced with 0 (default) to avoid downstream issues.
zscore_rows_na_safe <- function(mat, na_to_zero = TRUE) {
  mat <- as.matrix(mat)
  z <- t(apply(mat, 1, function(x) {
    mu <- mean(x, na.rm = TRUE)
    s  <- sd(x, na.rm = TRUE)
    if (!is.finite(mu) || !is.finite(s) || s == 0) {
      out <- rep(0, length(x))
    } else {
      out <- (x - mu) / s
    }
    if (na_to_zero) out[is.na(out)] <- 0
    out
  }))
  rownames(z) <- rownames(mat)
  colnames(z) <- colnames(mat)
  z
}

# guess_is_already_log()
#   Heuristic to detect whether expression values are already on a
#   log scale by inspecting the spread of the 1st/99th percentile.
guess_is_already_log <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) < 100) return(FALSE)
  q <- quantile(x, probs = c(0.01, 0.5, 0.99), na.rm = TRUE)
  (q[3] < 50) && ((q[3] - q[1]) < 50)
}

# skewness_check()
#   Compute sample skewness (third standardised moment) for a
#   numeric vector, used to assess distribution shape per sample.
skewness_check <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3) return(NA_real_)
  s <- sd(x)
  if (!is.finite(s) || s == 0) return(NA_real_)
  m <- mean(x)
  mean(((x - m) / s)^3)
}

############################################################
##                                                        ##
##  SECTION 1 — LOAD & ALIGN DATA                        ##
##                                                        ##
############################################################

# Read the protein-group expression matrix and phenotype table,
# align sample identifiers robustly via canonical ID matching,
# and build the initial expression + annotation objects.

# Read the expression matrix.  check.names = FALSE preserves original column names
# (which are raw file paths) so they can be matched to phenotype entries.
proteomics_data <- read.delim(PATH_EXPR, sep = "\t", header = TRUE, check.names = FALSE)
stopifnot(COL_GENE_SYMBOL %in% colnames(proteomics_data))

# Extract gene symbols and the numeric expression sub-matrix.
# Columns 1..(FIRST_EXPR_COL-1) contain annotation (protein IDs, genes, etc.).
gene_symbol_raw <- as.character(proteomics_data[[COL_GENE_SYMBOL]])

# Coerce all expression columns to numeric (guards against mixed-type imports).
expr_raw <- proteomics_data[, FIRST_EXPR_COL:ncol(proteomics_data)]
expr_raw <- as.data.frame(expr_raw, check.names = FALSE)
expr_raw <- as.data.frame(lapply(expr_raw, function(x) as.numeric(as.character(x))),
                          check.names = FALSE)

# Assign gene symbols as row names; make.unique() resolves duplicates (e.g., UNKNOWN.1).
rownames(expr_raw) <- make.unique(ifelse(is.na(gene_symbol_raw) | gene_symbol_raw == "",
                                         "UNKNOWN", gene_symbol_raw))

# Lightweight annotation table mapping row IDs → gene symbols.
# Carried through the pipeline for labelling DE results and enrichment inputs.
protein_annot <- tibble(
  ProteinID = rownames(expr_raw),
  SYMBOL    = gene_symbol_raw
)

# Read phenotype / sample information (semicolon-separated CSV)
pheno <- read.csv2(PATH_PHENO, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(COL_SAMPLE_ID %in% colnames(pheno))
stopifnot(COL_GROUP %in% colnames(pheno))

# Align expression columns to phenotype rows via canonical IDs
sample_ids_raw <- pheno[[COL_SAMPLE_ID]]
expr_cols_raw  <- colnames(expr_raw)

# Canonical IDs strip R-unsafe characters and leading "X" so that names like
# "20230401_sample01.raw" in the phenotype file match column headers that R
# may have mangled to "X20230401_sample01.raw".
sample_ids_can <- canon_id(sample_ids_raw)
expr_cols_can  <- canon_id(expr_cols_raw)

missing_in_expr <- setdiff(sample_ids_can, expr_cols_can)
extra_in_expr   <- setdiff(expr_cols_can, sample_ids_can)

message("Missing samples in expression (canonical match): ", length(missing_in_expr))
message("Extra samples in expression (canonical match): ", length(extra_in_expr))

# Build lookup tables to translate between raw and canonical identifiers.
# The intersection of canonical IDs determines which samples are retained.
expr_lookup  <- tibble(expr_col_raw = expr_cols_raw,  expr_col_can = expr_cols_can)
pheno_lookup <- tibble(pheno_id_raw = sample_ids_raw, pheno_id_can = sample_ids_can)

keep_can <- intersect(pheno_lookup$pheno_id_can, expr_lookup$expr_col_can)

expr_order_raw <- pheno_lookup %>%
  filter(pheno_id_can %in% keep_can) %>%
  left_join(expr_lookup, by = c("pheno_id_can" = "expr_col_can")) %>%
  pull(expr_col_raw)

expr_raw <- expr_raw[, expr_order_raw, drop = FALSE]

pheno <- pheno %>%
  mutate(.sample_id_can = canon_id(.data[[COL_SAMPLE_ID]])) %>%
  filter(.sample_id_can %in% keep_can) %>%
  arrange(match(.sample_id_can, keep_can)) %>%
  mutate(.sample_id = .data[[COL_SAMPLE_ID]])

stopifnot(ncol(expr_raw) == nrow(pheno))
colnames(expr_raw) <- pheno$.sample_id

# Create a three-level factor for all groups including empty controls.
# "empty" controls are retained in QC plots but excluded from all statistical analyses.
pheno <- pheno %>%
  mutate(Group_all = factor(.data[[COL_GROUP]], levels = c("normal", "tumor", "empty")))

message("Group counts (including empty):")
print(table(pheno$Group_all, useNA = "ifany"))

############################################################
##                                                        ##
##  SECTION 2 — QUALITY CONTROL & EMPTY-CONTROL HANDLING  ##
##                                                        ##
############################################################

# Evaluate detection rates per sample (including empty controls),
# flag low-coverage samples, then create analysis-only subsets
# that exclude empty controls.

# ---- 2.1  QC overview (including empty controls) ----
# Count the number of non-missing (detected) protein groups per sample.
# This serves as the primary QC metric: samples with very few detections
# may indicate failed injections or poor sample quality.
detected_per_sample <- colSums(!is.na(expr_raw))
total_proteins      <- nrow(expr_raw)
fraction_detected   <- detected_per_sample / total_proteins

qc_samples <- tibble(
  Sample           = pheno$sample_name_alt,
  Detected         = detected_per_sample,
  FractionDetected = fraction_detected,
  Group            = pheno$Group_all
)

print(
  ggplot(qc_samples %>% dplyr::filter(Group != "empty"),
         aes(x = Group, y = Detected, color = Group)) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
    scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    labs(title = "Detected proteins per sample (QC, normal & tumor only)",
         x = "", y = "Detected proteins", color = NULL)
)

write.csv(qc_samples,
          file.path(OUTDIR, "QC_detected_proteins_per_sample_including_empty.csv"),
          row.names = FALSE)

# Flag (but do not automatically remove) samples below the coverage threshold.
# Manual review of these samples is recommended before exclusion.
low_cov <- qc_samples %>% filter(FractionDetected < MIN_PRESENCE_PER_SAMPLE)
if (nrow(low_cov) > 0) {
  message("WARNING: low-coverage samples (<", MIN_PRESENCE_PER_SAMPLE * 100, "% detected):")
  print(low_cov)
}

# ---- 2.2  Create analysis-only subsets (exclude empties + manually excluded samples) ----
# From this point forward, all statistical analyses use only normal + tumor samples.
# Suffix "_a" denotes "analysis-only" objects (pheno_a, expr_a).
#
# MANUAL EXCLUSIONS: samples listed in EXCLUDE_SAMPLES are removed from all analyses.
# Matching is done against sample_name_alt (the short label, e.g. "59AT").
EXCLUDE_SAMPLES <- c("59AT", "59ET")

keep_analysis <- pheno$Group_all %in% c("normal", "tumor") &
  !pheno$sample_name_alt %in% EXCLUDE_SAMPLES

pheno_a <- pheno %>%
  filter(keep_analysis) %>%
  mutate(Group = factor(as.character(Group_all), levels = c("normal", "tumor")))

message("Manually excluded samples: ", paste(EXCLUDE_SAMPLES, collapse = ", "))

expr_a <- expr_raw[, pheno_a$.sample_id, drop = FALSE]

stopifnot(ncol(expr_a) == nrow(pheno_a))
message("Group counts (analysis only; empty and excluded samples removed):")
print(table(pheno_a$Group, useNA = "ifany"))

############################################################
##                                                        ##
##  SECTION 3 — PROTEIN FILTERING (analysis-only)         ##
##                                                        ##
############################################################

# Two parallel filters are applied, following the dual-filter strategy
# of Schweizer et al. (EMBO Mol Med, 2023 / Mann group):
#
#   STRICT filter  — used for visualisation (PCA, UMAP, heatmaps, z-scores):
#                    protein must be detected in >= MIN_PRESENCE_PER_PROTEIN of
#                    samples in EVERY group.  Multivariate methods are sensitive
#                    to missing values, so a high completeness threshold is
#                    appropriate here.
#
#   LIBERAL filter — used for differential expression (limma):
#                    protein must have >= MIN_VALID_VALUES_DE non-NA values in
#                    AT LEAST ONE group.  This retains group-specific proteins
#                    (e.g. tumour-exclusive) that the strict filter would
#                    discard, avoiding a systematic bias against the most
#                    biologically interesting candidates.  Remaining NAs are
#                    filled by Gaussian left-tail imputation (see Section 4).

group_levels <- levels(pheno_a$Group)

# Per-protein detection rate within each group (used by both filters and plots)
present_by_group <- lapply(group_levels, function(g) {
  idx <- which(pheno_a$Group == g)
  if (length(idx) == 0) stop("No samples in group: ", g)
  rowMeans(!is.na(expr_a[, idx, drop = FALSE]))
})
names(present_by_group) <- group_levels

# --- STRICT filter (visualisation) ---
# Protein must meet MIN_PRESENCE_PER_PROTEIN in EVERY group.
keep_strict <- Reduce(`&`, lapply(present_by_group, function(p) p >= MIN_PRESENCE_PER_PROTEIN))

expr_filt          <- expr_a[keep_strict, , drop = FALSE]
protein_annot_filt <- protein_annot %>% filter(ProteinID %in% rownames(expr_filt))

# --- LIBERAL filter (DE / limma) ---
# Protein must have >= MIN_VALID_VALUES_DE valid values in AT LEAST ONE group.
valid_per_group <- lapply(group_levels, function(g) {
  idx <- which(pheno_a$Group == g)
  rowSums(!is.na(expr_a[, idx, drop = FALSE]))
})
names(valid_per_group) <- group_levels

keep_liberal <- Reduce(`|`, lapply(valid_per_group, function(v) v >= MIN_VALID_VALUES_DE))

expr_filt_de          <- expr_a[keep_liberal, , drop = FALSE]
protein_annot_filt_de <- protein_annot %>% filter(ProteinID %in% rownames(expr_filt_de))

message("Proteins before filtering (analysis set):          ", nrow(expr_a))
message("Proteins after STRICT filter (visualisation):      ", nrow(expr_filt))
message("Proteins after LIBERAL filter (DE / limma):        ", nrow(expr_filt_de))
message("Group-specific proteins (liberal only):            ",
        nrow(expr_filt_de) - nrow(expr_filt))

# ---- 3.1  Filtering summary bar chart (strict vs. liberal) ----
# Grouped bar chart comparing how many proteins each filter retains.
filter_summary <- tibble(
  Filter = factor(rep(c("Strict (visualisation)", "Liberal (DE/limma)"), each = 2),
                  levels = c("Strict (visualisation)", "Liberal (DE/limma)")),
  Status = factor(rep(c("Retained", "Removed"), 2), levels = c("Retained", "Removed")),
  Count  = c(sum(keep_strict),  sum(!keep_strict),
             sum(keep_liberal), sum(!keep_liberal))
)

print(
  ggplot(filter_summary, aes(x = Filter, y = Count, fill = Status)) +
    geom_col(position = "dodge", width = 0.6, alpha = 0.85) +
    geom_text(aes(label = Count), position = position_dodge(width = 0.6),
              vjust = -0.5, size = 3.5) +
    scale_fill_manual(values = c(Retained = "steelblue", Removed = "grey60")) +
    theme_minimal() +
    labs(title = "Protein counts: strict vs. liberal filter",
         subtitle = paste0("Strict: >=", MIN_PRESENCE_PER_PROTEIN * 100,
                           "% per group  |  Liberal: >=", MIN_VALID_VALUES_DE,
                           " valid values in at least one group"),
         x = "", y = "Number of proteins", fill = NULL)
)

# ---- 3.2  Detection rate scatter: normal vs. tumor ----
# Each point is one protein; colour shows its filter status:
#   steelblue = passes strict filter (visualisation + DE)
#   orange    = passes liberal only (DE only; group-specific proteins)
#   grey      = removed by both filters
filter_df <- tibble(
  ProteinID   = rownames(expr_a),
  Rate_normal = present_by_group[["normal"]],
  Rate_tumor  = present_by_group[["tumor"]],
  Filter      = dplyr::case_when(
    keep_strict  ~ "Strict (viz + DE)",
    keep_liberal ~ "Liberal only (DE)",
    TRUE         ~ "Removed"
  )
) %>% mutate(Filter = factor(Filter,
                             levels = c("Strict (viz + DE)", "Liberal only (DE)", "Removed")))

print(
  ggplot(filter_df, aes(x = Rate_normal, y = Rate_tumor, color = Filter)) +
    geom_point(size = 0.8, alpha = 0.5) +
    geom_vline(xintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed", color = "steelblue") +
    geom_hline(yintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed", color = "steelblue") +
    scale_color_manual(values = c("Strict (viz + DE)"  = "steelblue",
                                  "Liberal only (DE)"  = "darkorange",
                                  "Removed"            = "grey80")) +
    theme_minimal() +
    labs(title = "Per-protein detection rate: normal vs. tumor",
         subtitle = "Orange = retained by liberal filter only (group-specific proteins)",
         x = "Detection rate (normal)", y = "Detection rate (tumor)",
         color = NULL) +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
)

# ---- 3.3  Detection rate histograms per group ----
filter_long <- bind_rows(
  tibble(Group = "normal", Rate = present_by_group[["normal"]]),
  tibble(Group = "tumor",  Rate = present_by_group[["tumor"]])
)

print(
  ggplot(filter_long, aes(x = Rate, fill = Group)) +
    geom_histogram(binwidth = 0.05, position = "identity", alpha = 0.5) +
    geom_vline(xintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed",
               color = "steelblue", linewidth = 0.8) +
    scale_fill_manual(values = GROUP_COLORS_TN) +
    facet_wrap(~Group, ncol = 1) +
    theme_minimal() +
    labs(title = "Distribution of per-protein detection rates",
         subtitle = paste0("Blue dashed = strict threshold (", MIN_PRESENCE_PER_PROTEIN * 100, "%)"),
         x = "Fraction of samples with detection", y = "Number of proteins",
         fill = NULL) +
    theme(legend.position = "none")
)

# Export filter classification for reference
filter_export <- filter_df %>% left_join(protein_annot, by = "ProteinID")
write.csv(filter_export,
          file.path(OUTDIR, "3_protein_filter_classification.csv"),
          row.names = FALSE)

# ---- 3.2  Detection rate scatter: normal vs. tumor ----
# Each point is one protein; colour indicates whether it passed filtering.
# Dashed lines mark the MIN_PRESENCE_PER_PROTEIN threshold on each axis.
filter_df <- tibble(
  ProteinID    = rownames(expr_a),
  Rate_normal  = present_by_group[["normal"]],
  Rate_tumor   = present_by_group[["tumor"]],
  Passed       = keep_protein
)

print(
  ggplot(filter_df, aes(x = Rate_normal, y = Rate_tumor, color = Passed)) +
    geom_point(size = 0.8, alpha = 0.5) +
    geom_vline(xintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed", color = "grey30") +
    geom_hline(yintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed", color = "grey30") +
    scale_color_manual(values = c("TRUE" = "steelblue", "FALSE" = "grey70"),
                       labels = c("TRUE" = "Retained", "FALSE" = "Removed")) +
    theme_minimal() +
    labs(title = "Per-protein detection rate: normal vs. tumor",
         x = "Detection rate (normal)", y = "Detection rate (tumor)",
         color = NULL)
)

# ---- 3.3  Detection rate histograms per group ----
# Overlay the distribution of detection rates for each group,
# with a vertical line at the filtering threshold.
filter_long <- bind_rows(
  tibble(Group = "normal", Rate = present_by_group[["normal"]]),
  tibble(Group = "tumor",  Rate = present_by_group[["tumor"]])
)

print(
  ggplot(filter_long, aes(x = Rate, fill = Group)) +
    geom_histogram(binwidth = 0.05, position = "identity", alpha = 0.5) +
    geom_vline(xintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed", color = "grey30") +
    scale_fill_manual(values = GROUP_COLORS_TN) +
    facet_wrap(~Group, ncol = 1) +
    theme_minimal() +
    labs(title = "Distribution of per-protein detection rates",
         x = "Fraction of samples with detection", y = "Number of proteins",
         fill = NULL) +
    theme(legend.position = "none")
)

############################################################
##                                                        ##
##  SECTION 4 — DATA TRANSFORMATIONS                      ##
##                                                        ##
############################################################

# Log2-transform (if not already log-scale), compute z-scores for
# visualisation, and generate a per-sample skewness report.

# Heuristic check: some search engines (e.g., MaxQuant LFQ) output log-space
# intensities, while others (e.g., DIA-NN) output linear intensities.
# If data appears log-scale already, skip the log2 transform to avoid double-logging.
is_log_like <- guess_is_already_log(as.matrix(expr_filt))
message("Heuristic check: data already log-like? ", is_log_like)

if (is_log_like) {
  message("Using expression as-is for limma (assuming already log-scale).")
  expr_log2 <- as.matrix(expr_filt)
} else {
  message("Applying log2(x + ", LOG_PSEUDOCOUNT, ") transform.")
  expr_log2 <- log2(as.matrix(expr_filt) + LOG_PSEUDOCOUNT)
}
colnames(expr_log2) <- colnames(expr_filt)
rownames(expr_log2) <- rownames(expr_filt)

# Z-score normalisation is applied row-wise (per protein across samples).
# This removes protein-level abundance differences and highlights relative
# variation — essential for heatmaps and UMAP but NOT used for limma
# (which operates on the log2 expression values directly).
#
# Key objects produced here:
#   expr_log2                — log2-transformed expression (for limma & statistical tests)
#   z_score_normalized_data  — z-scored matrix (for visualisation, clustering, UMAP)
expr_z <- if (Z_FOR_VISUALIZATION) zscore_rows_na_safe(expr_log2, na_to_zero = TRUE) else NULL
z_score_normalized_data <- if (!is.null(expr_z)) expr_z else zscore_rows_na_safe(expr_log2, na_to_zero = TRUE)

# ---- 4.1  Skewness report (analysis-only) ----
# Compute per-sample skewness at each transformation stage.
# Ideally, log2-transformed data should be approximately symmetric (skewness ≈ 0).
# Strong positive skew in the raw data that is corrected by log2 confirms
# that the log transform was appropriate.
sk_raw  <- apply(as.matrix(expr_filt), 2, skewness_check)
sk_log2 <- apply(as.matrix(expr_log2), 2, skewness_check)
sk_z    <- apply(as.matrix(z_score_normalized_data), 2, skewness_check)

skew_report <- tibble(
  Sample    = colnames(expr_log2),
  Group     = pheno_a$Group,
  Skew_Raw  = as.numeric(sk_raw[colnames(expr_log2)]),
  Skew_Log2 = as.numeric(sk_log2[colnames(expr_log2)]),
  Skew_Z    = as.numeric(sk_z[colnames(expr_log2)])
)
write.csv(skew_report, file.path(OUTDIR, "skewness_report_analysis_only.csv"), row.names = FALSE)

# ---- 4.1b  Log2 transform + imputation for the DE matrix (liberal filter) ----
#
# The liberal-filtered matrix (expr_filt_de) contains proteins with as few as
# MIN_VALID_VALUES_DE non-NA values per group.  Before passing it to limma,
# we (1) log2-transform and (2) impute the remaining NAs using a Gaussian
# left-tail approach (sample-wise), identical to the strategy applied in
# Schweizer et al. 2023 and the Perseus software default:
#
#   For each sample: draw imputed values from
#     N(mu_sample - IMPUTE_DOWNSHIFT * sd_sample,  (IMPUTE_WIDTH * sd_sample)^2)
#
# This places imputed values in the left tail of each sample's intensity
# distribution, representing "below detection limit" intensities.
# After imputation, expr_log2_imp is fully complete (no NAs) and ready for limma.

if (is_log_like) {
  expr_log2_de <- as.matrix(expr_filt_de)
} else {
  expr_log2_de <- log2(as.matrix(expr_filt_de) + LOG_PSEUDOCOUNT)
}
colnames(expr_log2_de) <- colnames(expr_filt_de)
rownames(expr_log2_de) <- rownames(expr_filt_de)

# Sample-wise Gaussian imputation
set.seed(42)
expr_log2_imp <- apply(expr_log2_de, 2, function(x) {
  missing   <- is.na(x)
  if (!any(missing)) return(x)
  mu_s      <- mean(x, na.rm = TRUE)
  sd_s      <- sd(x,   na.rm = TRUE)
  if (!is.finite(sd_s) || sd_s == 0) sd_s <- 0.1
  imputed   <- rnorm(sum(missing),
                     mean = mu_s - IMPUTE_DOWNSHIFT * sd_s,
                     sd   = IMPUTE_WIDTH * sd_s)
  x[missing] <- imputed
  x
})
colnames(expr_log2_imp) <- colnames(expr_log2_de)
rownames(expr_log2_imp) <- rownames(expr_log2_de)

message("DE matrix after imputation — any NAs remaining: ", anyNA(expr_log2_imp))
message("Proteins in DE matrix: ", nrow(expr_log2_imp),
        " (", nrow(expr_log2_imp) - nrow(expr_log2), " additional vs. strict filter)")

# ---- 4.1c  Imputation diagnostics plot ----
# Compare the density of observed vs. imputed values to confirm that
# imputed values fall in the expected left tail.
n_max   <- 100000
obs_idx <- which(!is.na(as.matrix(expr_log2_de)))
imp_idx <- which( is.na(as.matrix(expr_log2_de)))

impute_diag <- bind_rows(
  tibble(Type  = "Observed",
         Value = sample(as.matrix(expr_log2_de)[obs_idx],
                        min(n_max, length(obs_idx)))),
  tibble(Type  = "Imputed",
         Value = sample(as.matrix(expr_log2_imp)[imp_idx],
                        min(n_max, length(imp_idx))))
)

print(
  ggplot(impute_diag, aes(x = Value, fill = Type)) +
    geom_density(alpha = 0.5) +
    scale_fill_manual(values = c(Observed = "steelblue", Imputed = "darkorange")) +
    theme_minimal() +
    labs(title = "Imputation diagnostics: observed vs. imputed values (DE matrix)",
         subtitle = paste0("Gaussian imputation: downshift = ", IMPUTE_DOWNSHIFT,
                           ", width = ", IMPUTE_WIDTH),
         x = "log2 intensity", y = "Density", fill = NULL)
)

# ---- 4.2  Intensity distribution: raw vs. log2 (density) ----
# Randomly sample up to 200,000 values to keep plotting fast.
set.seed(42)
raw_vals  <- as.numeric(as.matrix(expr_filt))
log2_vals <- as.numeric(expr_log2)
n_samp    <- min(200000, sum(is.finite(raw_vals)))

density_df <- bind_rows(
  tibble(Stage = "Raw",  Value = sample(raw_vals[is.finite(raw_vals)],   n_samp)),
  tibble(Stage = "Log2", Value = sample(log2_vals[is.finite(log2_vals)], n_samp))
) %>% mutate(Stage = factor(Stage, levels = c("Raw", "Log2")))

print(
  ggplot(density_df, aes(x = Value, fill = Stage)) +
    geom_density(alpha = 0.5) +
    scale_fill_manual(values = c(Raw = "grey60", Log2 = "steelblue")) +
    facet_wrap(~Stage, scales = "free", ncol = 2) +
    theme_minimal() +
    labs(title = "Intensity distribution before and after log2 transformation",
         x = "Intensity", y = "Density", fill = NULL) +
    theme(legend.position = "none")
)

# ---- 4.3  Per-sample boxplots (log2) ----
# Visualise sample-level median and spread after log2 transformation.
# Samples are coloured by group; the order follows pheno_a.
log2_long <- as.data.frame(expr_log2) %>%
  tibble::rownames_to_column("ProteinID") %>%
  tidyr::pivot_longer(-ProteinID, names_to = "Sample", values_to = "Log2Int") %>%
  dplyr::filter(is.finite(Log2Int)) %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id, Group, sample_name_alt),
                   by = c("Sample" = ".sample_id"))

print(
  ggplot(log2_long, aes(x = reorder(sample_name_alt, as.integer(Group)),
                        y = Log2Int, fill = Group)) +
    geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, lwd = 0.3) +
    scale_fill_manual(values = GROUP_COLORS_TN) +
    theme_minimal() +
    labs(title = "Per-sample log2 intensity distribution",
         x = "Sample", y = "log2 Intensity", fill = NULL) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
          legend.position = "top")
)

# ---- 4.4  Skewness across transformation stages ----
# Line plot showing how skewness changes from raw → log2 → z-score per sample.
skew_long <- skew_report %>%
  tidyr::pivot_longer(cols = starts_with("Skew_"), names_to = "Stage", values_to = "Skewness") %>%
  dplyr::mutate(Stage = factor(sub("Skew_", "", Stage), levels = c("Raw", "Log2", "Z")),
                SampleLabel = pheno_a$sample_name_alt[match(Sample, pheno_a$.sample_id)])

print(
  ggplot(skew_long, aes(x = Stage, y = Skewness, color = Group, group = Sample)) +
    geom_line(alpha = 0.4, linewidth = 0.4) +
    geom_point(size = 1.5, alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    scale_color_manual(values = GROUP_COLORS_TN) +
    theme_minimal() +
    labs(title = "Per-sample skewness across transformation stages",
         x = "Transformation stage", y = "Skewness", color = NULL)
)

############################################################
##                                                        ##
##  SECTION 5 — GLOBAL EXPLORATION                        ##
##                                                        ##
############################################################

# Unsupervised dimensionality reduction (PCA, UMAP) on the
# analysis-only z-score matrix to visualise sample separation.

# Sanity checks: confirm that expression matrix columns are perfectly aligned
# with phenotype rows.  Misalignment would silently produce wrong results.
stopifnot(identical(colnames(z_score_normalized_data), pheno_a$.sample_id))
stopifnot(identical(colnames(expr_log2), pheno_a$.sample_id))

# ---- 5.1  PCA ----
# PCA on the transposed z-score matrix (samples as rows, proteins as columns).
# scale. = FALSE because the data is already z-scored; double-scaling would
# further distort the variance structure.
pca_after <- prcomp(t(z_score_normalized_data), scale. = FALSE)
pca_after_data <- as.data.frame(pca_after$x) %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(pheno_a, by = c("Sample" = ".sample_id"))

print(
  ggplot(pca_after_data, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 2, alpha = 0.5) +
    scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    labs(x = "PC1", y = "PC2", color = NULL, title = "PCA (analysis-only)")
)

# ---- 5.2  UMAP ----
set.seed(42)
# UMAP provides non-linear embedding that can reveal cluster structure
# not visible in PCA.  Default parameters (n_neighbors=15, min_dist=0.1)
# are used; adjust if the cohort size is very small (< 30 samples).
umap_result <- umap(t(z_score_normalized_data))
umap_df <- as.data.frame(umap_result$layout)
colnames(umap_df) <- c("UMAP1", "UMAP2")

umap_df <- umap_df %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(pheno_a, by = c("Sample" = ".sample_id"))

print(
  ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Group)) +
    geom_point(size = 2, alpha = 0.5) +
    scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    labs(x = "UMAP1", y = "UMAP2", color = NULL, title = "UMAP (analysis-only)")
)

############################################################
##                                                        ##
##  SECTION 6 — TUMOR vs NORMAL ANALYSIS                  ##
##                                                        ##
############################################################

# Differential expression (limma), protein ranking, clustering,
# volcano plots, and pathway / gene-set enrichment analyses
# comparing tumor samples to normal adrenal cortex controls.

# ==========================================================
# ---- 6.1  Protein ranking by tumor mean z-score ----
# ==========================================================
# Rank all proteins by their average z-score across tumor samples.
# Label the top/bottom 15 plus user-specified genes (IGF2, CCNE1).
tumor_samples <- pheno_a %>% filter(Group == "tumor") %>% pull(.sample_id)
z_tumor <- z_score_normalized_data[, tumor_samples, drop = FALSE]
avg_z_scores <- rowMeans(z_tumor, na.rm = TRUE)

rank_df <- data.frame(ProteinID = rownames(z_tumor), Mean_Z = avg_z_scores) %>%
  left_join(protein_annot_filt, by = "ProteinID") %>%
  arrange(desc(Mean_Z)) %>%
  mutate(Rank = row_number())

forced_labels <- c("IGF2", "CCNE1")

rank_df <- rank_df %>%
  mutate(Label = case_when(
    Rank <= 15 ~ SYMBOL,
    Rank > (n() - 15) ~ SYMBOL,
    SYMBOL %in% forced_labels ~ SYMBOL,
    TRUE ~ NA_character_
  ))

print(
  ggplot(rank_df, aes(x = Rank, y = Mean_Z)) +
    geom_line(color = "darkblue", linewidth = 0.8) +
    geom_point(size = 0.5, alpha = 0.4) +
    geom_text_repel(aes(label = Label),
                    max.overlaps = 200, size = 3,
                    box.padding = 0.2,
                    min.segment.length = 0.1,
                    segment.size = 0.2) +
    theme_minimal() +
    labs(x = "Protein rank (tumor mean z)", y = "Mean Z-score",
         title = "Tumor mean Z-score ranking (analysis-only)") +
    theme(panel.grid.minor = element_blank())
)


# ==========================================================
# ---- 6.2  Unsupervised clustering (distance heatmap) ----
# ==========================================================
# Euclidean distance heatmap with annotation bars for Group
# (tumor/normal, blue/red) and Diagnosis (ACC/ACA/ACX/normal).
# Compute pairwise Euclidean distances between all samples in z-score space.
# This distance matrix is used for hierarchical clustering in the heatmap below.
sample_dist <- dist(t(z_score_normalized_data), method = "euclidean")
sample_dist_mat <- as.matrix(sample_dist)
rownames(sample_dist_mat) <- colnames(z_score_normalized_data)
colnames(sample_dist_mat) <- colnames(z_score_normalized_data)

# Build annotation data frame for pheatmap
ann <- data.frame(
  Group = factor(pheno_a$Group, levels = c("normal", "tumor")),
  stringsAsFactors = FALSE
)
rownames(ann) <- pheno_a$.sample_id

# Group colours (blue = normal, red = tumor)
ann_colors <- list(
  Group = GROUP_COLORS_TN
)

# Recode numeric Diagnosis (1/2/3/4) → ACC/ACA/ACX/other; NA → "normal"
if (COL_DIAGNOSIS %in% colnames(pheno_a)) {
  
  dx_raw <- pheno_a[[COL_DIAGNOSIS]]
  dx_chr <- as.character(dx_raw)
  
  dx_chr <- dplyr::case_when(
    is.na(dx_raw) | dx_chr == "" ~ "normal",  # <-- replaces Unknown, removes white legend box
    dx_chr == "1" ~ "ACC",
    dx_chr == "2" ~ "ACA",
    dx_chr == "3" ~ "ACX",
    TRUE ~ dx_chr
  )
  
  # Ensure consistent legend ordering
  ann$Diagnosis <- factor(dx_chr, levels = c("ACC", "ACA", "ACX", "normal"))
  
  # Diagnosis colors (NOT red/blue; distinct from Group)
  diagnosis_colors <- c(
    "ACC"    = "deepskyblue",
    "ACA"    = "orange",
    "ACX"    = "darkgreen",
    "normal" = "grey70"
  )
  
  # Only keep levels actually present (prevents pheatmap mismatch errors)
  diagnosis_colors <- diagnosis_colors[levels(ann$Diagnosis)]
  ann_colors$Diagnosis <- diagnosis_colors
} else {
  # If no diagnosis column, still show a Diagnosis bar as "normal" (optional).
  ann$Diagnosis <- factor(rep("normal", nrow(ann)), levels = c("normal"))
  ann_colors$Diagnosis <- c(normal = "grey70")
}

# Ensure annotation order matches matrix columns
ann <- ann[colnames(sample_dist_mat), , drop = FALSE]

pheatmap(
  mat                      = sample_dist_mat,
  clustering_distance_rows = sample_dist,
  clustering_distance_cols = sample_dist,
  clustering_method        = "ward.D2",
  annotation_row           = ann,
  annotation_col           = ann,
  annotation_colors        = ann_colors,
  show_rownames            = FALSE,
  show_colnames            = FALSE,
  main                     = "Sample clustering (distance heatmap) with Diagnosis + Group bars"
)

# ==========================================================
# ---- 6.3  Heatmap of top 500 variable proteins ----
# ==========================================================
# Select the 500 highest-variance proteins and display an
# unsupervised heatmap clustered with Ward's method.
# Select the 500 most variable proteins (by row variance in z-score space)
# for a more focused heatmap.  Using all proteins would make the heatmap
# very tall and dominated by low-variance (uninformative) rows.
row_vars <- apply(z_score_normalized_data, 1, var, na.rm = TRUE)
top500_ids <- names(sort(row_vars, decreasing = TRUE))[1:min(500, length(row_vars))]
heat_mat <- z_score_normalized_data[top500_ids, , drop = FALSE]

sample_annotation <- data.frame(
  SampleType = factor(pheno_a$Group, levels = c("normal", "tumor"))
)
rownames(sample_annotation) <- pheno_a$.sample_id

ann_colors2 <- list(SampleType = GROUP_COLORS_TN)

# Clip colour scale at the 1st and 99th percentiles to prevent extreme
# outliers from compressing the visible dynamic range.
lims   <- quantile(heat_mat, probs = c(0.01, 0.99), na.rm = TRUE)
breaks <- seq(lims[1], lims[2], length.out = 101)
colors <- colorRampPalette(rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")))(100)

pheatmap(
  mat               = heat_mat,
  scale             = "none",
  annotation_col    = sample_annotation,
  annotation_colors = ann_colors2,
  show_rownames     = FALSE,
  show_colnames     = FALSE,
  clustering_method = "ward.D2",
  main              = "Unsupervised Clustering (Top 500 Variable Proteins, Z-score; analysis-only)",
  breaks            = breaks,
  color             = colors
)

# ==========================================================
# ---- 6.4  Differential expression (limma) + volcano plot ----
# ==========================================================
# Fit a limma model (tumor − normal), extract DE results, and
# draw a volcano plot labelling the 15 most significant UP and
# 15 most significant DOWN proteins (ranked by adj.P.Val).
# Cell-means parameterisation (~ 0 + Group) creates one coefficient per group,
# allowing flexible contrast specification (tumor − normal).
design <- model.matrix(~ 0 + Group, data = pheno_a)
colnames(design) <- levels(pheno_a$Group)

# limma workflow:
#   1. lmFit()         — fit a linear model per protein
#   2. contrasts.fit() — apply the tumor-vs-normal contrast
#   3. eBayes()        — empirical Bayes moderation of variance estimates;
#                        robust = TRUE uses a heavier-tailed prior, reducing
#                        the influence of outlier proteins on the global variance.
# The resulting fit2 object contains moderated t-statistics, logFC, and p-values.
# limma uses the IMPUTED liberal-filter matrix (expr_log2_imp):
#   - More proteins (incl. group-specific ones) compared to the strict matrix
#   - Fully complete (no NAs) after Gaussian left-tail imputation
#   - Follows the Mann-group dual-filter strategy (Schweizer et al. 2023)
fit <- lmFit(expr_log2_imp, design)
contrast_matrix <- makeContrasts(tumor - normal, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2, robust = ROBUST_EBAYES)

# Extract all results (number = Inf), BH-adjusted for multiple testing.
# The 'significant' flag combines FDR and fold-change thresholds.
results <- topTable(fit2, adjust = "BH", number = Inf) %>%
  tibble::rownames_to_column("ProteinID") %>%
  left_join(protein_annot_filt_de, by = c("ProteinID" = "ProteinID")) %>%
  mutate(significant = adj.P.Val < DE_FDR & abs(logFC) > DE_LOGFC)

write.csv(results, file.path(OUTDIR, "DE_tumor_vs_normal_analysis_only.csv"), row.names = FALSE)

# Select top 15 most significant UP and DOWN by adj.P.Val (logFC sign)
top15_up <- results %>%
  filter(is.finite(adj.P.Val), is.finite(logFC), logFC > 0) %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 15)

top15_down <- results %>%
  filter(is.finite(adj.P.Val), is.finite(logFC), logFC < 0) %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 15)

volcano_labels <- bind_rows(top15_up, top15_down) %>%
  mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, ProteinID))

# y-threshold for adj.p < 0.05 (or DE_FDR if you want to tie it to the parameter)
p_thr <- 0.05
y_thr <- -log10(p_thr)

print(
  ggplot(results, aes(x = logFC, y = -log10(adj.P.Val), color = significant)) +
    geom_point(alpha = 0.5, size = 1) +
    # dashed horizontal line at adjusted p < 0.05
    geom_hline(yintercept = y_thr, linetype = "dashed", linewidth = 0.6, color = "black") +
    geom_text_repel(
      data = volcano_labels,
      aes(label = Label),
      size = 3,
      color = "black",
      max.overlaps = 500
    ) +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "gray")) +
    theme_minimal() +
    labs(x = "Log2 fold change (tumor vs normal)",
         y = "-Log10 adjusted p-value",
         color = "Significant",
         title = "Volcano plot (labels: top 15 up + top 15 down by adj.P.Val)") +
    theme(legend.position = "top")
)

# ==========================================================
# ---- 6.5  Single protein expression plot ----
# ==========================================================
# Violin + jitter plot for a user-specified protein of interest.
# When multiple rows match the same SYMBOL, the one with the
# smallest adjusted p-value is selected.
PROT_OF_INTEREST <- "SF-1"

# Create a plain data.frame copy to avoid issues with Rle/S4 column types
# that limma's topTable may produce, which can cause problems with dplyr.
results_safe <- results %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  tibble::as_tibble() %>%
  mutate(
    adj.P.Val = as.numeric(adj.P.Val),
    logFC     = as.numeric(logFC),
    ProteinID = as.character(ProteinID),
    SYMBOL    = as.character(SYMBOL)
  )

prot_rows <- results_safe %>%
  filter(SYMBOL == PROT_OF_INTEREST) %>%
  pull(ProteinID) %>%
  unique()

if (length(prot_rows) == 0) {
  stop("Protein/Gene symbol '", PROT_OF_INTEREST, "' not found after filtering.")
}

# Pick best row by smallest adjusted p-value (base R avoids the slice/Rle issue entirely)
sub <- results_safe[results_safe$ProteinID %in% prot_rows, , drop = FALSE]
sub <- sub[order(sub$adj.P.Val, na.last = TRUE), , drop = FALSE]
best_row <- sub$ProteinID[1]

prot_vec <- as.numeric(expr_log2[best_row, ])
names(prot_vec) <- colnames(expr_log2)

prot_long <- tibble(
  Sample = names(prot_vec),
  Expression = prot_vec
) %>%
  left_join(pheno_a, by = c("Sample" = ".sample_id"))

print(
  ggplot(prot_long, aes(x = Group, y = Expression, color = Group)) +
    geom_violin(fill = NA, linewidth = 0.5, alpha = 0.5) +
    geom_jitter(width = 0.1, size = 2, alpha = 0.5) +
    scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, vjust = -0.5, size = 11)
    ) +
    labs(title = PROT_OF_INTEREST, x = "", y = "Expression (model scale)")
)

# ==========================================================
# ---- 6.6  GO / KEGG / Reactome enrichment (ORA) ----
# ==========================================================
# Over-representation analysis on the DE gene lists (UP and DOWN
# separately) using GO Biological Process, KEGG, and Reactome.
# Uses your limma results object `results` with columns: SYMBOL, logFC, adj.P.Val
# Choose DE cutoffs (use your parameters)
de_cut_fdr   <- DE_FDR
de_cut_logfc <- DE_LOGFC

# Build a clean table of DE results with valid SYMBOL and finite statistics.
# Split into UP (logFC > threshold) and DOWN (logFC < -threshold) gene lists
# for directional over-representation analysis.
sig_tbl <- results %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  tibble::as_tibble() %>%
  mutate(
    SYMBOL    = as.character(SYMBOL),
    ProteinID = as.character(ProteinID),
    logFC     = as.numeric(logFC),
    adj.P.Val = as.numeric(adj.P.Val)
  ) %>%
  filter(!is.na(SYMBOL) & SYMBOL != "") %>%
  filter(is.finite(logFC) & is.finite(adj.P.Val))

up_symbols <- sig_tbl %>%
  filter(adj.P.Val < de_cut_fdr, logFC >  de_cut_logfc) %>%
  pull(SYMBOL) %>%
  unique()

down_symbols <- sig_tbl %>%
  filter(adj.P.Val < de_cut_fdr, logFC < -de_cut_logfc) %>%
  pull(SYMBOL) %>%
  unique()

# Universe/background: all proteins tested in limma with valid SYMBOL
# The "universe" / background set must contain ALL tested proteins,
# not just significant ones.  Using only significant genes as the background
# would inflate enrichment p-values.
universe_symbols <- sig_tbl %>%
  pull(SYMBOL) %>%
  unique()

message("ORA input sizes: up=", length(up_symbols),
        " | down=", length(down_symbols),
        " | universe=", length(universe_symbols))

# sym2entrez()
#   Map gene SYMBOLs to ENTREZ IDs (required for KEGG / Reactome).
#   GO analyses can use SYMBOLs directly via keyType = "SYMBOL".
sym2entrez <- function(symbols) {
  if (length(symbols) == 0) return(character(0))
  m <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  unique(m$ENTREZID)
}

universe_entrez <- sym2entrez(universe_symbols)
up_entrez       <- sym2entrez(up_symbols)
down_entrez     <- sym2entrez(down_symbols)

message("Mapped ENTREZ: up=", length(up_entrez),
        " | down=", length(down_entrez),
        " | universe=", length(universe_entrez))

# Save ID mapping statistics for transparency and troubleshooting.
# A large drop from SYMBOL → ENTREZ may indicate ID format issues.
write.csv(
  data.frame(
    set = c("universe_symbols","up_symbols","down_symbols","universe_entrez","up_entrez","down_entrez"),
    n   = c(length(universe_symbols), length(up_symbols), length(down_symbols),
            length(universe_entrez), length(up_entrez), length(down_entrez))
  ),
  file.path(OUTDIR, "ORA_mapping_counts.csv"),
  row.names = FALSE
)

# run_enrichGO()
#   Wrapper for GO over-representation analysis (Biological Process
#   by default).  Returns NULL if < 5 input genes.
run_enrichGO <- function(gene_symbols, universe_symbols, ont = "BP") {
  if (length(gene_symbols) < 5) return(NULL)
  enrichGO(
    gene          = gene_symbols,
    universe      = universe_symbols,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}

go_up_bp   <- run_enrichGO(up_symbols,   universe_symbols, ont = "BP")
go_down_bp <- run_enrichGO(down_symbols, universe_symbols, ont = "BP")

# Save tables
if (!is.null(go_up_bp) && nrow(as.data.frame(go_up_bp)) > 0) {
  write.csv(as.data.frame(go_up_bp), file.path(OUTDIR, "GO_BP_UP.csv"), row.names = FALSE)
  print(dotplot(go_up_bp, showCategory = 20) + ggtitle("GO BP ORA (UP)"))
} else message("No significant GO BP enrichment for UP at current cutoffs.")

if (!is.null(go_down_bp) && nrow(as.data.frame(go_down_bp)) > 0) {
  write.csv(as.data.frame(go_down_bp), file.path(OUTDIR, "GO_BP_DOWN.csv"), row.names = FALSE)
  print(dotplot(go_down_bp, showCategory = 20) + ggtitle("GO BP ORA (DOWN)"))
} else message("No significant GO BP enrichment for DOWN at current cutoffs.")

# Optional: MF/CC (uncomment if desired)
# go_up_mf <- run_enrichGO(up_symbols, universe_symbols, ont = "MF")
# go_up_cc <- run_enrichGO(up_symbols, universe_symbols, ont = "CC")

# run_enrichKEGG()
#   Wrapper for KEGG pathway ORA (uses ENTREZ IDs).
run_enrichKEGG <- function(gene_entrez, universe_entrez) {
  if (length(gene_entrez) < 5) return(NULL)
  enrichKEGG(
    gene          = gene_entrez,
    universe      = universe_entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05
  )
}

kegg_up   <- run_enrichKEGG(up_entrez,   universe_entrez)
kegg_down <- run_enrichKEGG(down_entrez, universe_entrez)

if (!is.null(kegg_up) && nrow(as.data.frame(kegg_up)) > 0) {
  write.csv(as.data.frame(kegg_up), file.path(OUTDIR, "KEGG_UP.csv"), row.names = FALSE)
  print(dotplot(kegg_up, showCategory = 20) + ggtitle("KEGG ORA (UP)"))
} else message("No significant KEGG enrichment for UP at current cutoffs.")

if (!is.null(kegg_down) && nrow(as.data.frame(kegg_down)) > 0) {
  write.csv(as.data.frame(kegg_down), file.path(OUTDIR, "KEGG_DOWN.csv"), row.names = FALSE)
  print(dotplot(kegg_down, showCategory = 20) + ggtitle("KEGG ORA (DOWN)"))
} else message("No significant KEGG enrichment for DOWN at current cutoffs.")

# run_enrichReactome()
#   Wrapper for Reactome pathway ORA (uses ENTREZ IDs).
run_enrichReactome <- function(gene_entrez, universe_entrez) {
  if (length(gene_entrez) < 5) return(NULL)
  enrichPathway(
    gene          = gene_entrez,
    universe      = universe_entrez,
    organism      = "human",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}

reactome_up   <- run_enrichReactome(up_entrez,   universe_entrez)
reactome_down <- run_enrichReactome(down_entrez, universe_entrez)

if (!is.null(reactome_up) && nrow(as.data.frame(reactome_up)) > 0) {
  write.csv(as.data.frame(reactome_up), file.path(OUTDIR, "Reactome_UP.csv"), row.names = FALSE)
  print(dotplot(reactome_up, showCategory = 20) + ggtitle("Reactome ORA (UP)"))
  # Optional network visualization (can be heavy):
  # print(emapplot(reactome_up))
} else message("No significant Reactome enrichment for UP at current cutoffs.")

if (!is.null(reactome_down) && nrow(as.data.frame(reactome_down)) > 0) {
  write.csv(as.data.frame(reactome_down), file.path(OUTDIR, "Reactome_DOWN.csv"), row.names = FALSE)
  print(dotplot(reactome_down, showCategory = 20) + ggtitle("Reactome ORA (DOWN)"))
  # Optional:
  # print(emapplot(reactome_down))
} else message("No significant Reactome enrichment for DOWN at current cutoffs.")

# cnetplot: a network plot showing the relationship between enriched GO terms
# and the DE genes they contain.  Fold-change values colour the gene nodes.
# The named vector fc_vec maps SYMBOL → logFC for this purpose.
fc_vec <- sig_tbl$logFC
names(fc_vec) <- sig_tbl$SYMBOL
fc_vec <- fc_vec[!duplicated(names(fc_vec))]

# Example: GO BP UP cnetplot
if (!is.null(go_up_bp) && nrow(as.data.frame(go_up_bp)) > 0) {
  # showCategory smaller is usually clearer
  print(cnetplot(go_up_bp, showCategory = 5, foldChange = fc_vec) + ggtitle("GO BP UP cnetplot"))
}



# ==========================================================
# ---- 6.7  Cancer-specific pathway analysis ----
# ==========================================================
# GSEA and ORA using MSigDB Hallmark (H), oncogenic C6,
# chemical/genetic perturbation (C2:CGP), Disease Ontology (DO),
# and DisGeNET gene-disease associations.


# ---- 6.7.1  Build ranked gene list for GSEA (tumor vs normal) ----
# Use the moderated t-statistic from the tumor-vs-normal limma fit
# (fit2) for a cleaner ranking than logFC alone.

# Extract the full result table unsorted (sort.by = "none") so that
# row order matches the original expression matrix.  The moderated
# t-statistic is a better GSEA ranking metric than logFC because it
# accounts for variance — a large fold-change with high noise is
# ranked lower than a moderate fold-change with low noise.
tt_tn <- topTable(fit2, coef = 1, number = Inf, adjust = "BH", sort.by = "none") %>%
  tibble::rownames_to_column("ProteinID") %>%
  left_join(protein_annot_filt, by = "ProteinID") %>%
  mutate(
    SYMBOL = as.character(SYMBOL),
    t      = as.numeric(t)
  ) %>%
  filter(!is.na(SYMBOL) & SYMBOL != "", is.finite(t))

# GSEA requires exactly one entry per gene.  When multiple protein groups
# map to the same SYMBOL, keep the one with the largest absolute t-stat
# (most informative measurement).  The list must be sorted descending.
geneList_tn <- tt_tn$t
names(geneList_tn) <- tt_tn$SYMBOL

geneList_tn <- geneList_tn[order(abs(geneList_tn), decreasing = TRUE)]
geneList_tn <- geneList_tn[!duplicated(names(geneList_tn))]
geneList_tn <- sort(geneList_tn, decreasing = TRUE)

message("GSEA ranked list (tumor vs normal): ", length(geneList_tn), " unique SYMBOLs")

# ---- 6.7.2  MSigDB Hallmark (H) — GSEA + ORA ----
# MSigDB Hallmark gene sets (H): 50 curated sets summarising well-defined
# biological processes (e.g., "HALLMARK_E2F_TARGETS", "HALLMARK_MYC_TARGETS_V1").
# These are broadly applicable and relatively non-redundant.
h_sets  <- msigdbr(species = "Homo sapiens", category = "H")
h_t2g   <- h_sets %>% dplyr::select(gs_name, gene_symbol)

# GSEA
gsea_hallmark <- tryCatch({
  clusterProfiler::GSEA(
    geneList      = geneList_tn,
    TERM2GENE     = h_t2g,
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 500,
    eps           = 1e-10,
    verbose       = FALSE
  )
}, error = function(e) { message("GSEA Hallmark failed: ", e$message); NULL })

if (!is.null(gsea_hallmark) && nrow(as.data.frame(gsea_hallmark)) > 0) {
  write.csv(as.data.frame(gsea_hallmark),
            file.path(OUTDIR, "GSEA_Hallmark_tumor_vs_normal.csv"),
            row.names = FALSE)
  print(dotplot(gsea_hallmark, showCategory = 20, split = ".sign") +
          facet_grid(~ .sign) +
          ggtitle("GSEA MSigDB Hallmark: tumor vs normal"))
} else {
  message("No significant Hallmark GSEA results (tumor vs normal).")
}

# ORA (separate UP / DOWN for complementary view)
ora_hallmark_up <- tryCatch({
  enricher(up_symbols, TERM2GENE = h_t2g, universe = universe_symbols,
           pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
}, error = function(e) { message("ORA Hallmark UP failed: ", e$message); NULL })

ora_hallmark_down <- tryCatch({
  enricher(down_symbols, TERM2GENE = h_t2g, universe = universe_symbols,
           pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
}, error = function(e) { message("ORA Hallmark DOWN failed: ", e$message); NULL })

if (!is.null(ora_hallmark_up) && nrow(as.data.frame(ora_hallmark_up)) > 0) {
  write.csv(as.data.frame(ora_hallmark_up),
            file.path(OUTDIR, "ORA_Hallmark_UP.csv"), row.names = FALSE)
  print(dotplot(ora_hallmark_up, showCategory = 20) + ggtitle("ORA MSigDB Hallmark (UP)"))
} else message("No significant Hallmark ORA results for UP genes.")

if (!is.null(ora_hallmark_down) && nrow(as.data.frame(ora_hallmark_down)) > 0) {
  write.csv(as.data.frame(ora_hallmark_down),
            file.path(OUTDIR, "ORA_Hallmark_DOWN.csv"), row.names = FALSE)
  print(dotplot(ora_hallmark_down, showCategory = 20) + ggtitle("ORA MSigDB Hallmark (DOWN)"))
} else message("No significant Hallmark ORA results for DOWN genes.")

# ---- 6.7.3  MSigDB C6 oncogenic signatures — GSEA ----
# MSigDB C6 oncogenic signatures: gene sets derived from microarray
# experiments of oncogene/tumour-suppressor perturbations (e.g., RAS, MYC,
# TP53 pathway activation/inhibition signatures).
c6_sets <- msigdbr(species = "Homo sapiens", category = "C6")
c6_t2g  <- c6_sets %>% dplyr::select(gs_name, gene_symbol)

gsea_c6 <- tryCatch({
  clusterProfiler::GSEA(
    geneList      = geneList_tn,
    TERM2GENE     = c6_t2g,
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 500,
    eps           = 1e-10,
    verbose       = FALSE
  )
}, error = function(e) { message("GSEA C6 failed: ", e$message); NULL })

if (!is.null(gsea_c6) && nrow(as.data.frame(gsea_c6)) > 0) {
  write.csv(as.data.frame(gsea_c6),
            file.path(OUTDIR, "GSEA_C6_oncogenic_tumor_vs_normal.csv"),
            row.names = FALSE)
  print(dotplot(gsea_c6, showCategory = 20, split = ".sign") +
          facet_grid(~ .sign) +
          ggtitle("GSEA MSigDB C6 oncogenic signatures: tumor vs normal"))
} else {
  message("No significant C6 oncogenic GSEA results (tumor vs normal).")
}

# ---- 6.7.4  MSigDB C2:CGP (chemical & genetic perturbations) — GSEA ----
# Includes many cancer-derived expression signatures from specific tumour studies.
# MSigDB C2:CGP (chemical and genetic perturbations): a large collection
# (~3,400 sets) of expression signatures from published studies, including
# many cancer-specific gene sets from tumour vs normal comparisons.
c2_cgp <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP")
cgp_t2g <- c2_cgp %>% dplyr::select(gs_name, gene_symbol)

gsea_cgp <- tryCatch({
  clusterProfiler::GSEA(
    geneList      = geneList_tn,
    TERM2GENE     = cgp_t2g,
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 500,
    eps           = 1e-10,
    verbose       = FALSE
  )
}, error = function(e) { message("GSEA C2:CGP failed: ", e$message); NULL })

if (!is.null(gsea_cgp) && nrow(as.data.frame(gsea_cgp)) > 0) {
  write.csv(as.data.frame(gsea_cgp),
            file.path(OUTDIR, "GSEA_C2_CGP_tumor_vs_normal.csv"),
            row.names = FALSE)
  # Show top 25 (CGP is large, many hits expected)
  print(dotplot(gsea_cgp, showCategory = 25, split = ".sign") +
          facet_grid(~ .sign) +
          ggtitle("GSEA MSigDB C2:CGP (chemical/genetic perturbations): tumor vs normal"))
} else {
  message("No significant C2:CGP GSEA results (tumor vs normal).")
}

# ---- 6.7.5  Disease Ontology (DO) enrichment — ORA ----
# Tests whether DE genes are enriched for specific disease terms (ENTREZ IDs).
ora_do_up <- tryCatch({
  DOSE::enrichDO(
    gene          = up_entrez,
    universe      = universe_entrez,
    ont           = "DO",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}, error = function(e) { message("enrichDO UP failed: ", e$message); NULL })

ora_do_down <- tryCatch({
  DOSE::enrichDO(
    gene          = down_entrez,
    universe      = universe_entrez,
    ont           = "DO",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}, error = function(e) { message("enrichDO DOWN failed: ", e$message); NULL })

if (!is.null(ora_do_up) && nrow(as.data.frame(ora_do_up)) > 0) {
  write.csv(as.data.frame(ora_do_up),
            file.path(OUTDIR, "DO_Disease_Ontology_UP.csv"), row.names = FALSE)
  print(dotplot(ora_do_up, showCategory = 20) + ggtitle("Disease Ontology ORA (UP)"))
} else message("No significant Disease Ontology enrichment for UP genes.")

if (!is.null(ora_do_down) && nrow(as.data.frame(ora_do_down)) > 0) {
  write.csv(as.data.frame(ora_do_down),
            file.path(OUTDIR, "DO_Disease_Ontology_DOWN.csv"), row.names = FALSE)
  print(dotplot(ora_do_down, showCategory = 20) + ggtitle("Disease Ontology ORA (DOWN)"))
} else message("No significant Disease Ontology enrichment for DOWN genes.")

# ---- 6.7.6  DisGeNET (gene-disease associations) — ORA ----
ora_dgn_up <- tryCatch({
  DOSE::enrichDGN(
    gene          = up_entrez,
    universe      = universe_entrez,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}, error = function(e) { message("enrichDGN UP failed: ", e$message); NULL })

ora_dgn_down <- tryCatch({
  DOSE::enrichDGN(
    gene          = down_entrez,
    universe      = universe_entrez,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}, error = function(e) { message("enrichDGN DOWN failed: ", e$message); NULL })

if (!is.null(ora_dgn_up) && nrow(as.data.frame(ora_dgn_up)) > 0) {
  write.csv(as.data.frame(ora_dgn_up),
            file.path(OUTDIR, "DisGeNET_UP.csv"), row.names = FALSE)
  print(dotplot(ora_dgn_up, showCategory = 20) + ggtitle("DisGeNET ORA (UP)"))
} else message("No significant DisGeNET enrichment for UP genes.")

if (!is.null(ora_dgn_down) && nrow(as.data.frame(ora_dgn_down)) > 0) {
  write.csv(as.data.frame(ora_dgn_down),
            file.path(OUTDIR, "DisGeNET_DOWN.csv"), row.names = FALSE)
  print(dotplot(ora_dgn_down, showCategory = 20) + ggtitle("DisGeNET ORA (DOWN)"))
} else message("No significant DisGeNET enrichment for DOWN genes.")


# ----------------------------------------------------------
# (Optional) UniProt → Entrez mapping via biomaRt
# ----------------------------------------------------------
# If protein IDs are UniProt accessions rather than gene SYMBOLs,
# replace the sym2entrez() step with the biomaRt lookup below.
#
# suppressPackageStartupMessages({ library(biomaRt) })
# mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
# uniprot_to_entrez <- getBM(
#   attributes = c("uniprotswissprot", "entrezgene_id"),
#   filters    = "uniprotswissprot",
#   values     = your_uniprot_list,
#   mart       = mart
# )
# de_entrez <- unique(na.omit(uniprot_to_entrez$entrezgene_id))
# ----------------------------------------------------------


############################################################
##                                                        ##
##  SECTION 7 — SUPERVISED TUMOR SUBGROUP ANALYSIS        ##
##                                                        ##
############################################################

# Analyses restricted to TUMOR samples only, leveraging
# the known Diagnosis labels (ACC, ACA, ACX) for supervised
# comparisons, trend tests, and adrenal zonation inference.

# ==========================================================
# ---- 7.0  Subset to tumor samples ----
# ==========================================================
# Subset to tumor samples only for all Section 7 analyses.
# droplevels() removes the unused "normal" factor level to avoid
# empty groups in downstream model matrices and plots.
pheno_t <- pheno_a %>%
  filter(Group == "tumor") %>%
  droplevels()

tumor_ids <- pheno_t$.sample_id

# Tumor-only expression matrices:
#   expr_log2_t — log2 values (for limma and statistical tests)
#   z_t         — z-scored values (for visualisation and clustering)
# These are reused in Section 8 for unsupervised analyses.
expr_log2_t <- expr_log2[, tumor_ids, drop = FALSE]
z_t         <- z_score_normalized_data[, tumor_ids, drop = FALSE]

stopifnot(ncol(expr_log2_t) == nrow(pheno_t))
stopifnot(identical(colnames(expr_log2_t), pheno_t$.sample_id))

# ==========================================================
# ---- 7.1  Most discriminating proteins (F-test: ACC/ACA/ACX) ----
# ==========================================================
# One-way ANOVA-like moderated F-test via limma to identify
# proteins with significant expression differences among subgroups.
pheno_3 <- pheno_t %>%
  mutate(
    dx = dplyr::case_when(
      is.na(.data[[COL_DIAGNOSIS]]) | as.character(.data[[COL_DIAGNOSIS]]) == "" ~ NA_character_,
      as.character(.data[[COL_DIAGNOSIS]]) == "1" ~ "ACC",
      as.character(.data[[COL_DIAGNOSIS]]) == "2" ~ "ACA",
      as.character(.data[[COL_DIAGNOSIS]]) == "3" ~ "ACX",
      TRUE ~ as.character(.data[[COL_DIAGNOSIS]])
    ),
    Subgroup = factor(dx, levels = c("ACC","ACA","ACX"))
  ) %>%
  filter(!is.na(Subgroup)) %>%
  droplevels()

message("ACC/ACA/ACX counts:")
print(table(pheno_3$Subgroup))

expr3 <- expr_log2[, pheno_3$.sample_id, drop = FALSE]
z3    <- z_score_normalized_data[, pheno_3$.sample_id, drop = FALSE]

stopifnot(ncol(expr3) == nrow(pheno_3))
stopifnot(identical(colnames(expr3), pheno_3$.sample_id))

# Limma overall F-test (ANOVA-like)
# Cell-means model with one coefficient per subgroup (ACC, ACA, ACX).
# The moderated F-test (topTableF) tests whether ANY subgroup differs,
# analogous to a one-way ANOVA but with variance shrinkage via eBayes.
design3 <- model.matrix(~ 0 + Subgroup, data = pheno_3)
colnames(design3) <- levels(pheno_3$Subgroup)

fit3 <- lmFit(expr3, design3)
fit3 <- eBayes(fit3, robust = ROBUST_EBAYES)

# Overall test: any difference among ACC/ACA/ACX?
# topTableF extracts the omnibus F-statistic (testing H0: all group means equal).
# Proteins ranked by F-stat are the strongest overall discriminators,
# regardless of which specific pair(s) of subgroups differ.
disc_F <- topTableF(fit3, number = Inf, adjust.method = "BH") %>%
  tibble::rownames_to_column("ProteinID") %>%
  left_join(protein_annot_filt, by = "ProteinID") %>%
  mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, ProteinID))

write.csv(disc_F, file.path(OUTDIR, "TUMOR_ACC_ACA_ACX_discriminating_Ftest.csv"), row.names = FALSE)

# Show top 30 discriminators
print(disc_F %>% dplyr::select(ProteinID, SYMBOL, F, P.Value, adj.P.Val) %>% dplyr::slice_head(n = 30))

# Heatmap of top discriminating proteins
TOP_N_DISC <- 50  # change to 25/100 as you like
top_ids <- disc_F %>% filter(is.finite(adj.P.Val)) %>% slice_head(n = TOP_N_DISC) %>% pull(ProteinID)

heat_disc <- z3[top_ids, , drop = FALSE]

ann3 <- data.frame(Subgroup = pheno_3$Subgroup)
rownames(ann3) <- pheno_3$.sample_id

sub_cols <- c(ACC = "deepskyblue", ACA = "orange", ACX = "darkgreen")

lims   <- quantile(heat_disc, probs = c(0.01, 0.99), na.rm = TRUE)
breaks <- seq(lims[1], lims[2], length.out = 101)
hm_cols <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100)

pheatmap(
  mat               = heat_disc,
  scale             = "none",
  annotation_col    = ann3,
  annotation_colors = list(Subgroup = sub_cols),
  show_rownames     = TRUE,
  show_colnames     = FALSE,
  clustering_method = "ward.D2",
  main              = paste0("Top ", TOP_N_DISC, " discriminating proteins (F-test), tumor-only"),
  breaks            = breaks,
  color             = hm_cols
)

# Pairwise follow-up contrasts (ACC–ACA, ACC–ACX, ACA–ACX)
cm3 <- makeContrasts(
  ACC_vs_ACA = ACC - ACA,
  ACC_vs_ACX = ACC - ACX,
  ACA_vs_ACX = ACA - ACX,
  levels = design3
)

fit3c <- contrasts.fit(fit3, cm3)
fit3c <- eBayes(fit3c, robust = ROBUST_EBAYES)

pairwise_tables <- lapply(colnames(cm3), function(ct) {
  topTable(fit3c, coef = ct, number = Inf, adjust = "BH") %>%
    tibble::rownames_to_column("ProteinID") %>%
    left_join(protein_annot_filt, by = "ProteinID") %>%
    mutate(significant = adj.P.Val < DE_FDR & abs(logFC) > DE_LOGFC)
})
names(pairwise_tables) <- colnames(cm3)

# Save pairwise results
for (nm in names(pairwise_tables)) {
  write.csv(pairwise_tables[[nm]],
            file.path(OUTDIR, paste0("TUMOR_pairwise_", nm, ".csv")),
            row.names = FALSE)
}
    
# ==========================================================
# ---- 7.2  ACC vs ACA — Volcano plot + GSEA ----
# ==========================================================
# Volcano plot for the ACC-vs-ACA contrast, plus GSEA using
# GO Biological Process and Reactome pathway databases.

# Pull ACC vs ACA result table
res_acc_aca <- pairwise_tables[["ACC_vs_ACA"]] %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  tibble::as_tibble() %>%
  mutate(
    SYMBOL    = as.character(SYMBOL),
    ProteinID = as.character(ProteinID),
    logFC     = as.numeric(logFC),
    adj.P.Val = as.numeric(adj.P.Val)
  )

# Save for reference
write.csv(res_acc_aca, file.path(OUTDIR, "TUMOR_pairwise_ACC_vs_ACA.csv"), row.names = FALSE)

# Label 15 most significant up + 15 most significant down by adj.P.Val
top15_up_acc_aca <- res_acc_aca %>%
  filter(is.finite(adj.P.Val), is.finite(logFC), logFC > 0) %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 15)

top15_down_acc_aca <- res_acc_aca %>%
  filter(is.finite(adj.P.Val), is.finite(logFC), logFC < 0) %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 15)

volcano_labels_acc_aca <- bind_rows(top15_up_acc_aca, top15_down_acc_aca) %>%
  mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, ProteinID))

# significance flag (same logic as before)
res_acc_aca <- res_acc_aca %>%
  mutate(significant = adj.P.Val < DE_FDR & abs(logFC) > DE_LOGFC)

# dashed horizontal line at adj p < 0.05 (match your tumor/normal plot)
p_thr <- 0.05
y_thr <- -log10(p_thr)

print(
  ggplot(res_acc_aca, aes(x = logFC, y = -log10(adj.P.Val), color = significant)) +
    geom_point(alpha = 0.5, size = 1) +
    geom_hline(yintercept = y_thr, linetype = "dashed", linewidth = 0.6, color = "black") +
    geom_text_repel(
      data = volcano_labels_acc_aca,
      aes(label = Label),
      size = 3,
      color = "black",
      max.overlaps = 500
    ) +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "gray")) +
    theme_minimal() +
    labs(
      x = "Log2 fold change (ACC vs ACA)",
      y = "-Log10 adjusted p-value",
      color = "Significant",
      title = "Volcano: ACC vs ACA (tumor-only; labels = top 15 up + top 15 down by adj.P.Val)"
    ) +
    theme(legend.position = "top")
)

# For GSEA, the moderated t-statistic from the pairwise contrast is preferred
# over raw logFC because it penalises noisy measurements.  If the contrast
# object fit3c is not available, logFC is used as a fallback.
use_t <- exists("fit3c")

if (use_t) {
  tt_acc_aca <- topTable(fit3c, coef = "ACC_vs_ACA", number = Inf, adjust = "BH", sort.by = "none") %>%
    tibble::rownames_to_column("ProteinID") %>%
    left_join(protein_annot_filt, by = "ProteinID") %>%
    mutate(
      SYMBOL = as.character(SYMBOL),
      t      = as.numeric(t)
    ) %>%
    filter(!is.na(SYMBOL) & SYMBOL != "", is.finite(t))
  
  # Build SYMBOL-ranked geneList by t-stat; deduplicate SYMBOLs
  geneList_sym <- tt_acc_aca$t
  names(geneList_sym) <- tt_acc_aca$SYMBOL
  
} else {
  message("fit3c not found; building GSEA ranks from logFC (less ideal than moderated t).")
  tt_acc_aca <- res_acc_aca %>%
    filter(!is.na(SYMBOL) & SYMBOL != "", is.finite(logFC)) %>%
    mutate(stat = logFC)
  
  geneList_sym <- tt_acc_aca$stat
  names(geneList_sym) <- tt_acc_aca$SYMBOL
}

# Deduplicate: keep the entry with largest absolute statistic per SYMBOL
ord <- order(abs(geneList_sym), decreasing = TRUE)
geneList_sym <- geneList_sym[ord]
geneList_sym <- geneList_sym[!duplicated(names(geneList_sym))]

# Sort decreasing as required by gse* functions
geneList_sym <- sort(geneList_sym, decreasing = TRUE)

# ---- GO GSEA (BP) using SYMBOL ranks ----
gsea_go_bp_acc_aca <- tryCatch({
  clusterProfiler::gseGO(
    geneList     = geneList_sym,
    OrgDb        = org.Hs.eg.db,
    keyType      = "SYMBOL",
    ont          = "BP",
    pAdjustMethod= "BH",
    minGSSize    = 10,
    maxGSSize    = 500,
    eps          = 1e-10,
    verbose      = FALSE
  )
}, error = function(e) {
  message("gseGO failed: ", e$message)
  NULL
})

if (!is.null(gsea_go_bp_acc_aca) && nrow(as.data.frame(gsea_go_bp_acc_aca)) > 0) {
  write.csv(as.data.frame(gsea_go_bp_acc_aca),
            file.path(OUTDIR, "GSEA_GO_BP_ACC_vs_ACA.csv"),
            row.names = FALSE)
  print(dotplot(gsea_go_bp_acc_aca, showCategory = 20) +
          ggtitle("GSEA GO BP: ACC vs ACA (ranked)"))
} else {
  message("No GO BP GSEA results (ACC vs ACA) to plot/save.")
}

# ---- Reactome GSEA requires ENTREZ IDs ----
sym2entrez_map <- clusterProfiler::bitr(
  names(geneList_sym),
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)

# Map SYMBOL-ranked stats to ENTREZ-ranked stats
# Keep best (largest abs) if multiple SYMBOLs map to same ENTREZ
geneList_entrez <- geneList_sym[sym2entrez_map$SYMBOL]
names(geneList_entrez) <- sym2entrez_map$ENTREZID

ord2 <- order(abs(geneList_entrez), decreasing = TRUE)
geneList_entrez <- geneList_entrez[ord2]
geneList_entrez <- geneList_entrez[!duplicated(names(geneList_entrez))]
geneList_entrez <- sort(geneList_entrez, decreasing = TRUE)

gsea_reactome_acc_aca <- tryCatch({
  ReactomePA::gsePathway(
    geneList      = geneList_entrez,
    organism      = "human",
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 500,
    eps           = 1e-10,
    verbose       = FALSE
  )
}, error = function(e) {
  message("gsePathway failed: ", e$message)
  NULL
})

if (!is.null(gsea_reactome_acc_aca) && nrow(as.data.frame(gsea_reactome_acc_aca)) > 0) {
  # Make gene names readable
  gsea_reactome_acc_aca <- setReadable(gsea_reactome_acc_aca, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  
  write.csv(as.data.frame(gsea_reactome_acc_aca),
            file.path(OUTDIR, "GSEA_Reactome_ACC_vs_ACA.csv"),
            row.names = FALSE)
  
  print(dotplot(gsea_reactome_acc_aca, showCategory = 20) +
          ggtitle("GSEA Reactome: ACC vs ACA (ranked)"))
} else {
  message("No Reactome GSEA results (ACC vs ACA) to plot/save.")
}

# ==========================================================
# ---- 7.3  Trend test: ACA → ACX → ACC (ordinal limma) ----
# ==========================================================
# Fit a linear limma model with numeric ordinal coding
# (ACA = 1, ACX = 2, ACC = 3) to detect monotonic expression
# trends across the progression axis.
# Ensure only these 3 groups and in desired order
pheno_3 <- pheno_t %>%
  mutate(
    dx = dplyr::case_when(
      as.character(.data[[COL_DIAGNOSIS]]) == "1" ~ "ACC",
      as.character(.data[[COL_DIAGNOSIS]]) == "2" ~ "ACA",
      as.character(.data[[COL_DIAGNOSIS]]) == "3" ~ "ACX",
      TRUE ~ as.character(.data[[COL_DIAGNOSIS]])
    ),
    Subgroup = factor(dx, levels = c("ACA","ACX","ACC"))
  ) %>%
  filter(Subgroup %in% c("ACA","ACX","ACC")) %>%
  droplevels()

expr3 <- expr_log2[, pheno_3$.sample_id, drop = FALSE]
z3    <- z_score_normalized_data[, pheno_3$.sample_id, drop = FALSE]

# numeric order for trend
pheno_3 <- pheno_3 %>%
  mutate(Ordinal = as.numeric(Subgroup))  # ACA=1, ACX=2, ACC=3

# limma trend model: expression ~ Ordinal
# The ordinal model treats subgroup as a numeric variable (ACA=1, ACX=2, ACC=3),
# testing for a linear trend in expression along the putative malignancy axis.
# The coefficient for "Ordinal" represents the average expression change per
# step from ACA → ACX → ACC.  Positive = increasing with malignancy.
design_trend <- model.matrix(~ Ordinal, data = pheno_3)

fit_trend <- lmFit(expr3, design_trend)
fit_trend <- eBayes(fit_trend, robust = ROBUST_EBAYES)

trend_res <- topTable(fit_trend, coef = "Ordinal", number = Inf, adjust = "BH") %>%
  tibble::rownames_to_column("ProteinID") %>%
  left_join(protein_annot_filt, by = "ProteinID") %>%
  mutate(
    Direction = ifelse(logFC > 0, "Increasing (ACA→ACC)", "Decreasing (ACA→ACC)")
  )

write.csv(trend_res, file.path(OUTDIR, "TUMOR_trend_ACA_ACX_ACC_limma.csv"), row.names = FALSE)

# Show the strongest monotonic proteins (by FDR)
print(trend_res %>% dplyr::select(ProteinID, SYMBOL, logFC, t, P.Value, adj.P.Val, Direction) %>% dplyr::slice_head(n = 30))

topN <- 8
top_ids <- trend_res %>% filter(is.finite(adj.P.Val)) %>% slice_head(n = topN) %>% pull(ProteinID)

plot_df <- lapply(top_ids, function(pid) {
  tibble(
    ProteinID = pid,
    SYMBOL = trend_res$SYMBOL[match(pid, trend_res$ProteinID)],
    Sample = colnames(expr3),
    Expr = as.numeric(expr3[pid, ])
  ) %>% left_join(pheno_3, by = c("Sample" = ".sample_id"))
}) %>% bind_rows()

plot_df <- plot_df %>%
  mutate(Feature = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, ProteinID))

print(
  ggplot(plot_df, aes(x = Subgroup, y = Expr)) +
    geom_violin(fill = NA, linewidth = 0.4, alpha = 0.5) +
    geom_jitter(width = 0.12, alpha = 0.5, size = 1.2) +
    stat_summary(fun = mean, geom = "line", aes(group = 1), linewidth = 0.6) +
    stat_summary(fun = mean, geom = "point", size = 1.6) +
    theme_minimal() +
    facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
    labs(title = "Top monotonic proteins across ACA → ACX → ACC",
         x = "", y = "Expression (log2/model scale)")
)

# Pseudo-time analysis: project tumors onto PC1 of the ACC/ACA/ACX z-score
# matrix.  If PC1 captures the malignancy gradient, its values should correlate
# with the ordinal subgroup coding (Spearman correlation test below).
pca <- prcomp(t(z3), scale. = FALSE)
pheno_3$Pseudotime_PC1 <- pca$x[, 1]

print(
  ggplot(pheno_3, aes(x = Pseudotime_PC1, y = Subgroup, color = Subgroup)) +
    geom_jitter(height = 0.15, alpha = 0.7, size = 2) +
    theme_minimal() +
    labs(title = "Pseudo-time style view: PC1 ordering", x = "PC1 (pseudo-time)", y = "")
)

# Does PC1 increase with subgroup order?
# (Ordinal is 1/2/3 as above)
cor_test <- cor.test(pheno_3$Pseudotime_PC1, pheno_3$Ordinal, method = "spearman")
print(cor_test)

# ==========================================================
# ---- 7.4  Adrenal zonation inference ----
# ==========================================================
# Infer the cortical zone-of-origin for each tumour sample
# using curated marker gene panels for ZG, ZF, ZR, Medulla,
# and pan-cortical identity.  Includes ternary composition plots.
# ---- Curated zone-specific marker panels ----
# Expanded marker panels based on published zone-specific transcriptomics
# and immunohistochemistry studies (references inline).

# Zona Glomerulosa (ZG) — mineralocorticoid (aldosterone) production
# Core:  CYP11B2 (aldosterone synthase, definitive ZG marker)
# Wnt/progenitor: DAB2, SHH, WNT4, RSPO3, DACT2 (Wnt pathway, ZG enriched;
#   Vidal et al. 2016 Front Neurosci; Drelon et al. 2016)
# Signaling: AGTR1 (AT1R, angiotensin II receptor; Vinson 2016)
# Adhesion/neuronal: NRCAM, NRP1, NCAM1 (neuronal adhesion molecules, ZG-specific;
#   Ehrhart-Bornstein et al.)
# Other ZG-enriched: VSNL1 (visinin-like 1, IHC-validated ZG marker;
#   Nishimoto et al. 2015; used as ZG stain in Rege et al. 2022),
#   DACH1 (subcapsular/ZG; Altieri et al. 2024 snRNA-seq),
#   NPNT (nephronectin; ZG enriched in spatial transcriptomics)
ZG_markers <- c(
  "CYP11B2",    # aldosterone synthase — definitive ZG marker
  "DAB2",       # Wnt target, ZG-enriched
  "SHH",        # Sonic Hedgehog, ZG progenitor niche
  "NRCAM",      # neuronal cell adhesion, ZG-specific
  "NRP1",       # neuropilin-1, ZG-enriched
  "VSNL1",      # visinin-like 1, validated ZG IHC marker (Nishimoto 2015)
  "WNT4",       # Wnt ligand, ZG-enriched (Nishimoto et al. 2012 rat; Vidal 2016)
  "DACH1",      # ZG/subcapsular (Altieri et al. 2024 snRNA-seq)
  "AGTR1",      # angiotensin II type 1 receptor (ZG regulation)
  "NPNT",       # nephronectin, ZG-enriched (spatial transcriptomics)
  "NCAM1"       # neuronal adhesion, ZG regenerative cells
)

# Zona Fasciculata (ZF) — glucocorticoid (cortisol) production
# Core steroidogenic: CYP11B1 (11β-hydroxylase, last step cortisol),
#   CYP17A1 (17α-hydroxylase; shared ZF/ZR but high in ZF),
#   CYP21A2 (21-hydroxylase, cortisol pathway)
# ACTH signaling: MC2R (ACTH receptor), MRAP (MC2R accessory protein;
#   Gorrigan et al. 2011; Pihlajoki et al. 2015 Front Endocrinol)
# ZF-enriched transcripts: LEF1 (Wnt TF, most upregulated ZF vs ZR;
#   Rege et al. 2014 J Clin Endocrinol Metab),
#   NOV/CCN3 (nephroblastoma overexpressed; Rege et al. 2014),
#   PCP4 (Purkinje cell protein 4; Rege et al. 2014),
#   ATP2B3 (plasma membrane Ca-ATPase 3; Rege et al. 2014)
# Cholesterol uptake: SCARB1 (SR-B1, HDL receptor; Connelly & Williams 2003),
#   LDLR (LDL receptor, cholesterol supply for steroidogenesis)
# Electron transfer: FDXR, FDX1 (ferredoxin reductase/ferredoxin;
#   mitochondrial electron transfer for CYP enzymes)
# HSD3B2: expressed in ZG+ZF but absent in ZR — included here as it
#   distinguishes ZF from ZR (Rege et al. 2014; Bassett et al. 2004)
ZF_markers <- c(
  "CYP11B1",    # 11β-hydroxylase — definitive ZF marker
  "CYP21A2",    # 21-hydroxylase, cortisol pathway
  "CYP17A1",    # 17α-hydroxylase (shared ZF/ZR; high expression in ZF)
  "MC2R",       # ACTH receptor (Pihlajoki et al. 2015)
  "MRAP",       # MC2R accessory protein (Gorrigan et al. 2011)
  "LEF1",       # Wnt TF, most upregulated ZF transcript vs ZR (Rege et al. 2014)
  "NOV",        # CCN3/nephroblastoma overexpressed, ZF-enriched (Rege et al. 2014)
  "PCP4",       # Purkinje cell protein 4, ZF-enriched (Rege et al. 2014)
  "HSD3B2",     # 3β-HSD type 2: present in ZG+ZF, absent in ZR
  "SCARB1",     # SR-B1 HDL cholesterol receptor
  "FDX1",       # ferredoxin 1, mitochondrial electron transfer
  "LDLR"        # LDL receptor, cholesterol uptake
)

# Zona Reticularis (ZR) — adrenal androgen (DHEA/DHEAS) production
# Core androgen pathway: CYB5A (cytochrome b5, allosteric activator of
#   CYP17A1 17,20-lyase activity; expressed exclusively in ZR;
#   Auchus et al. 1998; Rege et al. 2022),
#   SULT2A1 (DHEA sulfotransferase; Endoh et al. 1996),
#   AKR1C3 (type 5 17β-HSD; Rege et al. 2014)
# Sulfation cofactor: PAPSS2 (PAPS synthase 2, required for SULT2A1 activity;
#   Noordam et al. 2009)
# ZR-enriched novel transcripts: SLC27A2/FATP2 (fatty acid transporter,
#   ZR top transcript; Rege et al. 2014),
#   TSPAN12 (tetraspanin 12, IHC-validated ZR; Rege et al. 2014),
#   FGG (fibrinogen-γ, most upregulated ZR transcript; Rege et al. 2014)
# Glutathione metabolism (lipofuscin/ZR pigmentation):
#   GSTA1 (glutathione S-transferase A1; contributes to ZR brown pigmentation
#   and Δ5 steroid metabolism; Rege et al. 2014)
ZR_markers <- c(
  "CYB5A",      # cytochrome b5 — definitive ZR marker (Auchus 1998)
  "SULT2A1",    # DHEA sulfotransferase
  "AKR1C3",     # type 5 17β-HSD
  "PAPSS2",     # PAPS synthase 2, sulfation cofactor (Noordam et al. 2009)
  "SLC27A2",    # FATP2, fatty acid transporter, ZR-enriched (Rege et al. 2014)
  "TSPAN12",    # tetraspanin 12, IHC-validated ZR (Rege et al. 2014)
  "FGG",        # fibrinogen-γ, most upregulated ZR transcript (Rege et al. 2014)
  "GSTA1",      # glutathione S-transferase A1, ZR pigmentation/metabolism
  "SRD5A1"      # 5α-reductase type 1, androgen metabolism
)

# Adrenal Medulla — catecholamine synthesis (chromaffin cells)
# Catecholamine biosynthetic enzymes: TH (tyrosine hydroxylase, rate-limiting),
#   DDC/AADC (DOPA decarboxylase), DBH (dopamine β-hydroxylase),
#   PNMT (converts norepinephrine → epinephrine)
# Secretory/neuroendocrine: CHGA, CHGB (chromogranins A & B;
#   stored/released with catecholamines),
#   SYP (synaptophysin, synaptic vesicle marker),
#   SCG2 (secretogranin II)
# Vesicular transport: SLC18A1/VMAT1 (vesicular monoamine transporter 1;
#   loads catecholamines into secretory vesicles)
MED_markers <- c(
  "TH",         # tyrosine hydroxylase — rate-limiting, definitive medulla marker
  "DBH",        # dopamine β-hydroxylase
  "PNMT",       # phenylethanolamine N-methyltransferase (epinephrine synthesis)
  "CHGA",       # chromogranin A
  "CHGB",       # chromogranin B
  "DDC",        # DOPA decarboxylase (aromatic L-amino acid decarboxylase)
  "SLC18A1",    # VMAT1, vesicular monoamine transporter 1
  "SYP",        # synaptophysin
  "SCG2"        # secretogranin II
)

# Pan-cortical markers (shared across all cortical zones)
# StAR: steroidogenic acute regulatory protein, cholesterol import to mitochondria
# CYP11A1: cholesterol side-chain cleavage enzyme, rate-limiting first step
# HSD3B2: 3β-HSD type 2 (expressed ZG + ZF; low/absent ZR)
# NR5A1/SF-1: master transcription factor for all steroidogenic cells
# NR0B1/DAX1: nuclear receptor, adrenal development (Zanaria et al. 1994)
# POR: P450 oxidoreductase, required electron donor for microsomal CYPs
#   (CYP17A1, CYP21A2) in all cortical zones
# FDXR: ferredoxin reductase, required for mitochondrial CYPs
#   (CYP11A1, CYP11B1, CYP11B2)
CORTEX_markers <- c(
  "STAR",       # steroidogenic acute regulatory protein
  "CYP11A1",    # cholesterol side-chain cleavage (P450scc)
  "HSD3B2",     # 3β-HSD type 2 (ZG + ZF; absent ZR)
  "NR5A1",      # SF-1, master steroidogenic TF
  "NR0B1",      # DAX1, adrenal development TF
  "POR",        # P450 oxidoreductase, electron donor for microsomal CYPs
  "FDXR",       # ferredoxin reductase, mitochondrial electron transfer
  "SCARB1"      # SR-B1, HDL cholesterol uptake (pan-cortical)
)


DX_COLS <- c(ACC = "deepskyblue", ACA = "orange", ACX = "darkgreen")

# ---- Tumor-only subset ----
pheno_zone <- pheno_a %>%
  dplyr::filter(Group == "tumor") %>%
  dplyr::mutate(
    Dx3 = dplyr::case_when(
      as.character(.data[[COL_DIAGNOSIS]]) == "1" ~ "ACC",
      as.character(.data[[COL_DIAGNOSIS]]) == "2" ~ "ACA",
      as.character(.data[[COL_DIAGNOSIS]]) == "3" ~ "ACX",
      TRUE ~ as.character(.data[[COL_DIAGNOSIS]])
    ),
    Dx3 = factor(Dx3, levels = c("ACA","ACX","ACC"))
  ) %>%
  droplevels()

zmat <- z_score_normalized_data[, pheno_zone$.sample_id, drop = FALSE]
stopifnot(ncol(zmat) == nrow(pheno_zone))
stopifnot(identical(colnames(zmat), pheno_zone$.sample_id))

# pick_best_row_per_symbol()
#   When multiple ProteinIDs map to the same gene SYMBOL, retain
#   the row with the highest variance across samples.
pick_best_row_per_symbol <- function(symbols, mat, annot_tbl) {
  hits <- annot_tbl %>%
    dplyr::mutate(SYMBOL = as.character(SYMBOL)) %>%
    dplyr::filter(SYMBOL %in% symbols) %>%
    dplyr::filter(ProteinID %in% rownames(mat))
  if (nrow(hits) == 0) return(setNames(character(0), character(0)))
  
  rows <- unique(hits$ProteinID)
  v <- apply(mat[rows, , drop = FALSE], 1, var, na.rm = TRUE)
  
  best <- hits %>%
    dplyr::mutate(rowVar = v[ProteinID]) %>%
    dplyr::group_by(SYMBOL) %>%
    dplyr::slice_max(rowVar, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  
  out <- best$ProteinID
  names(out) <- best$SYMBOL
  out
}

# score_markers()
#   Compute a per-sample zone score as the mean z-score of the
#   best-matching rows for a set of marker genes.  Returns NA
#   if fewer than min_k markers are detected.
score_markers <- function(markers, mat, annot_tbl, min_k = 2) {
  sel <- pick_best_row_per_symbol(markers, mat, annot_tbl)
  if (length(sel) < min_k) return(rep(NA_real_, ncol(mat)))
  colMeans(mat[sel, , drop = FALSE], na.rm = TRUE)
}

# ---- Softmax helpers ----
# Convert raw zone scores to proportions via softmax transformation.
softmax <- function(x) {
  x <- as.numeric(x)
  if (all(!is.finite(x))) return(rep(NA_real_, length(x)))
  ex <- exp(x - max(x, na.rm = TRUE))
  ex / sum(ex, na.rm = TRUE)
}

# NA-tolerant variant: missing zone scores are pushed very low so
# they receive ~0 proportion rather than dropping the sample.
softmax_safe <- function(x) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  if (!any(ok)) return(c(NA_real_, NA_real_, NA_real_))
  low <- min(x[ok], na.rm = TRUE) - 10
  x[!ok] <- low
  ex <- exp(x - max(x))
  ex / sum(ex)
}

# Marker detection summary (helps debug missing CYPs)
sel_ZG_dbg <- pick_best_row_per_symbol(ZG_markers, zmat, protein_annot_filt)
sel_ZF_dbg <- pick_best_row_per_symbol(ZF_markers, zmat, protein_annot_filt)
sel_ZR_dbg <- pick_best_row_per_symbol(ZR_markers, zmat, protein_annot_filt)

message("Detected (usable) markers per zone (best row per SYMBOL):")
message("ZG: ", length(sel_ZG_dbg), " -> ", paste(names(sel_ZG_dbg), collapse = ", "))
message("ZF: ", length(sel_ZF_dbg), " -> ", paste(names(sel_ZF_dbg), collapse = ", "))
message("ZR: ", length(sel_ZR_dbg), " -> ", paste(names(sel_ZR_dbg), collapse = ", "))

# Cortex vs Medulla distribution plot
cortex_score  <- score_markers(CORTEX_markers, zmat, protein_annot_filt, min_k = 2)
medulla_score <- score_markers(MED_markers,    zmat, protein_annot_filt, min_k = 2)

cm_df <- tibble::tibble(
  Sample  = colnames(zmat),
  Cortex  = as.numeric(cortex_score),
  Medulla = as.numeric(medulla_score)
) %>%
  dplyr::left_join(pheno_zone, by = c("Sample" = ".sample_id"))

print(
  ggplot2::ggplot(cm_df, ggplot2::aes(x = Cortex, y = Medulla, color = Dx3)) +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggplot2::scale_color_manual(values = DX_COLS, drop = FALSE, na.value = "grey60") +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Cortex vs Medulla marker scores (tumor-only)",
      x = "Cortex score (mean z)",
      y = "Medulla score (mean z)",
      color = NULL
    )
)

# ZG / ZF / ZR score distribution plots
ZG_score <- score_markers(ZG_markers, zmat, protein_annot_filt, min_k = 2)
ZF_score <- score_markers(ZF_markers, zmat, protein_annot_filt, min_k = 2)
ZR_score <- score_markers(ZR_markers, zmat, protein_annot_filt, min_k = 2)

zone_df <- tibble::tibble(
  Sample = colnames(zmat),
  ZG = as.numeric(ZG_score),
  ZF = as.numeric(ZF_score),
  ZR = as.numeric(ZR_score)
) %>%
  dplyr::left_join(pheno_zone, by = c("Sample" = ".sample_id"))

print(
  ggplot2::ggplot(zone_df, ggplot2::aes(x = ZF, y = ZR, color = Dx3)) +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggplot2::scale_color_manual(values = DX_COLS, drop = FALSE, na.value = "grey60") +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "ZF vs ZR marker scores (tumor-only)",
                  x = "ZF score (mean z)", y = "ZR score (mean z)", color = NULL)
)

print(
  ggplot2::ggplot(zone_df, ggplot2::aes(x = ZF, y = ZG, color = Dx3)) +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggplot2::scale_color_manual(values = DX_COLS, drop = FALSE, na.value = "grey60") +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "ZF vs ZG marker scores (tumor-only)",
                  x = "ZF score (mean z)", y = "ZG score (mean z)", color = NULL)
)

# Heatmap (ZG/ZF/ZR blocks only) + diagnosis annotation
sel_ZG <- pick_best_row_per_symbol(ZG_markers, zmat, protein_annot_filt)
sel_ZF <- pick_best_row_per_symbol(ZF_markers, zmat, protein_annot_filt)
sel_ZR <- pick_best_row_per_symbol(ZR_markers, zmat, protein_annot_filt)

sel_all <- c(sel_ZG, sel_ZF, sel_ZR)

if (length(sel_all) == 0) {
  message("No zone markers found in matrix; skipping heatmap.")
} else {
  
  marker_mat <- zmat[sel_all, , drop = FALSE]
  rownames(marker_mat) <- names(sel_all)  # show SYMBOLs
  
  ann_row <- data.frame(
    Zone = factor(
      c(rep("ZG", length(sel_ZG)), rep("ZF", length(sel_ZF)), rep("ZR", length(sel_ZR))),
      levels = c("ZG", "ZF", "ZR")
    )
  )
  rownames(ann_row) <- rownames(marker_mat)
  
  ann_col <- data.frame(Diagnosis = pheno_zone$Dx3)
  rownames(ann_col) <- pheno_zone$.sample_id
  
  pheatmap::pheatmap(
    marker_mat,
    scale = "none",
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    annotation_row = ann_row,
    annotation_col = ann_col,
    annotation_colors = list(
      Diagnosis = DX_COLS,
      Zone = c(ZG = "grey30", ZF = "grey60", ZR = "grey80")
    ),
    show_colnames = FALSE,
    main = "Zone marker panel heatmap (ZG / ZF / ZR blocks; tumor-only)"
  )
}

# Sample-wise zone composition (ZG/ZF/ZR) + ternary plot
# 1) Determine which markers are actually usable in THIS dataset (1 ProteinID per SYMBOL)
sel_ZG_comp <- pick_best_row_per_symbol(ZG_markers, zmat, protein_annot_filt)
sel_ZF_comp <- pick_best_row_per_symbol(ZF_markers, zmat, protein_annot_filt)
sel_ZR_comp <- pick_best_row_per_symbol(ZR_markers, zmat, protein_annot_filt)

message("Usable markers found (best row per SYMBOL):")
message("ZG (", length(sel_ZG_comp), "): ", if (length(sel_ZG_comp)) paste(names(sel_ZG_comp), collapse = ", ") else "NONE")
message("ZF (", length(sel_ZF_comp), "): ", if (length(sel_ZF_comp)) paste(names(sel_ZF_comp), collapse = ", ") else "NONE")
message("ZR (", length(sel_ZR_comp), "): ", if (length(sel_ZR_comp)) paste(names(sel_ZR_comp), collapse = ", ") else "NONE")

# 2) Score each zone from the rows that exist (if none, score = NA)
# score_from_selected_rows()
#   Compute per-sample mean from pre-selected matrix rows.
score_from_selected_rows <- function(sel_named_rows, mat) {
  if (length(sel_named_rows) == 0) return(rep(NA_real_, ncol(mat)))
  colMeans(mat[sel_named_rows, , drop = FALSE], na.rm = TRUE)
}

ZG_sc <- score_from_selected_rows(sel_ZG_comp, zmat)
ZF_sc <- score_from_selected_rows(sel_ZF_comp, zmat)
ZR_sc <- score_from_selected_rows(sel_ZR_comp, zmat)

zone_comp_df <- tibble::tibble(
  Sample = colnames(zmat),
  ZG = as.numeric(ZG_sc),
  ZF = as.numeric(ZF_sc),
  ZR = as.numeric(ZR_sc)
) %>%
  dplyr::left_join(pheno_zone, by = c("Sample" = ".sample_id"))

# Always save raw scores (helps debugging)
write.csv(zone_comp_df, file.path(OUTDIR, "Tumor_zone_scores_raw_ZG_ZF_ZR.csv"), row.names = FALSE)

# 3) If any zone has 0 detected markers, composition/ternary are not meaningful
if (length(sel_ZG_comp) < 1 || length(sel_ZF_comp) < 1 || length(sel_ZR_comp) < 1) {
  
  message("WARNING: Cannot compute 3-zone composition/ternary: at least one zone has 0 detected markers.")
  message("-> Add/replace markers for the missing zone(s), or use only pairwise score plots (already above).")
  
} else {
  
  # 4) Compute proportions (softmax) per sample (NA-tolerant)
  zone_comp_df <- zone_comp_df %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      # NA-tolerant: if any are non-finite, push them very low so they get ~0 proportion
      low = min(c(ZG, ZF, ZR)[is.finite(c(ZG, ZF, ZR))], na.rm = TRUE) - 10,
      ZG2 = ifelse(is.finite(ZG), ZG, low),
      ZF2 = ifelse(is.finite(ZF), ZF, low),
      ZR2 = ifelse(is.finite(ZR), ZR, low),
      
      m = max(c(ZG2, ZF2, ZR2)),
      eZG = exp(ZG2 - m),
      eZF = exp(ZF2 - m),
      eZR = exp(ZR2 - m),
      den = eZG + eZF + eZR,
      
      pZG = eZG / den,
      pZF = eZF / den,
      pZR = eZR / den
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(Sample, Dx3, pZG, pZF, pZR)
  
  # Sanity check: proportions sum to ~1
  message("Composition sum summary (should be ~1):")
  print(summary(zone_comp_df$pZG + zone_comp_df$pZF + zone_comp_df$pZR))
  
  # Save proportions
  write.csv(zone_comp_df, file.path(OUTDIR, "Tumor_zone_composition_ZG_ZF_ZR.csv"), row.names = FALSE)
  
  # 5) Build diagnosis-index labels (ACA_01 etc.) in sorted order
  sample_levels <- zone_comp_df %>%
    dplyr::arrange(dplyr::desc(pZF)) %>%   # order by ZF fraction (change to pZR/pZG if desired)
    dplyr::pull(Sample)
  
  label_df <- zone_comp_df %>%
    dplyr::mutate(Sample = factor(Sample, levels = sample_levels)) %>%
    dplyr::arrange(Sample) %>%
    dplyr::group_by(Dx3) %>%
    dplyr::mutate(idx = dplyr::row_number()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(Dx_label = paste0(as.character(Dx3), "_", sprintf("%02d", idx))) %>%
    dplyr::select(Sample, Dx_label) %>%
    dplyr::distinct()
  
  label_map_dx <- setNames(label_df$Dx_label, as.character(label_df$Sample))
  
  # 6) Sample-wise stacked composition plot
  zone_comp_long <- zone_comp_df %>%
    tidyr::pivot_longer(cols = c(pZG, pZF, pZR), names_to = "Zone", values_to = "Prop") %>%
    dplyr::mutate(Zone = dplyr::recode(Zone, pZG = "ZG", pZF = "ZF", pZR = "ZR"))
  
  print(
    ggplot2::ggplot(zone_comp_long,
                    ggplot2::aes(x = factor(Sample, levels = sample_levels), y = Prop, fill = Zone)) +
      ggplot2::geom_col(width = 0.9) +
      ggplot2::coord_flip() +
      ggplot2::theme_minimal() +
      ggplot2::scale_x_discrete(labels = label_map_dx) +
      ggplot2::labs(
        title = "Sample-wise zone composition (ZG / ZF / ZR)",
        x = "", y = "Proportion"
      ) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  )
  
  # 7) Ternary plot (requires ggtern)
  suppressPackageStartupMessages(library(ggtern))
  
  tern_df <- zone_comp_df %>% dplyr::filter(!is.na(Dx3))
  message("Ternary points (Dx3 not NA): ", nrow(tern_df))
  print(table(tern_df$Dx3, useNA = "ifany"))
  
  if (nrow(tern_df) > 0) {
    print(
      ggtern::ggtern(tern_df, ggplot2::aes(x = pZG, y = pZF, z = pZR, color = Dx3)) +
        ggplot2::geom_point(size = 2, alpha = 0.85) +
        ggplot2::scale_color_manual(values = DX_COLS, drop = FALSE, na.value = "grey60") +
        ggplot2::theme_minimal() +
        ggplot2::labs(
          title = "Ternary plot: ZG / ZF / ZR composition (tumor-only)",
          color = NULL
        )
    )
  } else {
    message("No ternary plot: Dx3 is missing for all samples used here.")
  }
}



############################################################
##                                                        ##
##  SECTION 8 — UNSUPERVISED TUMOR SUBGROUP DISCOVERY     ##
##                                                        ##
############################################################
#
# Strategy overview:
#   8.1  Prepare clustering input (all proteins, tumor-only)
#   8.2  Consensus clustering (ConsensusClusterPlus, k = 2..6)
#   8.3  NMF rank survey as independent validation (k = 2..6)
#   8.4  Assign clusters at chosen k + silhouette analysis
#   8.5  UMAP & PCA visualisation of clusters
#   8.6  Cluster heatmap with clinical annotation
#   8.7  Cluster-defining proteins via limma (one-vs-rest)
#   8.8  Clinical association tests (Dx, stage, Ki67, etc.)
#   8.9  Survival analysis (OS)
#   8.10 Pathway enrichment per cluster (cancer-specific)
#   8.11 Single protein plots across clusters
#   8.12 Adrenal zonation by proteome cluster
#   8.13 Minimal IHC marker panel selection
#

message("\n======== Section 8: Unsupervised tumor subgroup discovery ========\n")

# ==========================================================
# ---- 8.0  Reuse tumor-only objects from Section 7 ----
# ==========================================================
# Available: pheno_t, tumor_ids, expr_log2_t, z_t, protein_annot_filt
stopifnot(ncol(expr_log2_t) == nrow(pheno_t))
stopifnot(identical(colnames(expr_log2_t), pheno_t$.sample_id))

# Recode Diagnosis for annotation (same logic as Section 7)
pheno_t <- pheno_t %>%
  mutate(
    Dx3 = dplyr::case_when(
      is.na(.data[[COL_DIAGNOSIS]]) | as.character(.data[[COL_DIAGNOSIS]]) == "" ~ NA_character_,
      as.character(.data[[COL_DIAGNOSIS]]) == "1" ~ "ACC",
      as.character(.data[[COL_DIAGNOSIS]]) == "2" ~ "ACA",
      as.character(.data[[COL_DIAGNOSIS]]) == "3" ~ "ACX",
      as.character(.data[[COL_DIAGNOSIS]]) == "4" ~ "Other",
      TRUE ~ as.character(.data[[COL_DIAGNOSIS]])
    ),
    Dx3 = factor(Dx3, levels = c("ACA", "ACX", "ACC", "Other"))
  )

message("Tumor Dx3 distribution:")
print(table(pheno_t$Dx3, useNA = "ifany"))

# ==========================================================
# ---- 8.1  Prepare clustering input ----
# ==========================================================
# Clustering runs on ALL proteins (tumor-only z-score matrix).
# This preserves the full biological signal — no risk of dropping
# moderately variable but biologically important proteins.
# Feature selection (MAD top N) is used only for heatmap display later.

# Use the FULL z-score matrix (all retained proteins) for clustering.
# Unlike heatmaps, where feature selection (MAD top N) aids readability,
# clustering benefits from the complete feature space to capture subtle
# but consistent expression patterns across all proteins.
z_clust <- z_t  # full protein × sample matrix

message("Clustering input: ", nrow(z_clust), " proteins × ",
        ncol(z_clust), " tumor samples (full proteome)")

# NMF requires non-negative input.  Shift the z-score matrix so that
# the global minimum becomes zero.  This preserves relative distances
# between samples while satisfying the non-negativity constraint.
z_clust_nn <- z_clust - min(z_clust, na.rm = TRUE)
z_clust_nn[is.na(z_clust_nn)] <- 0  # NMF cannot handle NA

# MAD-based feature set reserved for heatmap visualization only
N_TOP_FEATURES_HEATMAP <- 500
mads <- apply(z_t, 1, mad, na.rm = TRUE)
mads <- mads[is.finite(mads)]
top_features_hm <- names(sort(mads, decreasing = TRUE))[1:min(N_TOP_FEATURES_HEATMAP, length(mads))]
message("Top MAD features reserved for heatmap display: ", length(top_features_hm))

# ==========================================================
# ---- 8.2  Consensus clustering (CCP, k = 2..6) ----
# ==========================================================

message("\n---- 8.2 Consensus clustering (k = 2..6) ----")

# Create dedicated output directory for CCP results (it generates many PNGs)
CCP_DIR <- file.path(OUTDIR, "ConsensusClusterPlus")
dir.create(CCP_DIR, showWarnings = FALSE, recursive = TRUE)

set.seed(42)
# ConsensusClusterPlus runs repeated sub-sampling (80% of samples per iteration)
# and hierarchical clustering, then builds a consensus matrix that captures
# how frequently each pair of samples co-clusters.  A stable clustering produces
# a consensus matrix with entries close to 0 or 1 (crisp block structure).
#   reps = 1000    — number of sub-sampling iterations (≥500 recommended)
#   pItem = 0.8    — fraction of samples drawn per iteration
#   pFeature = 1   — use all features (no feature sub-sampling)
#   clusterAlg/Linkage — Ward's D2 on Euclidean distances
ccp_results <- ConsensusClusterPlus(
  d             = as.matrix(z_clust),
  maxK          = 6,
  reps          = 1000,
  pItem         = 0.8,
  pFeature      = 1,
  clusterAlg    = "hc",
  innerLinkage  = "ward.D2",
  finalLinkage  = "ward.D2",
  distance      = "euclidean",
  seed          = 42,
  plot          = "pdf",
  title         = CCP_DIR
)

# Item-consensus and cluster-consensus (ICL) summaries help evaluate
# cluster quality: high cluster-consensus (> 0.8) indicates stable assignments.
ccp_icl <- calcICL(ccp_results, title = CCP_DIR, plot = "pdf")

message("Consensus clustering complete. Results saved to: ", CCP_DIR)

# Programmatic delta-area analysis: the CDF (cumulative distribution function)
# of consensus matrix entries should become increasingly step-like as k increases.
# The "elbow" in the relative change of area under the CDF indicates the k
# beyond which additional clusters do not meaningfully improve consensus.
cdf_areas <- sapply(2:6, function(k) {
  cm <- ccp_results[[k]]$consensusMatrix
  vals <- cm[lower.tri(cm)]
  # Area under CDF approximation
  h <- hist(vals, breaks = seq(0, 1, 0.01), plot = FALSE)
  sum(h$counts * diff(h$breaks[1:2]))
})
names(cdf_areas) <- paste0("k=", 2:6)

delta_area <- c(NA, diff(cdf_areas) / cdf_areas[-length(cdf_areas)])
names(delta_area) <- paste0("k=", 2:6)

message("CDF area by k:")
print(round(cdf_areas, 2))
message("Relative change in CDF area (delta):")
print(round(delta_area, 4))

# ==========================================================
# ---- 8.3  NMF rank survey (k = 2..6) ----
# ==========================================================

message("\n---- 8.3 NMF rank survey (k = 2..6) ----")

set.seed(42)
# NMF decomposes the (non-negative) expression matrix into k basis vectors
# (metagenes) and a coefficient matrix (sample loadings).  The cophenetic
# correlation measures how well the factorisation preserves sample distances
# — a sharp drop in cophenetic correlation suggests over-splitting.
#   nrun = 30 per rank: adequate for a survey; increase to 50–100 for publication.
nmf_survey <- nmf(
  x      = as.matrix(z_clust_nn),
  rank   = 2:6,
  nrun   = 30,          # 30 runs per rank; increase for publication (50–100)
  method = "brunet",
  seed   = 42,
  .opt   = "vP"         # verbose + parallel if available
)

# Save summary metrics
nmf_measures <- summary(nmf_survey)
write.csv(as.data.frame(nmf_measures),
          file.path(OUTDIR, "NMF_rank_survey_metrics.csv"),
          row.names = FALSE)

# Plot cophenetic, dispersion, silhouette, etc.
pdf(file.path(OUTDIR, "NMF_rank_survey_plots.pdf"), width = 10, height = 6)
print(plot(nmf_survey))
dev.off()
message("NMF rank survey complete.")

# Cophenetic correlation is the main criterion:
# look for the k before it drops sharply
coph <- nmf_measures$cophenetic
names(coph) <- paste0("k=", 2:6)
message("NMF cophenetic correlation by rank:")
print(round(coph, 4))

# ==========================================================
# ---- 8.4  Assign clusters at chosen k + silhouette ----
# ==========================================================

# ---- Choose k (manual override or heuristic) ----
# You should inspect the CCP and NMF outputs to make a final decision.
# Here we provide a heuristic: pick the k with the best combined evidence.
# For an automated default, we use k where CCP delta area is smallest
# (most stable gain) AND NMF cophenetic is still high.
# MANUAL OVERRIDE: set CHOSEN_K below to your preferred value after review.

# CHOSEN_K: the number of clusters for all downstream analyses.
# Set to NULL for automatic selection based on CCP + NMF heuristics,
# or set manually after inspecting the CCP delta-area and NMF cophenetic plots.
CHOSEN_K <- 4  # set to e.g. 3 to override auto-selection

if (is.null(CHOSEN_K)) {
  # Heuristic: pick k with highest cophenetic that is also ≥ 0.9
  # (or the first k with stable CCP delta)
  good_coph <- which(coph >= 0.9)
  if (length(good_coph) > 0) {
    CHOSEN_K <- max(as.numeric(sub("k=", "", names(good_coph))))
  } else {
    CHOSEN_K <- which.max(coph) + 1  # +1 because k starts at 2
  }
  message("Auto-selected k = ", CHOSEN_K,
          " (inspect CCP/NMF outputs and override CHOSEN_K if needed)")
} else {
  message("Using manually set k = ", CHOSEN_K)
}

# Extract consensus cluster assignments
# Extract consensus cluster labels.  Each sample is assigned to the cluster
# it was most frequently grouped with across the 1000 CCP iterations.
cluster_assignments <- ccp_results[[CHOSEN_K]]$consensusClass
stopifnot(length(cluster_assignments) == ncol(z_clust))

pheno_t$Cluster_CCP <- factor(
  paste0("C", cluster_assignments[pheno_t$.sample_id]),
  levels = paste0("C", sort(unique(cluster_assignments)))
)

message("Consensus cluster assignments (k = ", CHOSEN_K, "):")
print(table(pheno_t$Cluster_CCP, useNA = "ifany"))

# Cross-tabulation with diagnosis
message("Cluster × Diagnosis:")
print(table(Cluster = pheno_t$Cluster_CCP, Diagnosis = pheno_t$Dx3, useNA = "ifany"))

# Silhouette analysis
# Silhouette analysis on consensus-based distances (1 − consensus proportion).
# The silhouette width measures how well each sample fits its assigned cluster
# compared to the next-best cluster.  Mean width > 0.5 indicates reasonable structure.
consensus_mat <- ccp_results[[CHOSEN_K]]$consensusMatrix
consensus_dist <- as.dist(1 - consensus_mat)

sil <- silhouette(cluster_assignments, consensus_dist)

pdf(file.path(OUTDIR, paste0("Silhouette_k", CHOSEN_K, ".pdf")), width = 8, height = 6)
plot(sil, col = RColorBrewer::brewer.pal(CHOSEN_K, "Set2")[cluster_assignments],
     main = paste0("Silhouette plot (k = ", CHOSEN_K, ", consensus distance)"),
     border = NA)
dev.off()

sil_summary <- summary(sil)
message("Mean silhouette width: ", round(sil_summary$avg.width, 3))
message("Per-cluster silhouette widths:")
print(round(sil_summary$clus.avg.widths, 3))

# Save silhouette data
sil_df <- data.frame(
  Sample  = pheno_t$.sample_id,
  Cluster = pheno_t$Cluster_CCP,
  SilWidth = sil[, "sil_width"]
)
write.csv(sil_df, file.path(OUTDIR, paste0("Silhouette_data_k", CHOSEN_K, ".csv")),
          row.names = FALSE)

# Colour palettes (used across Sections 8.5–8.13)
cluster_pal <- RColorBrewer::brewer.pal(max(3, CHOSEN_K), "Set2")[1:CHOSEN_K]
names(cluster_pal) <- levels(pheno_t$Cluster_CCP)

dx_pal <- c(ACC = "deepskyblue", ACA = "orange", ACX = "darkgreen")

# ==========================================================
# ---- 8.5  UMAP & PCA visualisation of clusters ----
# ==========================================================

message("\n---- 8.5 UMAP & PCA colored by cluster ----")

# UMAP on FULL tumor proteome (same data used for clustering)
set.seed(42)
umap_clust <- umap(t(z_clust))
umap_clust_df <- as.data.frame(umap_clust$layout)
colnames(umap_clust_df) <- c("UMAP1", "UMAP2")

umap_clust_df <- umap_clust_df %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
            by = c("Sample" = ".sample_id"))

# ---- 8.5a  UMAP coloured by Cluster ----
print(
  ggplot(umap_clust_df, aes(x = UMAP1, y = UMAP2, color = Cluster_CCP)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = cluster_pal) +
    theme_minimal() +
    labs(x = "UMAP1", y = "UMAP2", color = "Proteome\nCluster",
         title = paste0("UMAP — proteome clusters (k = ", CHOSEN_K,
                        ", all ", nrow(z_clust), " proteins)")) +
    theme(legend.position = "right",
          plot.title = element_text(size = 12))
)

# ---- 8.5b  UMAP coloured by Diagnosis ----
print(
  ggplot(umap_clust_df, aes(x = UMAP1, y = UMAP2, color = Dx3)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = dx_pal, drop = FALSE, na.value = "grey60") +
    theme_minimal() +
    labs(x = "UMAP1", y = "UMAP2", color = "Diagnosis",
         title = paste0("UMAP — diagnosis labels (same embedding, all ",
                        nrow(z_clust), " proteins)")) +
    theme(legend.position = "right",
          plot.title = element_text(size = 12))
)

# ---- 8.5c  UMAP overlay (cluster colour + diagnosis shape) ----
print(
  ggplot(umap_clust_df, aes(x = UMAP1, y = UMAP2,
                            color = Cluster_CCP, shape = Dx3)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = cluster_pal) +
    scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                       na.value = 4) +
    theme_minimal() +
    labs(x = "UMAP1", y = "UMAP2",
         color = "Proteome\nCluster", shape = "Diagnosis",
         title = paste0("UMAP — cluster + diagnosis overlay (k = ", CHOSEN_K, ")")) +
    theme(legend.position = "right",
          plot.title = element_text(size = 12))
)

# ---- 8.5d  PCA coloured by Cluster ----
pca_clust <- prcomp(t(z_clust), scale. = FALSE)
pca_ve <- round(100 * summary(pca_clust)$importance[2, 1:2], 1)

pca_clust_df <- as.data.frame(pca_clust$x) %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
            by = c("Sample" = ".sample_id"))

print(
  ggplot(pca_clust_df, aes(x = PC1, y = PC2,
                           color = Cluster_CCP, shape = Dx3)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = cluster_pal) +
    scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                       na.value = 4) +
    theme_minimal() +
    labs(x = paste0("PC1 (", pca_ve[1], "%)"),
         y = paste0("PC2 (", pca_ve[2], "%)"),
         color = "Proteome\nCluster", shape = "Diagnosis",
         title = paste0("PCA — cluster + diagnosis (k = ", CHOSEN_K,
                        ", all ", nrow(z_clust), " proteins)")) +
    theme(legend.position = "right",
          plot.title = element_text(size = 12))
)

# Save UMAP coordinates with cluster + diagnosis for external use
umap_export <- umap_clust_df %>%
  dplyr::select(Sample, UMAP1, UMAP2, Cluster_CCP, Dx3)
write.csv(umap_export,
          file.path(OUTDIR, paste0("UMAP_coordinates_k", CHOSEN_K, ".csv")),
          row.names = FALSE)


# ==========================================================
# ---- 8.6  Cluster heatmap with clinical annotation ----
# ==========================================================

message("\n---- 8.6 Cluster heatmap ----")

# Build annotation data frame (Cluster + Diagnosis only)
ann_clust <- data.frame(
  Cluster   = pheno_t$Cluster_CCP,
  Diagnosis = pheno_t$Dx3,
  row.names = pheno_t$.sample_id
)

# Color palettes (cluster_pal and dx_pal already defined in 8.4)
ann_clust_colors <- list(
  Cluster   = cluster_pal,
  Diagnosis = dx_pal[levels(ann_clust$Diagnosis)[levels(ann_clust$Diagnosis) %in% names(dx_pal)]]
)

# Heatmap: use top MAD features for display (full proteome too large to show)
z_hm <- z_t[top_features_hm, , drop = FALSE]

lims   <- quantile(z_hm, probs = c(0.01, 0.99), na.rm = TRUE)
breaks <- seq(lims[1], lims[2], length.out = 101)
hm_cols <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100)

pheatmap(
  mat               = z_hm,
  scale             = "none",
  annotation_col    = ann_clust,
  annotation_colors = ann_clust_colors,
  show_rownames     = FALSE,
  show_colnames     = FALSE,
  clustering_method  = "ward.D2",
  clustering_distance_cols = consensus_dist,
  main              = paste0("Cluster heatmap (top ", length(top_features_hm),
                             " MAD proteins for display; clusters from all ",
                             nrow(z_clust), " proteins, k = ", CHOSEN_K, ")"),
  breaks            = breaks,
  color             = hm_cols
)


# ==========================================================
# ---- 8.7  Cluster-defining proteins (limma one-vs-rest) ----
# ==========================================================

message("\n---- 8.7 Cluster-defining proteins (limma) ----")

# Identify cluster-defining (marker) proteins using one-vs-rest limma contrasts.
# For each cluster Ci, the contrast is: Ci − mean(all other clusters).
# Proteins with large positive logFC are "markers" (highly expressed in that cluster).
design_clust <- model.matrix(~ 0 + Cluster_CCP, data = pheno_t)
colnames(design_clust) <- levels(pheno_t$Cluster_CCP)

fit_clust <- lmFit(expr_log2_t, design_clust)
fit_clust <- eBayes(fit_clust, robust = ROBUST_EBAYES)

# Construct contrast strings programmatically: e.g., "C1 - (C2 + C3 + C4)/3".
# This ensures the contrast works for any k without manual formula editing.
cluster_levels <- levels(pheno_t$Cluster_CCP)
contrast_strings <- sapply(cluster_levels, function(cl) {
  others <- setdiff(cluster_levels, cl)
  paste0(cl, " - (", paste(others, collapse = " + "), ")/", length(others))
})
names(contrast_strings) <- paste0(cluster_levels, "_vs_rest")

cm_clust <- makeContrasts(contrasts = contrast_strings, levels = design_clust)

fit_clust2 <- contrasts.fit(fit_clust, cm_clust)
fit_clust2 <- eBayes(fit_clust2, robust = ROBUST_EBAYES)

# Extract results for each cluster
cluster_marker_tables <- list()
for (i in seq_along(cluster_levels)) {
  cl <- cluster_levels[i]
  coef_name <- paste0(cl, "_vs_rest")
  
  tt <- topTable(fit_clust2, coef = i, number = Inf, adjust = "BH") %>%
    tibble::rownames_to_column("ProteinID") %>%
    left_join(protein_annot_filt, by = "ProteinID") %>%
    mutate(Cluster = cl)
  
  cluster_marker_tables[[cl]] <- tt
  
  write.csv(tt,
            file.path(OUTDIR, paste0("Cluster_markers_", cl, "_vs_rest.csv")),
            row.names = FALSE)
  
  n_sig <- sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.5, na.rm = TRUE)
  message(cl, " vs rest: ", n_sig, " significant markers (FDR<0.05, |logFC|>0.5)")
}

# Combined marker table
all_cluster_markers <- bind_rows(cluster_marker_tables)
write.csv(all_cluster_markers,
          file.path(OUTDIR, "Cluster_markers_all_combined.csv"),
          row.names = FALSE)

# ---- Heatmap of top N markers per cluster ----
TOP_MARKERS_PER_CLUSTER <- 20

top_marker_ids <- lapply(cluster_marker_tables, function(tt) {
  tt %>%
    filter(is.finite(adj.P.Val), adj.P.Val < 0.05) %>%
    arrange(desc(abs(logFC))) %>%
    slice_head(n = TOP_MARKERS_PER_CLUSTER) %>%
    pull(ProteinID)
})

# Build a lookup: for each protein, record which cluster(s) claimed it and
# the absolute logFC. Assign each protein to the cluster with strongest effect.
marker_claim <- do.call(rbind, lapply(names(top_marker_ids), function(cl) {
  pids <- top_marker_ids[[cl]]
  if (length(pids) == 0) return(NULL)
  tt_cl <- cluster_marker_tables[[cl]]
  data.frame(
    ProteinID = pids,
    Cluster   = cl,
    absFC     = abs(tt_cl$logFC[match(pids, tt_cl$ProteinID)]),
    stringsAsFactors = FALSE
  )
}))

# A protein may appear as a top marker for multiple clusters.  Assign it to the
# cluster where its effect size (|logFC|) is largest to avoid duplication in
# the heatmap while retaining the strongest biological signal.
marker_claim <- marker_claim %>%
  dplyr::group_by(ProteinID) %>%
  dplyr::slice_max(absFC, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(factor(Cluster, levels = cluster_levels), dplyr::desc(absFC))

all_marker_ids <- marker_claim$ProteinID

if (length(all_marker_ids) >= 5) {
  marker_mat <- z_t[all_marker_ids, , drop = FALSE]
  
  # Map ProteinIDs to gene symbols for readable row labels
  symbol_lookup <- protein_annot_filt$SYMBOL[match(all_marker_ids, protein_annot_filt$ProteinID)]
  row_labels <- ifelse(!is.na(symbol_lookup) & symbol_lookup != "",
                       symbol_lookup, all_marker_ids)
  row_labels <- make.unique(row_labels)  # safety: ensure uniqueness
  
  rownames(marker_mat) <- row_labels
  
  # Row annotation: which cluster each marker belongs to (now unique per protein)
  ann_row_clust <- data.frame(
    MarkerOf = factor(marker_claim$Cluster, levels = cluster_levels),
    row.names = row_labels
  )
  
  ann_row_colors <- list(MarkerOf = cluster_pal)
  all_ann_colors <- c(ann_clust_colors, ann_row_colors)
  
  lims2   <- quantile(marker_mat, probs = c(0.01, 0.99), na.rm = TRUE)
  breaks2 <- seq(lims2[1], lims2[2], length.out = 101)
  
  pheatmap(
    mat                      = marker_mat,
    scale                    = "none",
    annotation_col           = ann_clust,
    annotation_row           = ann_row_clust,
    annotation_colors        = all_ann_colors,
    show_rownames            = TRUE,
    fontsize_row             = 7,
    show_colnames            = FALSE,
    clustering_method        = "ward.D2",
    clustering_distance_cols = consensus_dist,
    cluster_rows             = FALSE,
    main                     = paste0("Top ", TOP_MARKERS_PER_CLUSTER,
                                      " markers per cluster (k = ", CHOSEN_K, ")"),
    breaks                   = breaks2,
    color                    = hm_cols
  )
} else {
  message("Too few significant markers for cluster marker heatmap.")
}

# ==========================================================
# ---- 8.8  Clinical association tests ----
# ==========================================================
#
# For each clinical variable: stacked bar (proportion) per cluster +
# Fisher's exact or Kruskal-Wallis test.  All coding follows the
# variable definitions below; robust NA-handling throughout.
#
# Helper: safe mosaic bar plot (Fisher, categorical)
plot_mosaic <- function(pheno_df, var, label, pal, p_val) {
  tbl <- dplyr::count(pheno_df, Cluster_CCP, !!rlang::sym(var)) %>%
    dplyr::rename(Category = !!rlang::sym(var)) %>%
    dplyr::filter(!is.na(Category))
  if (nrow(tbl) == 0) return(invisible(NULL))
  p_str <- if (is.numeric(p_val)) paste0("Fisher p = ", signif(p_val, 3)) else "Fisher p = NA"
  print(
    ggplot(tbl, aes(x = Cluster_CCP, y = n, fill = Category)) +
      geom_col(position = "fill") +
      scale_fill_manual(values = pal, drop = FALSE, na.value = "grey70") +
      scale_y_continuous(labels = scales::percent_format()) +
      theme_minimal() +
      labs(title = paste0(label, " per cluster (", p_str, ")"),
           x = "", y = "Proportion", fill = label) +
      theme(legend.position = "right")
  )
}

# Helper: safe violin + jitter (Kruskal-Wallis, continuous)
plot_violin_kw <- function(pheno_df, var, label, p_val) {
  df <- pheno_df %>%
    dplyr::transmute(Cluster_CCP,
                     Value = suppressWarnings(as.numeric(as.character(.data[[var]])))) %>%
    dplyr::filter(is.finite(Value))
  if (nrow(df) < 5) return(invisible(NULL))
  p_str <- if (is.numeric(p_val)) paste0("KW p = ", signif(p_val, 3)) else "KW p = NA"
  print(
    ggplot(df, aes(x = Cluster_CCP, y = Value, fill = Cluster_CCP)) +
      geom_violin(alpha = 0.45, linewidth = 0.4) +
      geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
      scale_fill_manual(values = cluster_pal) +
      theme_minimal() +
      labs(title = paste0(label, " by cluster (", p_str, ")"),
           x = "", y = label) +
      theme(legend.position = "none")
  )
}

# ---- Derive all clinical variables on pheno_t ----

# 8.8.5  Functional activity  (Functional_activ: 1=Non-functional, 2=Functional, 9=unknown)
pheno_t <- pheno_t %>%
  dplyr::mutate(
    FuncActiv = dplyr::case_when(
      as.character(Functional_activ) == "1" ~ "Non-functional",
      as.character(Functional_activ) == "2" ~ "Functional",
      TRUE ~ NA_character_
    ),
    FuncActiv = factor(FuncActiv, levels = c("Non-functional", "Functional"))
  )

# 8.8.NEW  Endocrine phenotype combination
#   Step 1: recode "3" -> "2" in both columns
#   Step 2: combine into a clinical phenotype label
pheno_t <- pheno_t %>%
  dplyr::mutate(
    EP1 = dplyr::case_when(
      as.character(Endocrine_phenotype)  == "3" ~ "2",
      TRUE ~ as.character(Endocrine_phenotype)
    ),
    EP2 = dplyr::case_when(
      as.character(Endocrine_phenotype2) == "3" ~ "2",
      TRUE ~ as.character(Endocrine_phenotype2)
    ),
    EndoPhenotype = dplyr::case_when(
      EP1 == "1" & EP2 == "1" ~ "Non-functional",
      EP1 == "2" & EP2 == "1" ~ "Virilization",
      EP1 == "1" & EP2 == "2" ~ "Cushing syndrome",
      EP1 == "2" & EP2 == "2" ~ "Combined",
      TRUE ~ NA_character_
    ),
    EndoPhenotype = factor(EndoPhenotype,
                           levels = c("Non-functional", "Virilization",
                                      "Cushing syndrome", "Combined"))
  )

# 8.8.NEW  Age categories (years at diagnosis)
pheno_t <- pheno_t %>%
  dplyr::mutate(
    Age_num = suppressWarnings(as.numeric(as.character(Age_at_diagnosis))),
    Age_cat = dplyr::case_when(
      Age_num <= 3              ~ "0-3 years",
      Age_num > 3 & Age_num <= 9 ~ "4-9 years",
      Age_num > 9               ~ ">10 years",
      TRUE ~ NA_character_
    ),
    Age_cat = factor(Age_cat, levels = c("0-3 years", "4-9 years", ">10 years"))
  )

# 8.8.9  Sex (1=Male, 2=Female)
pheno_t <- pheno_t %>%
  dplyr::mutate(
    Sex_label = dplyr::case_when(
      as.character(Sex) == "1" ~ "Male",
      as.character(Sex) == "2" ~ "Female",
      TRUE ~ NA_character_
    ),
    Sex_label = factor(Sex_label, levels = c("Male", "Female"))
  )

# COG stage (already numeric 1-4)
pheno_t <- pheno_t %>%
  dplyr::mutate(
    COG_clean = dplyr::case_when(
      as.character(COG_stadium) %in% c("1","2","3","4") ~
        paste0("COG ", as.character(COG_stadium)),
      TRUE ~ NA_character_
    ),
    COG_clean = factor(COG_clean, levels = paste0("COG ", 1:4))
  )

# Vascular invasion (1=none, 2=present, 3=uncertain; 9=unknown)
pheno_t <- pheno_t %>%
  dplyr::mutate(
    VascInv = dplyr::case_when(
      as.character(Vascular_invasion) == "1" ~ "No",
      as.character(Vascular_invasion) == "2" ~ "Yes",
      as.character(Vascular_invasion) == "3" ~ "Uncertain",
      TRUE ~ NA_character_
    ),
    VascInv = factor(VascInv, levels = c("No", "Uncertain", "Yes"))
  )

# Necrosis (1=absent, 2=present)
pheno_t <- pheno_t %>%
  dplyr::mutate(
    Necrosis = dplyr::case_when(
      as.character(Necroses) == "1" ~ "Absent",
      as.character(Necroses) == "2" ~ "Present",
      TRUE ~ NA_character_
    ),
    Necrosis = factor(Necrosis, levels = c("Absent", "Present"))
  )

# Ki67 (numeric)
pheno_t <- pheno_t %>%
  dplyr::mutate(Ki67_num = suppressWarnings(as.numeric(as.character(Ki67_index))))

# ---- Define colour palettes ----
fa_pal      <- c("Non-functional" = "#377EB8", "Functional" = "#E41A1C")
endo_pal    <- c("Non-functional" = "#377EB8", "Virilization" = "#FF7F00",
                 "Cushing syndrome" = "#4DAF4A", "Combined" = "#984EA3")
age_pal     <- c("0-3 years" = "#FEE08B", "4-9 years" = "#F46D43", ">10 years" = "#A50026")
sex_pal     <- c(Male = "#4393C3", Female = "#D6604D")
cog_pal     <- setNames(RColorBrewer::brewer.pal(4, "YlOrRd"), paste0("COG ", 1:4))
vasc_pal    <- c(No = "#74C476", Uncertain = "#FEC44F", Yes = "#E41A1C")
necrosis_pal <- c(Absent = "#74ADD1", Present = "#D73027")

# ---- Helper: run Fisher test safely ----
run_fisher <- function(cluster_vec, group_vec) {
  tbl <- table(Cluster = cluster_vec, Group = group_vec)
  tbl <- tbl[, colSums(tbl) > 0, drop = FALSE]
  if (ncol(tbl) < 2) return(NA_real_)
  res <- tryCatch(fisher.test(tbl, simulate.p.value = TRUE, B = 10000),
                  error = function(e) NULL)
  if (is.null(res)) NA_real_ else res$p.value
}

# ---- Helper: run Kruskal-Wallis safely ----
run_kw <- function(cluster_vec, num_vec) {
  df <- data.frame(c = cluster_vec, v = num_vec)
  df <- df[is.finite(df$v), ]
  if (nrow(df) < 5 || dplyr::n_distinct(df$c) < 2) return(NA_real_)
  kruskal.test(v ~ c, data = df)$p.value
}

# ==========================================================================
# ---- 8.8.1  Alluvial: Cluster ↔ Diagnosis ----
# ==========================================================================
message("\n---- 8.8.1 Alluvial: Cluster <-> Diagnosis ----")

clinical_assoc <- list()

alluv_dx <- pheno_t %>%
  dplyr::filter(!is.na(Dx3), !is.na(Cluster_CCP)) %>%
  dplyr::count(Cluster_CCP, Dx3) %>%
  dplyr::rename(Cluster = Cluster_CCP, Diagnosis = Dx3, Freq = n)

if (nrow(alluv_dx) > 0) {
  p_dx <- run_fisher(pheno_t$Cluster_CCP, pheno_t$Dx3)
  clinical_assoc$Diagnosis_Fisher_p <- p_dx
  message("Cluster x Diagnosis (Fisher): p = ", signif(p_dx, 4))
  
  strata_pal_dx <- c(cluster_pal, dx_pal)
  print(
    ggplot(alluv_dx, aes(axis1 = Cluster, axis2 = Diagnosis, y = Freq)) +
      geom_alluvium(aes(fill = Cluster), width = 1/5, alpha = 0.6) +
      scale_fill_manual(values = cluster_pal, guide = "none") +
      ggnewscale::new_scale_fill() +
      geom_stratum(aes(fill = after_stat(stratum)), width = 1/5, color = "grey40") +
      scale_fill_manual(values = strata_pal_dx, guide = "none") +
      geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.5) +
      scale_x_discrete(limits = c("Proteome Cluster", "Diagnosis"),
                       expand = c(0.15, 0.05)) +
      theme_minimal() +
      labs(title = paste0("Proteome cluster <-> Diagnosis (Fisher p = ",
                          signif(p_dx, 3), ")"),
           y = "Number of samples") +
      theme(legend.position = "none", axis.text.y = element_blank(),
            axis.ticks = element_blank(), panel.grid = element_blank())
  )
}

# ==========================================================================
# ---- 8.8.2  Alluvial: Cluster ↔ Methylation group ----
# ==========================================================================
message("\n---- 8.8.2 Alluvial: Cluster <-> Methylation group ----")

if ("Methylierungsgruppe" %in% colnames(pheno_t)) {
  pheno_t$MethGroup <- dplyr::case_when(
    as.character(pheno_t$Methylierungsgruppe) %in% c("1","2","3","4") ~
      paste0("MG", pheno_t$Methylierungsgruppe),
    TRUE ~ NA_character_
  )
  pheno_t$MethGroup <- factor(pheno_t$MethGroup, levels = paste0("MG", 1:4))
  
  alluv_mg <- pheno_t %>%
    dplyr::filter(!is.na(MethGroup), !is.na(Cluster_CCP)) %>%
    dplyr::count(Cluster_CCP, MethGroup) %>%
    dplyr::rename(Cluster = Cluster_CCP, Freq = n)
  
  if (nrow(alluv_mg) > 0 && dplyr::n_distinct(alluv_mg$MethGroup) > 1) {
    p_mg <- run_fisher(pheno_t$Cluster_CCP, pheno_t$MethGroup)
    clinical_assoc$MethGroup_Fisher_p <- p_mg
    message("Cluster x Methylation (Fisher): p = ", signif(p_mg, 4))
    
    mg_pal <- c(MG1 = "grey20", MG2 = "grey45", MG3 = "grey65", MG4 = "grey85")
    strata_pal_mg <- c(cluster_pal, mg_pal)
    
    print(
      ggplot(alluv_mg, aes(axis1 = Cluster, axis2 = MethGroup, y = Freq)) +
        geom_alluvium(aes(fill = Cluster), width = 1/5, alpha = 0.6) +
        scale_fill_manual(values = cluster_pal, guide = "none") +
        ggnewscale::new_scale_fill() +
        geom_stratum(aes(fill = after_stat(stratum)), width = 1/5, color = "grey40") +
        scale_fill_manual(values = strata_pal_mg, guide = "none") +
        geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.5) +
        scale_x_discrete(limits = c("Proteome Cluster", "Methylation"),
                         expand = c(0.15, 0.05)) +
        theme_minimal() +
        labs(title = paste0("Proteome cluster <-> Methylation group (Fisher p = ",
                            signif(p_mg, 3), ")"),
             y = "Number of samples") +
        theme(legend.position = "none", axis.text.y = element_blank(),
              axis.ticks = element_blank(), panel.grid = element_blank())
    )
  } else {
    message("  Too few methylation groups for alluvial plot.")
  }
}

# ==========================================================================
# ---- 8.8.3  Cluster × Tumor stage (COG) ----
# ==========================================================================
message("\n---- 8.8.3 Cluster x COG tumor stage ----")

if ("COG_stadium" %in% colnames(pheno_t)) {
  p_cog <- run_fisher(pheno_t$Cluster_CCP, pheno_t$COG_clean)
  clinical_assoc$COG_Stage_Fisher_p <- p_cog
  message("Cluster x COG stage (Fisher): p = ", signif(p_cog, 4))
  plot_mosaic(pheno_t, "COG_clean", "COG Stage", cog_pal, p_cog)
}

# ==========================================================================
# ---- 8.8.4  Cluster × pT stage ----
# ==========================================================================
message("\n---- 8.8.4 Cluster x pT stage ----")

if ("pT" %in% colnames(pheno_t)) {
  pheno_t$pT_clean <- dplyr::case_when(
    as.character(pheno_t$pT) %in% c("", "x", "9", "NA") ~ NA_character_,
    TRUE ~ as.character(pheno_t$pT)
  )
  pheno_t$pT_clean <- factor(pheno_t$pT_clean)
  
  p_pt <- run_fisher(pheno_t$Cluster_CCP, pheno_t$pT_clean)
  clinical_assoc$pT_Fisher_p <- p_pt
  message("Cluster x pT (Fisher): p = ", signif(p_pt, 4))
  
  pt_levs <- levels(pheno_t$pT_clean)
  pt_pal  <- setNames(head(RColorBrewer::brewer.pal(max(3, length(pt_levs)), "PuBu"),
                           length(pt_levs)), pt_levs)
  plot_mosaic(pheno_t, "pT_clean", "pT stage", pt_pal, p_pt)
}

# ==========================================================================
# ---- 8.8.5  Cluster × Functional activity ----
# ==========================================================================
message("\n---- 8.8.5 Cluster x Functional activity (1=Non-functional, 2=Functional) ----")

p_fa <- run_fisher(pheno_t$Cluster_CCP, pheno_t$FuncActiv)
clinical_assoc$FuncActiv_Fisher_p <- p_fa
message("Cluster x Functional activity (Fisher): p = ", signif(p_fa, 4))
plot_mosaic(pheno_t, "FuncActiv", "Functional activity", fa_pal, p_fa)

# ==========================================================================
# ---- 8.8.6  Cluster × Endocrine phenotype (combined) ----
# ==========================================================================
message("\n---- 8.8.6 Cluster x Endocrine phenotype (combined) ----")

p_endo <- run_fisher(pheno_t$Cluster_CCP, pheno_t$EndoPhenotype)
clinical_assoc$EndoPhenotype_Fisher_p <- p_endo
message("Cluster x Endocrine phenotype (Fisher): p = ", signif(p_endo, 4))
plot_mosaic(pheno_t, "EndoPhenotype", "Endocrine phenotype", endo_pal, p_endo)

# ==========================================================================
# ---- 8.8.7  Cluster × Age category ----
# ==========================================================================
message("\n---- 8.8.7 Cluster x Age category ----")

p_age_cat <- run_fisher(pheno_t$Cluster_CCP, pheno_t$Age_cat)
clinical_assoc$Age_cat_Fisher_p <- p_age_cat
message("Cluster x Age category (Fisher): p = ", signif(p_age_cat, 4))
plot_mosaic(pheno_t, "Age_cat", "Age at diagnosis", age_pal, p_age_cat)

# Also continuous age (violin)
p_age_kw <- run_kw(pheno_t$Cluster_CCP, pheno_t$Age_num)
clinical_assoc$Age_KW_p <- p_age_kw
message("Cluster x Age continuous (KW): p = ", signif(p_age_kw, 4))
plot_violin_kw(pheno_t %>% dplyr::mutate(Age_at_diagnosis = Age_num),
               "Age_at_diagnosis", "Age at diagnosis (years)", p_age_kw)

# ==========================================================================
# ---- 8.8.8  Cluster × Sex ----
# ==========================================================================
message("\n---- 8.8.8 Cluster x Sex ----")

p_sex <- run_fisher(pheno_t$Cluster_CCP, pheno_t$Sex_label)
clinical_assoc$Sex_Fisher_p <- p_sex
message("Cluster x Sex (Fisher): p = ", signif(p_sex, 4))
plot_mosaic(pheno_t, "Sex_label", "Sex", sex_pal, p_sex)

# ==========================================================================
# ---- 8.8.9  Cluster × Vascular invasion ----
# ==========================================================================
message("\n---- 8.8.9 Cluster x Vascular invasion ----")

if ("Vascular_invasion" %in% colnames(pheno_t)) {
  p_vasc <- run_fisher(pheno_t$Cluster_CCP, pheno_t$VascInv)
  clinical_assoc$VascInv_Fisher_p <- p_vasc
  message("Cluster x Vascular invasion (Fisher): p = ", signif(p_vasc, 4))
  plot_mosaic(pheno_t, "VascInv", "Vascular invasion", vasc_pal, p_vasc)
}

# ==========================================================================
# ---- 8.8.10  Cluster × Necrosis ----
# ==========================================================================
message("\n---- 8.8.10 Cluster x Necrosis ----")

if ("Necroses" %in% colnames(pheno_t)) {
  p_nec <- run_fisher(pheno_t$Cluster_CCP, pheno_t$Necrosis)
  clinical_assoc$Necrosis_Fisher_p <- p_nec
  message("Cluster x Necrosis (Fisher): p = ", signif(p_nec, 4))
  plot_mosaic(pheno_t, "Necrosis", "Necrosis", necrosis_pal, p_nec)
}

# ==========================================================================
# ---- 8.8.11  Cluster × Ki67 (violin + Kruskal-Wallis) ----
# ==========================================================================
message("\n---- 8.8.11 Cluster x Ki67 ----")

if ("Ki67_index" %in% colnames(pheno_t)) {
  p_ki67 <- run_kw(pheno_t$Cluster_CCP, pheno_t$Ki67_num)
  clinical_assoc$Ki67_KW_p <- p_ki67
  message("Cluster x Ki67 (KW): p = ", signif(p_ki67, 4))
  plot_violin_kw(pheno_t %>% dplyr::mutate(Ki67_index = Ki67_num),
                 "Ki67_index", "Ki67 index (%)", p_ki67)
}

# ==========================================================================
# ---- 8.8.12  Cluster × Tumor volume (violin + Kruskal-Wallis) ----
# ==========================================================================
message("\n---- 8.8.12 Cluster x Tumor volume ----")

if ("Tumor_volume" %in% colnames(pheno_t)) {
  vol_num <- suppressWarnings(as.numeric(as.character(pheno_t$Tumor_volume)))
  pheno_t$Tumor_volume_num <- vol_num
  p_vol <- run_kw(pheno_t$Cluster_CCP, vol_num)
  clinical_assoc$Volume_KW_p <- p_vol
  message("Cluster x Tumor volume (KW): p = ", signif(p_vol, 4))
  plot_violin_kw(pheno_t %>% dplyr::mutate(Tumor_volume = Tumor_volume_num),
                 "Tumor_volume", "Tumor volume (cm3)", p_vol)
}

# Save clinical association summary
clinical_assoc_df <- data.frame(
  Variable = names(clinical_assoc),
  P_value  = as.numeric(clinical_assoc),
  stringsAsFactors = FALSE
)
write.csv(clinical_assoc_df,
          file.path(OUTDIR, paste0("Cluster_clinical_associations_k", CHOSEN_K, ".csv")),
          row.names = FALSE)
message("\nClinical association summary:")
print(clinical_assoc_df)

# ==========================================================
# ---- 8.9  Survival analysis (Overall Survival) ----
# ==========================================================

message("\n---- 8.9 Survival analysis ----")

# Build survival data from pheno_t
# Build survival data: convert OS from days to months for clinical interpretability.
# Death_num is the event indicator (1 = event/death, 0 = censored).
surv_df <- pheno_t %>%
  mutate(
    OS_days_num   = as.numeric(as.character(OS_days)),
    OS_months_num = OS_days_num / 30.44,   # days → months
    Death_num     = as.numeric(as.character(Death))
  )

# ---- 8.9.1 Overall Survival (OS) ----
os_valid <- surv_df %>%
  filter(is.finite(OS_months_num) & OS_months_num > 0 & is.finite(Death_num))

if (nrow(os_valid) >= 10) {
  # Kaplan-Meier survival analysis with a log-rank test comparing OS curves
  # across proteome clusters.  A significant p-value suggests that the
  # unsupervised clusters capture prognostically distinct biology.
  os_surv <- Surv(time = os_valid$OS_months_num, event = os_valid$Death_num)
  os_fit  <- survfit(os_surv ~ Cluster_CCP, data = os_valid)
  
  os_logrank <- survdiff(os_surv ~ Cluster_CCP, data = os_valid)
  os_p <- 1 - pchisq(os_logrank$chisq, df = length(cluster_levels) - 1)
  message("OS log-rank p = ", signif(os_p, 4),
          " (n = ", nrow(os_valid), " with OS data)")
  
  # ggsurvplot expects palette as an unnamed vector in strata order.
  # Strata are named "Cluster_CCP=C1", "Cluster_CCP=C2", etc.
  # Extract the cluster labels from strata names to guarantee color alignment.
  strata_labels <- gsub("Cluster_CCP=", "", names(os_fit$strata))
  os_palette    <- unname(cluster_pal[strata_labels])
  
  os_plot <- ggsurvplot(
    os_fit,
    data         = os_valid,
    pval         = TRUE,
    risk.table   = TRUE,
    palette      = os_palette,
    title        = paste0("Overall Survival by proteome cluster (k = ", CHOSEN_K, ")"),
    xlab         = "Months",
    ylab         = "OS probability",
    legend.title = "Cluster",
    ggtheme      = theme_minimal()
  )
  
  print(os_plot)
  
} else {
  message("Insufficient OS data (n = ", nrow(os_valid), "); skipping OS plot.")
}

# ---- 8.9.2 Overall Survival by diagnostic subgroup (ACC / ACA / ACX) ----
message("\n---- 8.9.2 Survival by diagnostic subgroup (Dx3) ----")

os_dx <- surv_df %>%
  filter(is.finite(OS_months_num) & OS_months_num > 0 & is.finite(Death_num),
         !is.na(Dx3))

if (nrow(os_dx) >= 10 && dplyr::n_distinct(os_dx$Dx3) >= 2) {
  os_surv_dx <- Surv(time = os_dx$OS_months_num, event = os_dx$Death_num)
  os_fit_dx  <- survfit(os_surv_dx ~ Dx3, data = os_dx)
  
  os_logrank_dx <- survdiff(os_surv_dx ~ Dx3, data = os_dx)
  os_p_dx <- 1 - pchisq(os_logrank_dx$chisq,
                        df = dplyr::n_distinct(os_dx$Dx3) - 1)
  message("OS by Dx3 log-rank p = ", signif(os_p_dx, 4),
          " (n = ", nrow(os_dx), ")")
  
  # Build palette aligned to strata order
  strata_labels_dx <- gsub("Dx3=", "", names(os_fit_dx$strata))
  os_palette_dx    <- unname(dx_pal[strata_labels_dx])
  
  os_plot_dx <- ggsurvplot(
    os_fit_dx,
    data         = os_dx,
    pval         = TRUE,
    risk.table   = TRUE,
    palette      = os_palette_dx,
    title        = paste0("Overall Survival by diagnostic subgroup (n = ",
                          nrow(os_dx), ")"),
    xlab         = "Months",
    ylab         = "OS probability",
    legend.title = "Diagnosis",
    ggtheme      = theme_minimal()
  )
  print(os_plot_dx)
} else {
  message("Insufficient OS data for Dx3 analysis (n = ", nrow(os_dx),
          ", groups = ", dplyr::n_distinct(os_dx$Dx3), "); skipping.")
}

# ---- 8.9.3 Overall Survival by methylation group ----
message("\n---- 8.9.3 Survival by methylation group ----")

if ("MethGroup" %in% colnames(surv_df)) {
  os_mg <- surv_df %>%
    filter(is.finite(OS_months_num) & OS_months_num > 0 & is.finite(Death_num),
           !is.na(MethGroup))
  
  if (nrow(os_mg) >= 10 && dplyr::n_distinct(os_mg$MethGroup) >= 2) {
    os_surv_mg <- Surv(time = os_mg$OS_months_num, event = os_mg$Death_num)
    os_fit_mg  <- survfit(os_surv_mg ~ MethGroup, data = os_mg)
    
    os_logrank_mg <- survdiff(os_surv_mg ~ MethGroup, data = os_mg)
    os_p_mg <- 1 - pchisq(os_logrank_mg$chisq,
                          df = dplyr::n_distinct(os_mg$MethGroup) - 1)
    message("OS by MethGroup log-rank p = ", signif(os_p_mg, 4),
            " (n = ", nrow(os_mg), ")")
    
    # mg_pal defined in section 8.8.2; fall back to a safe default
    if (!exists("mg_pal")) {
      mg_pal <- c(MG1 = "grey20", MG2 = "grey45", MG3 = "grey65", MG4 = "grey85")
    }
    strata_labels_mg <- gsub("MethGroup=", "", names(os_fit_mg$strata))
    os_palette_mg    <- unname(mg_pal[strata_labels_mg])
    
    os_plot_mg <- ggsurvplot(
      os_fit_mg,
      data         = os_mg,
      pval         = TRUE,
      risk.table   = TRUE,
      palette      = os_palette_mg,
      title        = paste0("Overall Survival by methylation group (n = ",
                            nrow(os_mg), ")"),
      xlab         = "Months",
      ylab         = "OS probability",
      legend.title = "Methylation group",
      ggtheme      = theme_minimal()
    )
    print(os_plot_mg)
  } else {
    message("Insufficient OS data for MethGroup analysis (n = ", nrow(os_mg),
            ", groups = ", dplyr::n_distinct(os_mg$MethGroup), "); skipping.")
  }
} else {
  message("MethGroup column not found in pheno_t; skipping methylation KM.")
}

# ==========================================================
# ---- 8.10  Pathway enrichment per cluster (cancer focus) ----
# ==========================================================

message("\n---- 8.10 Pathway enrichment per cluster (cancer-specific focus) ----")

# ---- Prepare gene set collections (loaded once, reused per cluster) ----
# Pre-load gene-set collections once (reused in the per-cluster enrichment loop).
# Using the "_8" suffix to distinguish from identically named objects in Section 6.
h_sets_8  <- msigdbr(species = "Homo sapiens", category = "H")
h_t2g_8   <- h_sets_8 %>% dplyr::select(gs_name, gene_symbol)

c6_sets_8 <- msigdbr(species = "Homo sapiens", category = "C6")
c6_t2g_8  <- c6_sets_8 %>% dplyr::select(gs_name, gene_symbol)

c2_cgp_8  <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP")
cgp_t2g_8 <- c2_cgp_8 %>% dplyr::select(gs_name, gene_symbol)

# Collector for cross-cluster comparison at the end
cluster_pathway_summary <- list()

# Loop over each cluster: extract marker gene lists (UP / DOWN),
# build a ranked gene list for GSEA, and run all enrichment databases.
# Results are saved per cluster and collected for cross-cluster comparison.
for (cl in cluster_levels) {
  
  message("\n", strrep("=", 50))
  message("Enrichment analysis: ", cl, " vs rest")
  message(strrep("=", 50))
  
  tt_cl <- cluster_marker_tables[[cl]]
  
  # ---- Gene lists ----
  # UP/DOWN symbols for ORA
  up_cl <- tt_cl %>%
    filter(adj.P.Val < 0.05, logFC > 0.5, !is.na(SYMBOL), SYMBOL != "") %>%
    pull(SYMBOL) %>%
    unique()
  
  down_cl <- tt_cl %>%
    filter(adj.P.Val < 0.05, logFC < -0.5, !is.na(SYMBOL), SYMBOL != "") %>%
    pull(SYMBOL) %>%
    unique()
  
  univ_cl <- tt_cl %>%
    filter(!is.na(SYMBOL), SYMBOL != "") %>%
    pull(SYMBOL) %>%
    unique()
  
  message(cl, ": UP=", length(up_cl), " DOWN=", length(down_cl),
          " universe=", length(univ_cl))
  
  # Ranked gene list (t-statistic) for GSEA
  ranked_cl <- tt_cl %>%
    filter(!is.na(SYMBOL), SYMBOL != "", is.finite(t)) %>%
    mutate(stat = as.numeric(t))
  
  gl_cl <- NULL
  if (nrow(ranked_cl) >= 50) {
    gl_cl <- ranked_cl$stat
    names(gl_cl) <- ranked_cl$SYMBOL
    gl_cl <- gl_cl[order(abs(gl_cl), decreasing = TRUE)]
    gl_cl <- gl_cl[!duplicated(names(gl_cl))]
    gl_cl <- sort(gl_cl, decreasing = TRUE)
  }
  
  # ENTREZ mapping for DO / DisGeNET
  up_entrez_cl   <- tryCatch(sym2entrez(up_cl),   error = function(e) character(0))
  down_entrez_cl <- tryCatch(sym2entrez(down_cl), error = function(e) character(0))
  univ_entrez_cl <- tryCatch(sym2entrez(univ_cl), error = function(e) character(0))
  
  # Collector for this cluster's key results
  cl_summary <- data.frame(Cluster = character(), Database = character(),
                           Direction = character(), Term = character(),
                           pAdjust = numeric(), stringsAsFactors = FALSE)
  
  # ==================================================================
  # 8.10.1  GO BP (ORA, UP + DOWN)
  # ==================================================================
  for (dir in c("UP", "DOWN")) {
    genes_dir <- if (dir == "UP") up_cl else down_cl
    if (length(genes_dir) < 5) next
    
    go_res <- tryCatch({
      enrichGO(gene = genes_dir, universe = univ_cl, OrgDb = org.Hs.eg.db,
               keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
               pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
    }, error = function(e) NULL)
    
    if (!is.null(go_res) && nrow(as.data.frame(go_res)) > 0) {
      write.csv(as.data.frame(go_res),
                file.path(OUTDIR, paste0("Cluster_", cl, "_GO_BP_", dir, ".csv")),
                row.names = FALSE)
      print(dotplot(go_res, showCategory = 15) +
              ggtitle(paste0("GO BP (", dir, "): ", cl, " vs rest")))
      
      top_go <- head(as.data.frame(go_res), 5)
      cl_summary <- rbind(cl_summary, data.frame(
        Cluster = cl, Database = "GO_BP", Direction = dir,
        Term = top_go$Description, pAdjust = top_go$p.adjust))
    } else {
      message("  No significant GO BP (", dir, ") for ", cl, ".")
    }
  }
  
  # ==================================================================
  # 8.10.2  MSigDB Hallmark (GSEA)
  # ==================================================================
  if (!is.null(gl_cl)) {
    gsea_h <- tryCatch({
      clusterProfiler::GSEA(geneList = gl_cl, TERM2GENE = h_t2g_8,
                            pAdjustMethod = "BH", minGSSize = 10,
                            maxGSSize = 500, eps = 1e-10, verbose = FALSE)
    }, error = function(e) NULL)
    
    if (!is.null(gsea_h) && nrow(as.data.frame(gsea_h)) > 0) {
      write.csv(as.data.frame(gsea_h),
                file.path(OUTDIR, paste0("Cluster_", cl, "_Hallmark_GSEA.csv")),
                row.names = FALSE)
      print(dotplot(gsea_h, showCategory = 15, split = ".sign") +
              facet_grid(~ .sign) +
              ggtitle(paste0("Hallmark GSEA: ", cl, " vs rest")))
      
      top_h <- head(as.data.frame(gsea_h), 5)
      cl_summary <- rbind(cl_summary, data.frame(
        Cluster = cl, Database = "Hallmark", Direction = ifelse(top_h$NES > 0, "UP", "DOWN"),
        Term = top_h$Description, pAdjust = top_h$p.adjust))
    } else {
      message("  No significant Hallmark GSEA for ", cl, ".")
    }
  }
  
  # ==================================================================
  # 8.10.3  MSigDB C6 oncogenic signatures (GSEA)
  # ==================================================================
  if (!is.null(gl_cl)) {
    gsea_c6 <- tryCatch({
      clusterProfiler::GSEA(geneList = gl_cl, TERM2GENE = c6_t2g_8,
                            pAdjustMethod = "BH", minGSSize = 10,
                            maxGSSize = 500, eps = 1e-10, verbose = FALSE)
    }, error = function(e) NULL)
    
    if (!is.null(gsea_c6) && nrow(as.data.frame(gsea_c6)) > 0) {
      write.csv(as.data.frame(gsea_c6),
                file.path(OUTDIR, paste0("Cluster_", cl, "_C6_oncogenic_GSEA.csv")),
                row.names = FALSE)
      print(dotplot(gsea_c6, showCategory = 15, split = ".sign") +
              facet_grid(~ .sign) +
              ggtitle(paste0("C6 Oncogenic GSEA: ", cl, " vs rest")))
      
      top_c6 <- head(as.data.frame(gsea_c6), 5)
      cl_summary <- rbind(cl_summary, data.frame(
        Cluster = cl, Database = "C6_Oncogenic", Direction = ifelse(top_c6$NES > 0, "UP", "DOWN"),
        Term = top_c6$Description, pAdjust = top_c6$p.adjust))
    } else {
      message("  No significant C6 oncogenic GSEA for ", cl, ".")
    }
  }
  
  # ==================================================================
  # 8.10.4  MSigDB C2:CGP chemical/genetic perturbation (GSEA)
  # ==================================================================
  if (!is.null(gl_cl)) {
    gsea_cgp <- tryCatch({
      clusterProfiler::GSEA(geneList = gl_cl, TERM2GENE = cgp_t2g_8,
                            pAdjustMethod = "BH", minGSSize = 10,
                            maxGSSize = 500, eps = 1e-10, verbose = FALSE)
    }, error = function(e) NULL)
    
    if (!is.null(gsea_cgp) && nrow(as.data.frame(gsea_cgp)) > 0) {
      write.csv(as.data.frame(gsea_cgp),
                file.path(OUTDIR, paste0("Cluster_", cl, "_C2_CGP_GSEA.csv")),
                row.names = FALSE)
      # CGP is large — show top 20
      print(dotplot(gsea_cgp, showCategory = 20, split = ".sign") +
              facet_grid(~ .sign) +
              ggtitle(paste0("C2:CGP GSEA: ", cl, " vs rest")))
      
      top_cgp <- head(as.data.frame(gsea_cgp), 5)
      cl_summary <- rbind(cl_summary, data.frame(
        Cluster = cl, Database = "C2_CGP", Direction = ifelse(top_cgp$NES > 0, "UP", "DOWN"),
        Term = top_cgp$Description, pAdjust = top_cgp$p.adjust))
    } else {
      message("  No significant C2:CGP GSEA for ", cl, ".")
    }
  }
  
  # ==================================================================
  # 8.10.5  Disease Ontology (ORA, UP + DOWN)
  # ==================================================================
  for (dir in c("UP", "DOWN")) {
    entrez_dir <- if (dir == "UP") up_entrez_cl else down_entrez_cl
    if (length(entrez_dir) < 5) next
    
    do_res <- tryCatch({
      DOSE::enrichDO(gene = entrez_dir, universe = univ_entrez_cl,
                     ont = "DO", pAdjustMethod = "BH",
                     pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                     readable = TRUE)
    }, error = function(e) NULL)
    
    if (!is.null(do_res) && nrow(as.data.frame(do_res)) > 0) {
      write.csv(as.data.frame(do_res),
                file.path(OUTDIR, paste0("Cluster_", cl, "_DO_", dir, ".csv")),
                row.names = FALSE)
      print(dotplot(do_res, showCategory = 15) +
              ggtitle(paste0("Disease Ontology (", dir, "): ", cl, " vs rest")))
      
      top_do <- head(as.data.frame(do_res), 5)
      cl_summary <- rbind(cl_summary, data.frame(
        Cluster = cl, Database = "Disease_Ontology", Direction = dir,
        Term = top_do$Description, pAdjust = top_do$p.adjust))
    } else {
      message("  No significant Disease Ontology (", dir, ") for ", cl, ".")
    }
  }
  
  # ==================================================================
  # 8.10.6  DisGeNET (ORA, UP + DOWN)
  # ==================================================================
  for (dir in c("UP", "DOWN")) {
    entrez_dir <- if (dir == "UP") up_entrez_cl else down_entrez_cl
    if (length(entrez_dir) < 5) next
    
    dgn_res <- tryCatch({
      DOSE::enrichDGN(gene = entrez_dir, universe = univ_entrez_cl,
                      pAdjustMethod = "BH",
                      pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                      readable = TRUE)
    }, error = function(e) NULL)
    
    if (!is.null(dgn_res) && nrow(as.data.frame(dgn_res)) > 0) {
      write.csv(as.data.frame(dgn_res),
                file.path(OUTDIR, paste0("Cluster_", cl, "_DisGeNET_", dir, ".csv")),
                row.names = FALSE)
      print(dotplot(dgn_res, showCategory = 15) +
              ggtitle(paste0("DisGeNET (", dir, "): ", cl, " vs rest")))
      
      top_dgn <- head(as.data.frame(dgn_res), 5)
      cl_summary <- rbind(cl_summary, data.frame(
        Cluster = cl, Database = "DisGeNET", Direction = dir,
        Term = top_dgn$Description, pAdjust = top_dgn$p.adjust))
    } else {
      message("  No significant DisGeNET (", dir, ") for ", cl, ".")
    }
  }
  
  cluster_pathway_summary[[cl]] <- cl_summary
}

# ==================================================================
# ---- 8.10.7  Cross-cluster pathway comparison summary ----
# ==================================================================

message("\n", strrep("=", 60))
message("Cross-cluster cancer pathway summary")
message(strrep("=", 60))

all_pathway_summary <- bind_rows(cluster_pathway_summary)

if (nrow(all_pathway_summary) > 0) {
  write.csv(all_pathway_summary,
            file.path(OUTDIR, paste0("Cluster_pathway_summary_all_k", CHOSEN_K, ".csv")),
            row.names = FALSE)
  
  # Print per-cluster top hits
  for (cl in cluster_levels) {
    cl_hits <- all_pathway_summary %>% filter(Cluster == cl)
    if (nrow(cl_hits) > 0) {
      message("\n--- ", cl, " top enriched terms ---")
      print(cl_hits %>%
              dplyr::group_by(Database) %>%
              dplyr::slice_head(n = 3) %>%
              dplyr::ungroup() %>%
              dplyr::select(Database, Direction, Term, pAdjust) %>%
              as.data.frame(),
            row.names = FALSE)
    }
  }
  
  # Comparative dotplot: top Hallmark terms across clusters
  hallmark_combined <- all_pathway_summary %>%
    filter(Database == "Hallmark") %>%
    dplyr::group_by(Term) %>%
    dplyr::mutate(n_clusters = dplyr::n_distinct(Cluster)) %>%
    dplyr::ungroup()
  
  if (nrow(hallmark_combined) > 0) {
    # Reshape for comparative heatmap
    h_wide <- hallmark_combined %>%
      dplyr::select(Cluster, Term, pAdjust) %>%
      dplyr::group_by(Cluster, Term) %>%
      dplyr::summarise(pAdjust = min(pAdjust), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = Cluster, values_from = pAdjust)
    
    # Convert to matrix for heatmap
    h_mat <- as.matrix(h_wide[, -1])
    rownames(h_mat) <- h_wide$Term
    h_mat[is.na(h_mat)] <- 1  # non-significant = p=1
    h_mat <- -log10(h_mat)
    
    # Only show terms significant in at least one cluster
    keep_rows <- rowSums(h_mat > -log10(0.05)) > 0
    if (sum(keep_rows) > 1) {
      pheatmap(
        mat           = h_mat[keep_rows, , drop = FALSE],
        scale         = "none",
        cluster_cols  = FALSE,
        cluster_rows  = TRUE,
        clustering_method = "ward.D2",
        color         = colorRampPalette(c("grey95", "orange", "red3"))(50),
        main          = paste0("Hallmark pathways across clusters (-log10 adj.P, k = ",
                               CHOSEN_K, ")"),
        fontsize_row  = 7,
        display_numbers = FALSE
      )
    }
  }
  
  # Comparative dotplot: top C6 oncogenic terms across clusters
  c6_combined <- all_pathway_summary %>%
    filter(Database == "C6_Oncogenic")
  
  if (nrow(c6_combined) > 0) {
    c6_wide <- c6_combined %>%
      dplyr::select(Cluster, Term, pAdjust) %>%
      dplyr::group_by(Cluster, Term) %>%
      dplyr::summarise(pAdjust = min(pAdjust), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = Cluster, values_from = pAdjust)
    
    c6_mat <- as.matrix(c6_wide[, -1])
    rownames(c6_mat) <- c6_wide$Term
    c6_mat[is.na(c6_mat)] <- 1
    c6_mat <- -log10(c6_mat)
    
    keep_rows_c6 <- rowSums(c6_mat > -log10(0.05)) > 0
    if (sum(keep_rows_c6) > 1) {
      pheatmap(
        mat           = c6_mat[keep_rows_c6, , drop = FALSE],
        scale         = "none",
        cluster_cols  = FALSE,
        cluster_rows  = TRUE,
        clustering_method = "ward.D2",
        color         = colorRampPalette(c("grey95", "dodgerblue", "navy"))(50),
        main          = paste0("C6 Oncogenic signatures across clusters (-log10 adj.P, k = ",
                               CHOSEN_K, ")"),
        fontsize_row  = 6,
        display_numbers = FALSE
      )
    }
  }
  
  # Disease term comparison
  do_combined <- all_pathway_summary %>%
    filter(Database == "Disease_Ontology")
  
  if (nrow(do_combined) > 0) {
    do_wide <- do_combined %>%
      dplyr::select(Cluster, Term, pAdjust) %>%
      dplyr::group_by(Cluster, Term) %>%
      dplyr::summarise(pAdjust = min(pAdjust), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = Cluster, values_from = pAdjust)
    
    do_mat <- as.matrix(do_wide[, -1])
    rownames(do_mat) <- do_wide$Term
    do_mat[is.na(do_mat)] <- 1
    do_mat <- -log10(do_mat)
    
    keep_rows_do <- rowSums(do_mat > -log10(0.05)) > 0
    if (sum(keep_rows_do) > 1) {
      pheatmap(
        mat           = do_mat[keep_rows_do, , drop = FALSE],
        scale         = "none",
        cluster_cols  = FALSE,
        cluster_rows  = TRUE,
        clustering_method = "ward.D2",
        color         = colorRampPalette(c("grey95", "darkseagreen", "darkgreen"))(50),
        main          = paste0("Disease Ontology terms across clusters (-log10 adj.P, k = ",
                               CHOSEN_K, ")"),
        fontsize_row  = 7,
        display_numbers = FALSE
      )
    }
  }
  
} else {
  message("No enrichment results to summarize across clusters.")
}

message("\n---- Section 8.10 (cancer pathway enrichment per cluster) complete ----")

# ---- Save final cluster assignments ----
cluster_final <- pheno_t %>%
  dplyr::select(.sample_id, Dx3, Cluster_CCP) %>%
  left_join(sil_df, by = c(".sample_id" = "Sample"))

write.csv(cluster_final,
          file.path(OUTDIR, paste0("Cluster_assignments_k", CHOSEN_K, "_final.csv")),
          row.names = FALSE)

# ==========================================================
# ---- 8.11  Single protein plots across proteome clusters ----
# ==========================================================

message("\n---- 8.11 Single protein plots by proteome cluster ----")

# Select proteins to display:
# A) Top N markers from each cluster (by |logFC|, FDR < 0.05)
# B) User-defined list of proteins of interest
# Both are plotted as violin/jitter across clusters.

TOP_N_PER_CLUSTER_PLOT <- 5  # top markers per cluster to auto-plot

# ---- 8.11.1  Collect candidate proteins ----
auto_prots <- lapply(cluster_marker_tables, function(tt) {
  tt %>%
    filter(is.finite(adj.P.Val), adj.P.Val < 0.05, !is.na(SYMBOL), SYMBOL != "") %>%
    arrange(desc(abs(logFC))) %>%
    slice_head(n = TOP_N_PER_CLUSTER_PLOT)
})

# Deduplicate: assign each protein to the cluster with strongest effect
auto_prot_df <- bind_rows(lapply(names(auto_prots), function(cl) {
  tt <- auto_prots[[cl]]
  if (nrow(tt) == 0) return(NULL)
  data.frame(SYMBOL = tt$SYMBOL, ProteinID = tt$ProteinID,
             Cluster = cl, absFC = abs(tt$logFC), stringsAsFactors = FALSE)
})) %>%
  dplyr::group_by(SYMBOL) %>%
  dplyr::slice_max(absFC, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Cluster, dplyr::desc(absFC))

# Optionally add user-defined proteins of interest
USER_PROTS_CLUSTER <- c()  # e.g. c("IGF2R", "TP53", "CTNNB1") — add your favorites

# Combine and deduplicate
all_prots_to_plot <- unique(c(auto_prot_df$SYMBOL, USER_PROTS_CLUSTER))
message("Proteins to plot across clusters: ", length(all_prots_to_plot))

# ---- 8.11.2  Plotting helper function ----
# plot_protein_by_cluster()
#   Violin + jitter plot of a single protein's expression across
#   proteome clusters, with diagnosis indicated by point shape
#   and a Kruskal-Wallis p-value in the title.
plot_protein_by_cluster <- function(gene_symbol, expr_mat, pheno, annot_tbl, cl_pal) {
  hits <- annot_tbl %>%
    filter(as.character(SYMBOL) == gene_symbol,
           ProteinID %in% rownames(expr_mat))
  if (nrow(hits) == 0) {
    message("  ", gene_symbol, ": not found in expression matrix, skipping.")
    return(invisible(NULL))
  }
  
  if (nrow(hits) > 1) {
    v <- apply(expr_mat[hits$ProteinID, , drop = FALSE], 1, var, na.rm = TRUE)
    best_id <- hits$ProteinID[which.max(v)]
  } else {
    best_id <- hits$ProteinID[1]
  }
  
  prot_vec <- as.numeric(expr_mat[best_id, ])
  names(prot_vec) <- colnames(expr_mat)
  
  prot_long <- tibble::tibble(
    Sample     = names(prot_vec),
    Expression = prot_vec
  ) %>%
    dplyr::left_join(pheno %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                     by = c("Sample" = ".sample_id")) %>%
    dplyr::filter(!is.na(Cluster_CCP))
  
  # Kruskal-Wallis test
  kw_p <- tryCatch({
    kw <- kruskal.test(Expression ~ Cluster_CCP, data = prot_long)
    signif(kw$p.value, 3)
  }, error = function(e) NA)
  
  ggplot(prot_long, aes(x = Cluster_CCP, y = Expression, fill = Cluster_CCP)) +
    geom_violin(alpha = 0.4, linewidth = 0.4) +
    geom_jitter(aes(shape = Dx3), width = 0.15, size = 2, alpha = 0.7) +
    scale_fill_manual(values = cl_pal) +
    scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                       na.value = 4) +
    theme_minimal() +
    labs(title = paste0(gene_symbol, "  (KW p = ", kw_p, ")"),
         x = "", y = "Expression (log2)", fill = "Cluster", shape = "Diagnosis") +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, size = 11))
}

# ---- 8.11.3  Generate plots ----
for (sym in all_prots_to_plot) {
  p <- plot_protein_by_cluster(sym, expr_log2_t, pheno_t, protein_annot_filt, cluster_pal)
  if (!is.null(p)) print(p)
}

message("---- Section 8.11 complete (", length(all_prots_to_plot), " proteins plotted) ----")

# ==========================================================
# ---- 8.12  Adrenal zonation by proteome cluster ----
# ==========================================================
# Reuses marker lists and helper functions from Section 7.4.
# All analyses now colour/group by Cluster_CCP instead of Dx3.

message("\n---- 8.12 Adrenal zonation by proteome cluster ----")

# Reuses marker lists, helper functions, and z-score matrix from section 7.4.
# All analyses now color/group by Cluster_CCP instead of Dx3.

# Verify Cluster_CCP is present (assigned in Section 8.4)
stopifnot("Cluster_CCP" %in% colnames(pheno_t))

# Z-score matrix for tumor samples (same as zmat from 7.4)
zmat_8 <- z_score_normalized_data[, pheno_t$.sample_id, drop = FALSE]
stopifnot(identical(colnames(zmat_8), pheno_t$.sample_id))

# ==================================================================
# ---- 8.12.1  ZG / ZF / ZR scores by cluster ----
# ==================================================================

message("\n---- 8.12.1 Cortical zone scores (ZG/ZF/ZR) by cluster ----")

ZG_sc_8 <- score_markers(ZG_markers, zmat_8, protein_annot_filt, min_k = 2)
ZF_sc_8 <- score_markers(ZF_markers, zmat_8, protein_annot_filt, min_k = 2)
ZR_sc_8 <- score_markers(ZR_markers, zmat_8, protein_annot_filt, min_k = 2)

zone_df_8 <- tibble::tibble(
  Sample = colnames(zmat_8),
  ZG = as.numeric(ZG_sc_8),
  ZF = as.numeric(ZF_sc_8),
  ZR = as.numeric(ZR_sc_8)
) %>%
  dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                   by = c("Sample" = ".sample_id"))

# Scatter: ZF vs ZR colored by cluster
print(
  ggplot(zone_df_8, aes(x = ZF, y = ZR, color = Cluster_CCP)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_color_manual(values = cluster_pal) +
    theme_minimal() +
    labs(title = "ZF vs ZR marker scores by proteome cluster",
         x = "ZF score (mean z)", y = "ZR score (mean z)", color = "Cluster")
)

# Scatter: ZF vs ZG colored by cluster
print(
  ggplot(zone_df_8, aes(x = ZF, y = ZG, color = Cluster_CCP)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_color_manual(values = cluster_pal) +
    theme_minimal() +
    labs(title = "ZF vs ZG marker scores by proteome cluster",
         x = "ZF score (mean z)", y = "ZG score (mean z)", color = "Cluster")
)

# Scatter: ZG vs ZR colored by cluster
print(
  ggplot(zone_df_8, aes(x = ZG, y = ZR, color = Cluster_CCP)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_color_manual(values = cluster_pal) +
    theme_minimal() +
    labs(title = "ZG vs ZR marker scores by proteome cluster",
         x = "ZG score (mean z)", y = "ZR score (mean z)", color = "Cluster")
)

# Kruskal-Wallis per zone
for (z in c("ZG", "ZF", "ZR")) {
  kw_z <- kruskal.test(zone_df_8[[z]] ~ zone_df_8$Cluster_CCP)
  message(z, " score ~ Cluster (KW): p = ", signif(kw_z$p.value, 4))
  clinical_assoc[[paste0(z, "_score_KW_p")]] <- kw_z$p.value
}

# Violin per zone faceted
zone_long_8 <- zone_df_8 %>%
  tidyr::pivot_longer(cols = c(ZG, ZF, ZR), names_to = "Zone", values_to = "Score") %>%
  dplyr::mutate(Zone = factor(Zone, levels = c("ZG", "ZF", "ZR")))

print(
  ggplot(zone_long_8, aes(x = Cluster_CCP, y = Score, fill = Cluster_CCP)) +
    geom_violin(alpha = 0.4, linewidth = 0.4) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
    facet_wrap(~ Zone) +
    scale_fill_manual(values = cluster_pal) +
    theme_minimal() +
    labs(title = "Zone marker scores per proteome cluster",
         x = "", y = "Score (mean z)") +
    theme(legend.position = "none")
)

# ==================================================================
# ---- 8.12.2  Zone marker heatmap with cluster annotation ----
# ==================================================================

message("\n---- 8.12.2 Zone marker heatmap (cluster annotation) ----")

sel_ZG_8 <- pick_best_row_per_symbol(ZG_markers, zmat_8, protein_annot_filt)
sel_ZF_8 <- pick_best_row_per_symbol(ZF_markers, zmat_8, protein_annot_filt)
sel_ZR_8 <- pick_best_row_per_symbol(ZR_markers, zmat_8, protein_annot_filt)
sel_all_8 <- c(sel_ZG_8, sel_ZF_8, sel_ZR_8)

if (length(sel_all_8) > 0) {
  zone_hm_mat <- zmat_8[sel_all_8, , drop = FALSE]
  rownames(zone_hm_mat) <- names(sel_all_8)
  
  ann_row_zone <- data.frame(
    Zone = factor(
      c(rep("ZG", length(sel_ZG_8)), rep("ZF", length(sel_ZF_8)), rep("ZR", length(sel_ZR_8))),
      levels = c("ZG", "ZF", "ZR")),
    row.names = names(sel_all_8)
  )
  
  ann_col_zone <- data.frame(
    Cluster   = pheno_t$Cluster_CCP,
    Diagnosis = pheno_t$Dx3,
    row.names = pheno_t$.sample_id
  )
  
  zone_ann_colors <- list(
    Zone      = c(ZG = "grey30", ZF = "grey60", ZR = "grey80"),
    Cluster   = cluster_pal,
    Diagnosis = dx_pal[levels(pheno_t$Dx3)[levels(pheno_t$Dx3) %in% names(dx_pal)]]
  )
  
  pheatmap(
    zone_hm_mat,
    scale             = "none",
    cluster_rows      = FALSE,
    cluster_cols      = TRUE,
    clustering_method = "ward.D2",
    annotation_row    = ann_row_zone,
    annotation_col    = ann_col_zone,
    annotation_colors = zone_ann_colors,
    show_colnames     = FALSE,
    fontsize_row      = 7,
    main              = "Zone marker panel (ZG/ZF/ZR) — clustered by proteome cluster"
  )
} else {
  message("No zone markers found in matrix; skipping heatmap.")
}

# ==================================================================
# ---- 8.12.3  Zone composition (ternary) by cluster ----
# ==================================================================

message("\n---- 8.12.3 Zone composition + ternary by cluster ----")

sel_ZG_8c <- pick_best_row_per_symbol(ZG_markers, zmat_8, protein_annot_filt)
sel_ZF_8c <- pick_best_row_per_symbol(ZF_markers, zmat_8, protein_annot_filt)
sel_ZR_8c <- pick_best_row_per_symbol(ZR_markers, zmat_8, protein_annot_filt)

if (length(sel_ZG_8c) >= 1 && length(sel_ZF_8c) >= 1 && length(sel_ZR_8c) >= 1) {
  
  ZG_s8 <- score_from_selected_rows(sel_ZG_8c, zmat_8)
  ZF_s8 <- score_from_selected_rows(sel_ZF_8c, zmat_8)
  ZR_s8 <- score_from_selected_rows(sel_ZR_8c, zmat_8)
  
  zone_comp_8 <- tibble::tibble(
    Sample = colnames(zmat_8),
    ZG = as.numeric(ZG_s8),
    ZF = as.numeric(ZF_s8),
    ZR = as.numeric(ZR_s8)
  ) %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                     by = c("Sample" = ".sample_id"))
  
  # Softmax proportions (NA-tolerant, from 7.4)
  zone_comp_8 <- zone_comp_8 %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      low = min(c(ZG, ZF, ZR)[is.finite(c(ZG, ZF, ZR))], na.rm = TRUE) - 10,
      ZG2 = ifelse(is.finite(ZG), ZG, low),
      ZF2 = ifelse(is.finite(ZF), ZF, low),
      ZR2 = ifelse(is.finite(ZR), ZR, low),
      m   = max(c(ZG2, ZF2, ZR2)),
      eZG = exp(ZG2 - m), eZF = exp(ZF2 - m), eZR = exp(ZR2 - m),
      den = eZG + eZF + eZR,
      pZG = eZG / den, pZF = eZF / den, pZR = eZR / den
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(Sample, Cluster_CCP, Dx3, pZG, pZF, pZR)
  
  write.csv(zone_comp_8,
            file.path(OUTDIR, paste0("Zone_composition_by_cluster_k", CHOSEN_K, ".csv")),
            row.names = FALSE)
  
  # Stacked composition plot ordered by ZF, labeled by cluster
  sample_levels_8 <- zone_comp_8 %>%
    dplyr::arrange(Cluster_CCP, dplyr::desc(pZF)) %>%
    dplyr::pull(Sample)
  
  # Create labels: Cluster_index
  label_df_8 <- zone_comp_8 %>%
    dplyr::mutate(Sample = factor(Sample, levels = sample_levels_8)) %>%
    dplyr::arrange(Sample) %>%
    dplyr::group_by(Cluster_CCP) %>%
    dplyr::mutate(idx = dplyr::row_number()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(Cl_label = paste0(as.character(Cluster_CCP), "_",
                                    sprintf("%02d", idx)))
  label_map_8 <- setNames(label_df_8$Cl_label, as.character(label_df_8$Sample))
  
  zone_comp_long_8 <- zone_comp_8 %>%
    tidyr::pivot_longer(cols = c(pZG, pZF, pZR), names_to = "Zone", values_to = "Prop") %>%
    dplyr::mutate(Zone = dplyr::recode(Zone, pZG = "ZG", pZF = "ZF", pZR = "ZR"))
  
  print(
    ggplot(zone_comp_long_8,
           aes(x = factor(Sample, levels = sample_levels_8), y = Prop, fill = Zone)) +
      geom_col(width = 0.9) +
      coord_flip() +
      scale_x_discrete(labels = label_map_8) +
      theme_minimal() +
      labs(title = paste0("Zone composition per sample (ordered by cluster, k = ",
                          CHOSEN_K, ")"),
           x = "", y = "Proportion") +
      theme(panel.grid.minor = element_blank(),
            axis.text.y = element_text(size = 5))
  )
  
  # Ternary plot colored by cluster
  suppressPackageStartupMessages(library(ggtern))
  
  tern_df_8 <- zone_comp_8 %>% dplyr::filter(!is.na(Cluster_CCP))
  
  if (nrow(tern_df_8) > 0) {
    print(
      ggtern::ggtern(tern_df_8, aes(x = pZG, y = pZF, z = pZR,
                                    color = Cluster_CCP)) +
        geom_point(size = 2.5, alpha = 0.85) +
        scale_color_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = paste0("Ternary: ZG/ZF/ZR composition by proteome cluster (k = ",
                            CHOSEN_K, ")"),
             color = "Cluster")
    )
    
    # Also show ternary with cluster as color + diagnosis as shape
    print(
      ggtern::ggtern(tern_df_8, aes(x = pZG, y = pZF, z = pZR,
                                    color = Cluster_CCP, shape = Dx3)) +
        geom_point(size = 2.5, alpha = 0.85) +
        scale_color_manual(values = cluster_pal) +
        scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                           na.value = 4) +
        theme_minimal() +
        labs(title = paste0("Ternary: ZG/ZF/ZR (cluster + diagnosis, k = ",
                            CHOSEN_K, ")"),
             color = "Cluster", shape = "Diagnosis")
    )
  } else {
    message("No samples with cluster assignment for ternary plot.")
  }
  
} else {
  message("WARNING: Cannot compute 3-zone composition by cluster: ",
          "at least one zone has 0 detected markers.")
}

message("\n---- Section 8.12 complete ----")

# ==========================================================
# ---- 8.13  Minimal IHC marker panel for cluster assignment ----
# ==========================================================
#
# Goal: identify a small set of proteins (5–20) that can reliably
# classify tumours into their proteome cluster, suitable for an
# IHC-based diagnostic panel.
#
# Strategy:
#   8.13.1  Candidate pool from limma one-vs-rest results
#   8.13.2  Greedy forward selection (LOO-CV nearest centroid)
#   8.13.3  Evaluate final panel (confusion matrix, accuracy)
#   8.13.4  Permutation test for significance
#   8.13.5  Visualise: heatmap, PCA, individual protein plots
#

message("\n======== Section 8.13: Minimal IHC marker panel ========\n")

# ---- 8.13.0  Settings ----
# MIN_PANEL_SIZE — minimum number of proteins in the final panel
# MAX_PANEL_SIZE — forward selection stops after this many proteins
# N_PERM         — number of label permutations for the significance test;
#                   1000 is adequate for a quick estimate (p ≥ 0.001)
MIN_PANEL_SIZE <-  5   # minimum panel size to consider
MAX_PANEL_SIZE <- 20   # maximum panel size
N_PERM         <- 1000 # permutations for significance testing

# ---- 8.13.1  Build candidate protein pool ----
message("---- 8.13.1 Building candidate protein pool ----")

# From each cluster's one-vs-rest limma results, take proteins that are
# significantly UP in that cluster (logFC > 0, FDR < 0.05).
# We want proteins that are POSITIVE markers (high in cluster = present by IHC).

# Build the candidate pool from significantly upregulated markers per cluster.
# Only positive markers (logFC > 0.5, FDR < 0.05) are considered, because IHC
# typically detects protein PRESENCE (high expression), not absence.
# Up to 50 candidates per cluster ensures breadth while keeping computation feasible.
candidate_pool <- bind_rows(lapply(names(cluster_marker_tables), function(cl) {
  tt <- cluster_marker_tables[[cl]]
  tt %>%
    filter(adj.P.Val < 0.05, logFC > 0.5,
           !is.na(SYMBOL), SYMBOL != "",
           ProteinID %in% rownames(expr_log2_t)) %>%
    arrange(adj.P.Val, desc(logFC)) %>%
    slice_head(n = 50) %>%  # top 50 per cluster as candidates
    mutate(MarkerOf = cl) %>%
    dplyr::select(ProteinID, SYMBOL, logFC, adj.P.Val, t, MarkerOf)
}))

# When a protein is significant in multiple clusters' one-vs-rest tests,
# assign it to the cluster where it shows the strongest differential expression.
# This prevents the same protein from being "double-counted" across clusters.
candidate_pool <- candidate_pool %>%
  dplyr::group_by(ProteinID) %>%
  dplyr::slice_max(abs(logFC), n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

message("Candidate pool: ", nrow(candidate_pool), " proteins across ",
        dplyr::n_distinct(candidate_pool$MarkerOf), " clusters")

# ---- Expression matrix for candidates (log2, tumor-only) ----
# Impute NA with row median for classification (simple, robust)
# Prepare the candidate expression matrix for classification.
# NAs are imputed with the row median (per protein) — a simple, robust strategy
# that avoids dropping samples or proteins with occasional missing values.
cand_mat <- expr_log2_t[candidate_pool$ProteinID, , drop = FALSE]
for (i in seq_len(nrow(cand_mat))) {
  na_idx <- is.na(cand_mat[i, ])
  if (any(na_idx)) cand_mat[i, na_idx] <- median(cand_mat[i, !na_idx], na.rm = TRUE)
}

# True cluster labels (aligned with columns)
true_labels <- pheno_t$Cluster_CCP
names(true_labels) <- pheno_t$.sample_id
true_labels <- true_labels[colnames(cand_mat)]

# ---- 8.13.2  Nearest centroid classifier + greedy forward selection ----
message("\n---- 8.13.2 Greedy forward selection (LOO-CV nearest centroid) ----")

# Nearest centroid: for each sample, compute distance to each cluster centroid
# (mean expression of panel proteins in that cluster), predict closest.
# loocv_nearest_centroid()
#   Leave-one-out cross-validated nearest-centroid classifier.
#   For each held-out sample, compute Euclidean distance to each
#   cluster centroid (mean expression) and predict the closest.
loocv_nearest_centroid <- function(mat, labels) {
  n <- ncol(mat)
  n_feat <- nrow(mat)
  preds <- character(n)
  
  for (i in seq_len(n)) {
    # Leave one out
    train_mat    <- mat[, -i, drop = FALSE]
    train_labels <- labels[-i]
    test_vec     <- mat[, i]
    
    # Compute centroids per cluster (always as matrix: features × clusters)
    centroid_list <- lapply(levels(labels), function(cl) {
      idx <- which(train_labels == cl)
      if (length(idx) == 0) return(rep(NA, n_feat))
      rowMeans(train_mat[, idx, drop = FALSE], na.rm = TRUE)
    })
    centroids <- do.call(cbind, centroid_list)
    colnames(centroids) <- levels(labels)
    if (!is.matrix(centroids)) centroids <- matrix(centroids, nrow = n_feat)
    
    # Euclidean distance to each centroid
    dists <- colSums((centroids - as.numeric(test_vec))^2)
    dists <- sqrt(dists)
    names(dists) <- levels(labels)
    preds[i] <- names(which.min(dists))
  }
  
  preds
}

# Pre-rank candidates by decreasing |t-statistic| so that the greedy
# forward selection explores the most discriminative proteins first.
# This substantially speeds up convergence to a near-optimal panel.
candidate_pool <- candidate_pool %>% dplyr::arrange(desc(abs(t)))

# Greedy forward selection algorithm:
#   At each step, try adding every remaining candidate protein to the current panel.
#   Keep the one that yields the highest LOO-CV accuracy (nearest centroid classifier).
#   Stop when MAX_PANEL_SIZE is reached or accuracy hits 100%.
selected_ids   <- character(0)
selected_syms  <- character(0)
accuracy_trace <- numeric(0)

remaining <- candidate_pool$ProteinID

message("Running forward selection (up to ", MAX_PANEL_SIZE, " proteins)...")

for (step in seq_len(MAX_PANEL_SIZE)) {
  best_acc  <- -1
  best_id   <- NULL
  best_sym  <- NULL
  
  for (cand_id in remaining) {
    test_ids <- c(selected_ids, cand_id)
    test_mat <- cand_mat[test_ids, , drop = FALSE]
    preds    <- loocv_nearest_centroid(test_mat, true_labels)
    acc      <- mean(preds == as.character(true_labels))
    
    if (acc > best_acc) {
      best_acc <- acc
      best_id  <- cand_id
      best_sym <- candidate_pool$SYMBOL[candidate_pool$ProteinID == cand_id]
    }
  }
  
  if (is.null(best_id)) break
  
  selected_ids  <- c(selected_ids, best_id)
  selected_syms <- c(selected_syms, best_sym)
  remaining     <- setdiff(remaining, best_id)
  accuracy_trace <- c(accuracy_trace, best_acc)
  
  message("  Step ", step, ": + ", best_sym, " (", best_id,
          ") → LOO-CV accuracy = ", round(best_acc * 100, 1), "%")
  
  # Stop early if perfect
  if (best_acc >= 1.0) break
}

# Select the smallest panel that achieves at least 95% of the maximum
# observed LOO-CV accuracy.  This avoids over-fitting to a specific panel
# size and favours parsimony (fewer IHC stains = more practical diagnostic panel).
max_acc <- max(accuracy_trace)
threshold_acc <- max_acc * 0.95

optimal_size <- which(accuracy_trace >= threshold_acc)[1]
optimal_size <- max(optimal_size, MIN_PANEL_SIZE)
optimal_size <- min(optimal_size, length(selected_ids))

final_panel_ids  <- selected_ids[1:optimal_size]
final_panel_syms <- selected_syms[1:optimal_size]

message("\nOptimal panel size: ", optimal_size, " proteins")
message("Panel: ", paste(final_panel_syms, collapse = ", "))
message("LOO-CV accuracy at this panel: ",
        round(accuracy_trace[optimal_size] * 100, 1), "%")

# ---- 8.13.3  Final panel evaluation ----
message("\n---- 8.13.3 Final panel evaluation ----")

final_mat <- cand_mat[final_panel_ids, , drop = FALSE]
final_preds <- loocv_nearest_centroid(final_mat, true_labels)
final_acc <- mean(final_preds == as.character(true_labels))

# Confusion matrix
conf_mat <- table(Predicted = factor(final_preds, levels = levels(true_labels)),
                  Actual    = true_labels)
message("\nConfusion matrix (LOO-CV):")
print(conf_mat)

# Per-cluster sensitivity/specificity
for (cl in levels(true_labels)) {
  tp <- conf_mat[cl, cl]
  fn <- sum(conf_mat[, cl]) - tp
  fp <- sum(conf_mat[cl, ]) - tp
  tn <- sum(conf_mat) - tp - fn - fp
  sens <- tp / (tp + fn)
  spec <- tn / (tn + fp)
  message(cl, ": sensitivity = ", round(sens * 100, 1),
          "%, specificity = ", round(spec * 100, 1), "%")
}

# Accuracy trace plot
acc_trace_df <- data.frame(
  N_proteins = seq_along(accuracy_trace),
  Accuracy   = accuracy_trace,
  Symbol     = selected_syms[seq_along(accuracy_trace)]
)

print(
  ggplot(acc_trace_df, aes(x = N_proteins, y = Accuracy * 100)) +
    geom_line(linewidth = 0.8, color = "steelblue") +
    geom_point(size = 2.5, color = "steelblue") +
    geom_vline(xintercept = optimal_size, linetype = "dashed", color = "red") +
    annotate("text", x = optimal_size + 0.5, y = min(accuracy_trace) * 100,
             label = paste0("Selected: ", optimal_size),
             hjust = 0, color = "red", size = 3.5) +
    ggrepel::geom_text_repel(aes(label = Symbol), size = 2.5, max.overlaps = 15,
                             direction = "y", nudge_x = 0.3) +
    theme_minimal() +
    labs(title = "Forward selection: LOO-CV accuracy vs panel size",
         x = "Number of proteins in panel", y = "LOO-CV accuracy (%)") +
    scale_x_continuous(breaks = seq_along(accuracy_trace)) +
    ylim(c(max(0, min(accuracy_trace * 100) - 5), 102))
)

# ---- 8.13.4  Permutation test ----
message("\n---- 8.13.4 Permutation test (", N_PERM, " permutations) ----")

set.seed(42)
# Permutation test: shuffle cluster labels and re-run LOO-CV classification
# N_PERM times to establish a null distribution of accuracies.  The empirical
# p-value is the fraction of permutations achieving accuracy ≥ observed.
# Adding 1 to numerator and denominator provides a conservative correction.
perm_acc <- numeric(N_PERM)

for (p in seq_len(N_PERM)) {
  perm_labels <- sample(true_labels)  # shuffle labels
  perm_preds  <- loocv_nearest_centroid(final_mat, perm_labels)
  perm_acc[p] <- mean(perm_preds == as.character(perm_labels))
}

perm_p <- (sum(perm_acc >= final_acc) + 1) / (N_PERM + 1)

message("Observed LOO-CV accuracy: ", round(final_acc * 100, 1), "%")
message("Permutation null (mean):  ", round(mean(perm_acc) * 100, 1), "%")
message("Permutation p-value:      ", signif(perm_p, 4))

# Permutation distribution plot
print(
  ggplot(data.frame(Accuracy = perm_acc * 100), aes(x = Accuracy)) +
    geom_histogram(bins = 40, fill = "grey70", color = "grey40") +
    geom_vline(xintercept = final_acc * 100, color = "red",
               linewidth = 1, linetype = "solid") +
    annotate("text", x = final_acc * 100, y = Inf,
             label = paste0("Observed: ", round(final_acc * 100, 1),
                            "%\np = ", signif(perm_p, 3)),
             hjust = -0.1, vjust = 2, color = "red", size = 3.5) +
    theme_minimal() +
    labs(title = paste0("Permutation test (", N_PERM, " permutations, ",
                        optimal_size, "-protein panel)"),
         x = "LOO-CV accuracy (%)", y = "Count")
)

# ---- 8.13.5  Visualise the minimal panel ----
message("\n---- 8.13.5 Visualize minimal panel ----")

# Heatmap of minimal panel proteins
panel_z <- z_t[final_panel_ids, , drop = FALSE]
rownames(panel_z) <- final_panel_syms

ann_col_panel <- data.frame(
  Cluster   = pheno_t$Cluster_CCP,
  Diagnosis = pheno_t$Dx3,
  row.names = pheno_t$.sample_id
)

# Row annotation: which cluster each marker was selected for
panel_marker_of <- candidate_pool$MarkerOf[match(final_panel_ids, candidate_pool$ProteinID)]
ann_row_panel <- data.frame(
  MarkerOf = factor(panel_marker_of, levels = cluster_levels),
  row.names = final_panel_syms
)

panel_ann_colors <- list(
  Cluster   = cluster_pal,
  Diagnosis = dx_pal[levels(pheno_t$Dx3)[levels(pheno_t$Dx3) %in% names(dx_pal)]],
  MarkerOf  = cluster_pal
)

lims_p <- quantile(panel_z, probs = c(0.01, 0.99), na.rm = TRUE)
breaks_p <- seq(lims_p[1], lims_p[2], length.out = 101)
hm_cols_p <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100)

pheatmap(
  panel_z,
  scale              = "none",
  cluster_rows       = FALSE,
  cluster_cols       = TRUE,
  clustering_method  = "ward.D2",
  annotation_col     = ann_col_panel,
  annotation_row     = ann_row_panel,
  annotation_colors  = panel_ann_colors,
  show_colnames      = FALSE,
  fontsize_row       = 9,
  breaks             = breaks_p,
  color              = hm_cols_p,
  main               = paste0("Minimal IHC panel (", optimal_size,
                              " proteins, LOO-CV acc = ",
                              round(final_acc * 100, 1), "%, perm p = ",
                              signif(perm_p, 3), ")")
)

# PCA of just the minimal panel
pca_panel <- prcomp(t(final_mat), scale. = TRUE)
pca_panel_ve <- round(100 * summary(pca_panel)$importance[2, 1:2], 1)
pca_panel_df <- as.data.frame(pca_panel$x) %>%
  tibble::rownames_to_column("Sample") %>%
  dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                   by = c("Sample" = ".sample_id"))

print(
  ggplot(pca_panel_df, aes(x = PC1, y = PC2,
                           color = Cluster_CCP, shape = Dx3)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = cluster_pal) +
    scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                       na.value = 4) +
    theme_minimal() +
    labs(x = paste0("PC1 (", pca_panel_ve[1], "%)"),
         y = paste0("PC2 (", pca_panel_ve[2], "%)"),
         color = "Cluster", shape = "Diagnosis",
         title = paste0("PCA of minimal ", optimal_size, "-protein IHC panel"))
)

# UMAP of just the minimal panel
set.seed(42)
umap_panel <- umap(t(final_mat))
umap_panel_df <- as.data.frame(umap_panel$layout)
colnames(umap_panel_df) <- c("UMAP1", "UMAP2")
umap_panel_df <- umap_panel_df %>%
  tibble::rownames_to_column("Sample") %>%
  dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                   by = c("Sample" = ".sample_id"))

print(
  ggplot(umap_panel_df, aes(x = UMAP1, y = UMAP2,
                            color = Cluster_CCP, shape = Dx3)) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = cluster_pal) +
    scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                       na.value = 4) +
    theme_minimal() +
    labs(color = "Cluster", shape = "Diagnosis",
         title = paste0("UMAP of minimal ", optimal_size, "-protein IHC panel"))
)

# Individual protein violin plots for the panel
for (i in seq_along(final_panel_ids)) {
  sym <- final_panel_syms[i]
  pid <- final_panel_ids[i]
  marker_cl <- panel_marker_of[i]
  
  prot_vec <- as.numeric(expr_log2_t[pid, ])
  names(prot_vec) <- colnames(expr_log2_t)
  
  prot_df <- tibble::tibble(
    Sample     = names(prot_vec),
    Expression = prot_vec
  ) %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP),
                     by = c("Sample" = ".sample_id"))
  
  kw_p <- tryCatch({
    kw <- kruskal.test(Expression ~ Cluster_CCP, data = prot_df)
    signif(kw$p.value, 3)
  }, error = function(e) NA)
  
  print(
    ggplot(prot_df, aes(x = Cluster_CCP, y = Expression, fill = Cluster_CCP)) +
      geom_violin(alpha = 0.4, linewidth = 0.4) +
      geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
      scale_fill_manual(values = cluster_pal) +
      theme_minimal() +
      labs(title = paste0(sym, " (marker of ", marker_cl, ", KW p = ", kw_p, ")"),
           x = "", y = "Expression (log2)") +
      theme(legend.position = "none",
            plot.title = element_text(hjust = 0.5, size = 11))
  )
}

# ---- Save panel results to CSV ----
panel_summary <- data.frame(
  Rank      = seq_along(final_panel_ids),
  ProteinID = final_panel_ids,
  Symbol    = final_panel_syms,
  MarkerOf  = panel_marker_of,
  logFC     = candidate_pool$logFC[match(final_panel_ids, candidate_pool$ProteinID)],
  adj.P.Val = candidate_pool$adj.P.Val[match(final_panel_ids, candidate_pool$ProteinID)],
  stringsAsFactors = FALSE
)

write.csv(panel_summary,
          file.path(OUTDIR, paste0("IHC_panel_", optimal_size, "proteins_k",
                                   CHOSEN_K, ".csv")),
          row.names = FALSE)

write.csv(acc_trace_df,
          file.path(OUTDIR, paste0("IHC_panel_forward_selection_trace_k",
                                   CHOSEN_K, ".csv")),
          row.names = FALSE)

perm_summary <- data.frame(
  Panel_size       = optimal_size,
  LOO_CV_accuracy  = round(final_acc, 4),
  Perm_mean_acc    = round(mean(perm_acc), 4),
  Perm_sd_acc      = round(sd(perm_acc), 4),
  Perm_p_value     = perm_p,
  N_permutations   = N_PERM
)
write.csv(perm_summary,
          file.path(OUTDIR, paste0("IHC_panel_permutation_test_k",
                                   CHOSEN_K, ".csv")),
          row.names = FALSE)

write.csv(as.data.frame.matrix(conf_mat),
          file.path(OUTDIR, paste0("IHC_panel_confusion_matrix_k",
                                   CHOSEN_K, ".csv")),
          row.names = TRUE)

message("\n======== Section 8.13 complete ========")
message("Minimal IHC panel: ", optimal_size, " proteins")
message("Panel proteins: ", paste(final_panel_syms, collapse = ", "))
message("LOO-CV accuracy: ", round(final_acc * 100, 1), "%")
message("Permutation p = ", signif(perm_p, 4))

# ---- Save final cluster assignments ----
cluster_final <- pheno_t %>%
  dplyr::select(.sample_id, Dx3, Cluster_CCP) %>%
  left_join(sil_df, by = c(".sample_id" = "Sample"))

write.csv(cluster_final,
          file.path(OUTDIR, paste0("Cluster_assignments_k", CHOSEN_K, "_final.csv")),
          row.names = FALSE)


############################################################
##                                                        ##
##  SECTION 9 — TRANSLATIONAL & THERAPEUTIC ANALYSES      ##
##                                                        ##
############################################################
#
# This section leverages the proteome data from Sections 6–8 to address
# clinically translatable questions specific to paediatric ACT:
#
#   9.1   Drug repurposing via MSigDB perturbation signatures (CMap proxy)
#   9.2   Druggable proteome analysis (curated druggable target classes)
#   9.3   Kinase activity inference from expression data
#   9.4   Fetal vs adult adrenal cortex signature scoring
#   9.5   IGF2 / IGF1R pathway deep-dive
#   9.6   Wnt / β-catenin pathway activity
#   9.7   TP53 pathway status from the proteome
#   9.8   Immune microenvironment estimation
#   9.9   Metabolic vulnerability analysis
#   9.10  Prognostic protein risk score (penalised Cox model)
#
# Prerequisites (objects from earlier sections):
#   results, geneList_tn       — tumor-vs-normal DE & ranked list (Sec 6)
#   pheno_t, pheno_a           — phenotype tables (Sec 7/8)
#   expr_log2, expr_log2_t     — log2 expression matrices
#   z_score_normalized_data, z_t — z-score matrices
#   protein_annot_filt         — ProteinID ↔ SYMBOL annotation
#   cluster_marker_tables      — per-cluster limma results (Sec 8.7)
#   cluster_levels, cluster_pal, CHOSEN_K — cluster info (Sec 8)
#   fit2                       — limma fit tumor-vs-normal (Sec 6.4)
#   fit_clust2                 — limma fit cluster one-vs-rest (Sec 8.7)
#   surv_df, os_valid          — survival data (Sec 8.9)
#   sym2entrez()               — SYMBOL → ENTREZ mapping helper (Sec 6.6)
#   score_markers(), pick_best_row_per_symbol() — zone scoring helpers (Sec 7.4)
#   OUTDIR                     — output directory

message("\n",
        strrep("#", 60), "\n",
        "##  SECTION 9 — TRANSLATIONAL & THERAPEUTIC ANALYSES  ##\n",
        strrep("#", 60), "\n")

# ---- Section 9 output subdirectory ----
SEC9_DIR <- file.path(OUTDIR, "Section9_translational")
dir.create(SEC9_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Additional packages for Section 9 ----
# glmnet is needed for the LASSO Cox model in 9.10.
# If not installed, the subsection will be skipped gracefully.
glmnet_available <- requireNamespace("glmnet", quietly = TRUE)
if (glmnet_available) {
  suppressPackageStartupMessages(library(glmnet))
} else {
  message("NOTE: 'glmnet' not installed — Section 9.10 (LASSO Cox) will be skipped.\n",
          "Install with: install.packages('glmnet')")
}


# ==========================================================
# ---- 9.1  Drug repurposing via perturbation signatures ----
# ==========================================================
#
# Rationale:  The Connectivity Map (CMap / LINCS L1000) identifies
# drugs whose expression signature is anti-correlated with a disease
# signature — i.e., drugs that might "reverse" the tumour programme.
#
# Because CMap requires a live API or the signatureSearch pre-built
# database, we use a CMap-equivalent approach via MSigDB C2:CGP,
# which contains thousands of perturbation signatures including many
# drug-treatment experiments.  We run GSEA with the tumor-vs-normal
# ranked gene list against these signatures.  NEGATIVELY enriched
# drug-treatment signatures suggest compounds whose effects oppose
# the tumour programme — i.e., candidate therapeutics.
#
# In addition, we score cluster-specific signatures against the same
# drug-perturbation database to find subtype-selective candidates.

message("\n---- 9.1 Drug repurposing via perturbation signatures ----")

# 9.1.1  Global (tumor vs normal) drug signature screen
#
# Load C2:CGP (chemical/genetic perturbations) — already used in Sec 6.7
# but reloaded here for clarity and self-containedness.
c2_cgp_9 <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP")
cgp_t2g_9 <- c2_cgp_9 %>% dplyr::select(gs_name, gene_symbol)

# Filter for drug-related gene sets (names typically contain treatment keywords)
drug_keywords <- c("_TREATED_", "_TREATMENT_", "_DRUG_", "_DOX_", "_CISPLATIN_",
                   "_DOXORUBICIN_", "_TAMOXIFEN_", "_MITOTANE_", "_IMATINIB_",
                   "_SORAFENIB_", "_SUNITINIB_", "_EVEROLIMUS_", "_TEMSIROLIMUS_",
                   "_RAPAMYCIN_", "_INHIBIT_", "_RESISTANCE_", "_SENSITIVE_",
                   "_CHEMO_", "_5FU_", "_PACLITAXEL_", "_CARBOPLATIN_",
                   "_ETOPOSIDE_", "_VINCRISTINE_", "_TOPOTECAN_",
                   "_DASATINIB_", "_NILOTINIB_", "_ERLOTINIB_", "_LAPATINIB_",
                   "_LINSITINIB_", "_FIGITUMUMAB_", "_CRIZOTINIB_",
                   "_VORINOSTAT_", "_DECITABINE_", "_AZACITIDINE_",
                   "_TRICHOSTATIN_", "_VALPROIC_", "_ENTINOSTAT_",
                   "_NUTLIN_", "_MDM2_", "_DOXO_", "_ETP_",
                   "_UP$", "_DN$", "_REVERSAL_")

drug_pattern <- paste(drug_keywords, collapse = "|")
drug_sets <- cgp_t2g_9 %>%
  dplyr::filter(grepl(drug_pattern, gs_name, ignore.case = TRUE))

n_drug_sets <- dplyr::n_distinct(drug_sets$gs_name)
message("Drug-related gene sets in C2:CGP: ", n_drug_sets)

# Run GSEA with the full CGP collection (drug + non-drug; broader is better for FDR)
gsea_cgp_drugs <- tryCatch({
  clusterProfiler::GSEA(
    geneList      = geneList_tn,
    TERM2GENE     = cgp_t2g_9,
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 500,
    eps           = 1e-10,
    verbose       = FALSE
  )
}, error = function(e) { message("GSEA C2:CGP (drug screen) failed: ", e$message); NULL })

if (!is.null(gsea_cgp_drugs) && nrow(as.data.frame(gsea_cgp_drugs)) > 0) {
  
  cgp_df <- as.data.frame(gsea_cgp_drugs)
  
  # Focus on negatively enriched drug sets — these have expression profiles
  # that are OPPOSITE to the tumor signature, i.e., potential therapeutics
  drug_hits <- cgp_df %>%
    dplyr::filter(grepl(drug_pattern, ID, ignore.case = TRUE)) %>%
    dplyr::arrange(NES)  # most negative first = strongest reversal
  
  # Also collect positively enriched drug-resistance signatures
  # (positive NES = tumour resembles drug-resistant state)
  resistance_hits <- cgp_df %>%
    dplyr::filter(grepl("RESISTANCE|RESISTANT", ID, ignore.case = TRUE)) %>%
    dplyr::filter(NES > 0, p.adjust < 0.05) %>%
    dplyr::arrange(desc(NES))
  
  write.csv(drug_hits,
            file.path(SEC9_DIR, "9.1_drug_repurposing_CGP_drug_hits.csv"),
            row.names = FALSE)
  write.csv(resistance_hits,
            file.path(SEC9_DIR, "9.1_drug_resistance_signatures.csv"),
            row.names = FALSE)
  
  message("Drug-reversal candidates (NES < 0, padj < 0.05): ",
          sum(drug_hits$NES < 0 & drug_hits$p.adjust < 0.05, na.rm = TRUE))
  message("Drug-resistance matches (NES > 0, padj < 0.05): ",
          nrow(resistance_hits))
  
  # Visualisation: top 15 reversal + top 15 resistance candidates
  top_reversal <- drug_hits %>%
    dplyr::filter(p.adjust < 0.25) %>%
    dplyr::slice_head(n = 15)
  
  top_resistance <- resistance_hits %>%
    dplyr::slice_head(n = 15)
  
  plot_df <- dplyr::bind_rows(
    top_reversal %>% dplyr::mutate(Category = "Reversal\n(potential drug)"),
    top_resistance %>% dplyr::mutate(Category = "Resistance\n(tumour resembles)")
  ) %>%
    dplyr::mutate(
      short_name = gsub("^.*?_", "", ID),
      short_name = substr(short_name, 1, 50)
    )
  
  if (nrow(plot_df) > 0) {
    print(
      ggplot(plot_df, aes(x = NES, y = reorder(short_name, NES), fill = Category)) +
        geom_col(alpha = 0.8) +
        scale_fill_manual(values = c("Reversal\n(potential drug)" = "steelblue",
                                     "Resistance\n(tumour resembles)" = "firebrick")) +
        geom_vline(xintercept = 0, linetype = "dashed") +
        theme_minimal() +
        labs(title = "Drug repurposing: CGP perturbation signatures vs tumour programme",
             subtitle = "Reversal = drug opposes tumour signature; Resistance = tumour matches resistant state",
             x = "Normalised Enrichment Score (NES)", y = "", fill = "") +
        theme(legend.position = "top", axis.text.y = element_text(size = 7))
    )
  }
} else {
  message("No significant CGP GSEA results for drug repurposing screen.")
}

# 9.1.2  Cluster-specific drug signature screen
# For each proteome cluster, run the same GSEA against CGP to identify
# subtype-selective drug candidates.

message("\n---- 9.1.2 Cluster-specific drug repurposing ----")

cluster_drug_summary <- list()

for (cl in cluster_levels) {
  tt_cl <- cluster_marker_tables[[cl]]
  
  # Build ranked gene list from one-vs-rest t-statistics
  gl_cl <- tt_cl %>%
    dplyr::filter(!is.na(SYMBOL), SYMBOL != "", is.finite(t)) %>%
    dplyr::mutate(SYMBOL = as.character(SYMBOL), t = as.numeric(t))
  
  gl_vec <- gl_cl$t
  names(gl_vec) <- gl_cl$SYMBOL
  gl_vec <- gl_vec[order(abs(gl_vec), decreasing = TRUE)]
  gl_vec <- gl_vec[!duplicated(names(gl_vec))]
  gl_vec <- sort(gl_vec, decreasing = TRUE)
  
  gsea_cl <- tryCatch({
    clusterProfiler::GSEA(
      geneList      = gl_vec,
      TERM2GENE     = cgp_t2g_9,
      pAdjustMethod = "BH",
      minGSSize     = 10,
      maxGSSize     = 500,
      eps           = 1e-10,
      verbose       = FALSE
    )
  }, error = function(e) { message(cl, " GSEA failed: ", e$message); NULL })
  
  if (!is.null(gsea_cl) && nrow(as.data.frame(gsea_cl)) > 0) {
    cl_df <- as.data.frame(gsea_cl) %>%
      dplyr::filter(grepl(drug_pattern, ID, ignore.case = TRUE)) %>%
      dplyr::mutate(Cluster = cl)
    
    cluster_drug_summary[[cl]] <- cl_df
    
    write.csv(cl_df,
              file.path(SEC9_DIR, paste0("9.1_drug_hits_", cl, ".csv")),
              row.names = FALSE)
    message(cl, ": ", sum(cl_df$NES < 0 & cl_df$p.adjust < 0.05, na.rm = TRUE),
            " reversal candidates (padj < 0.05)")
  }
}

if (length(cluster_drug_summary) > 0) {
  all_cl_drugs <- dplyr::bind_rows(cluster_drug_summary)
  write.csv(all_cl_drugs,
            file.path(SEC9_DIR, "9.1_drug_hits_all_clusters_combined.csv"),
            row.names = FALSE)
  
  # Summary heatmap: top 5 reversal candidates per cluster
  top5_per_cl <- all_cl_drugs %>%
    dplyr::filter(NES < 0, p.adjust < 0.25) %>%
    dplyr::group_by(Cluster) %>%
    dplyr::slice_min(NES, n = 5, with_ties = FALSE) %>%
    dplyr::ungroup()
  
  if (nrow(top5_per_cl) > 1) {
    # Create a NES matrix for heatmap
    nes_wide <- top5_per_cl %>%
      dplyr::select(ID, Cluster, NES) %>%
      tidyr::pivot_wider(names_from = Cluster, values_from = NES, values_fill = 0) %>%
      tibble::column_to_rownames("ID")
    
    if (ncol(nes_wide) >= 2 && nrow(nes_wide) >= 2) {
      pheatmap(
        as.matrix(nes_wide),
        scale            = "none",
        clustering_method = "ward.D2",
        color            = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
        main             = "Cluster-specific drug reversal candidates (NES)",
        fontsize_row     = 7,
        fontsize_col     = 10,
        angle_col        = 45
      )
    }
  }
}


# ==========================================================
# ---- 9.2  Druggable proteome analysis ----
# ==========================================================
#
# Map differentially expressed proteins (tumor vs normal) and
# cluster-specific markers to known druggable target categories.
# We use a curated classification of druggable protein families
# (kinases, receptors, ion channels, transporters, enzymes,
# nuclear receptors, GPCRs) based on established databases
# (DGIdb, ChEMBL, DrugBank, OpenTargets).

message("\n---- 9.2 Druggable proteome analysis ----")

# Curated druggable gene families
# Source: Hopkins & Groom 2002 (druggable genome), DGIdb categories,
# and established gene family classifications from HUGO/HGNC.
druggable_families <- list(
  
  # Kinases — targets of FDA-approved small-molecule inhibitors
  Kinase = c(
    # Receptor tyrosine kinases
    "EGFR", "ERBB2", "ERBB3", "ERBB4",      # ErbB family (erlotinib, lapatinib)
    "FGFR1", "FGFR2", "FGFR3", "FGFR4",     # FGFR family (erdafitinib)
    "PDGFRA", "PDGFRB",                       # PDGF receptors (imatinib)
    "KIT",                                     # c-Kit (imatinib, sunitinib)
    "FLT1", "KDR", "FLT4",                    # VEGF receptors (sunitinib, sorafenib)
    "MET", "AXL", "RET", "ALK", "ROS1",      # various RTKs
    "IGF1R", "INSR", "INSRR",                 # IGF/insulin receptors (linsitinib)
    "NTRK1", "NTRK2", "NTRK3",               # TRK (larotrectinib)
    # Non-receptor kinases
    "ABL1", "ABL2",                            # BCR-ABL (imatinib, dasatinib)
    "SRC", "YES1", "FYN", "LYN", "LCK",      # Src family (dasatinib)
    "JAK1", "JAK2", "JAK3", "TYK2",          # JAK family (ruxolitinib)
    "BRAF", "RAF1", "ARAF",                   # RAF family (vemurafenib, dabrafenib)
    "MAP2K1", "MAP2K2",                        # MEK (trametinib)
    "MAPK1", "MAPK3",                          # ERK
    "CDK1", "CDK2", "CDK4", "CDK6",          # CDKs (palbociclib, ribociclib)
    "CDK7", "CDK9",                            # transcriptional CDKs
    "AURKA", "AURKB",                          # Aurora kinases (alisertib)
    "PLK1", "PLK4",                            # Polo-like kinases
    "CHEK1", "CHEK2",                          # checkpoint kinases
    "WEE1", "ATR", "ATM",                     # DNA damage response kinases
    "MTOR", "PIK3CA", "PIK3CB", "PIK3CD",    # PI3K/mTOR (everolimus)
    "AKT1", "AKT2", "AKT3",                  # AKT (capivasertib)
    "PRKACA", "PRKACB"                         # PKA catalytic subunits
  ),
  
  # Nuclear hormone receptors — targets of endocrine therapy
  Nuclear_Receptor = c(
    "ESR1", "ESR2",                            # estrogen receptors (tamoxifen)
    "AR",                                      # androgen receptor (enzalutamide)
    "NR3C1",                                   # glucocorticoid receptor
    "NR3C2",                                   # mineralocorticoid receptor
    "PPARG", "PPARA", "PPARD",                # PPARs (pioglitazone)
    "NR1H4", "NR1H3",                         # FXR, LXR
    "VDR", "RARA", "RARB", "RARG",           # vitamin D & retinoic acid receptors
    "RXRA", "RXRB",                            # RXR (bexarotene)
    "NR5A1", "NR0B1"                          # SF-1, DAX1 — adrenal-specific
  ),
  
  # Epigenetic regulators — rapidly growing drug class
  Epigenetic = c(
    "HDAC1", "HDAC2", "HDAC3", "HDAC4",      # HDACs (vorinostat, panobinostat)
    "HDAC5", "HDAC6", "HDAC7", "HDAC8",
    "HDAC9", "HDAC10", "HDAC11",
    "KAT2A", "KAT2B", "KAT6A",               # histone acetyltransferases
    "EZH2",                                    # PRC2 methyltransferase (tazemetostat)
    "DNMT1", "DNMT3A", "DNMT3B",             # DNA methyltransferases (azacitidine)
    "KDM1A", "KDM5A", "KDM5B",               # histone demethylases
    "BRD2", "BRD3", "BRD4",                   # bromodomain (JQ1-class)
    "SMARCA4", "SMARCB1", "ARID1A",          # SWI/SNF (context-dependent targets)
    "PRMT1", "PRMT5",                          # protein arginine methyltransferases
    "IDH1", "IDH2"                             # isocitrate dehydrogenases (ivosidenib)
  ),
  
  # Cell-surface receptors & immune checkpoints
  Immune_Checkpoint = c(
    "CD274", "PDCD1LG2",                      # PD-L1, PD-L2 (atezolizumab)
    "PDCD1",                                   # PD-1 (pembrolizumab)
    "CTLA4",                                   # CTLA-4 (ipilimumab)
    "LAG3", "HAVCR2", "TIGIT",               # emerging checkpoints
    "CD47", "SIRPA",                           # "don't eat me" signal
    "IDO1", "TDO2"                            # tryptophan metabolism (epacadostat)
  ),
  
  # Proteasome & protein homeostasis
  Proteasome_Autophagy = c(
    "PSMB5", "PSMB8", "PSMB9",               # proteasome subunits (bortezomib)
    "PSMD1", "PSMD2",
    "USP7", "USP14",                           # deubiquitinases
    "UBA1",                                    # E1 ubiquitin (TAK-243)
    "BCL2", "BCL2L1", "MCL1",                # anti-apoptotic (venetoclax)
    "XIAP", "BIRC5"                           # IAP family
  ),
  
  # Transporters & channels (pharmacologically relevant)
  Transporter = c(
    "ABCB1", "ABCG2", "ABCC1",               # ABC efflux (drug resistance)
    "SLC7A11",                                 # xCT cystine/glutamate (erastin target)
    "SLC1A5", "SLC7A5",                        # amino acid transporters
    "SLC2A1", "SLC2A4",                        # glucose transporters
    "ATP1A1", "ATP1B1"                        # Na/K-ATPase (digoxin target)
  ),
  
  # Key signalling hubs with emerging therapeutics
  Signalling_Hub = c(
    "TP53", "MDM2", "MDM4",                   # p53 axis (nutlin-3, idasanutlin)
    "CTNNB1",                                  # β-catenin
    "NOTCH1", "NOTCH2",                        # Notch (gamma-secretase inhibitors)
    "SMO", "GLI1",                             # Hedgehog (vismodegib)
    "NRAS", "KRAS", "HRAS",                   # RAS (sotorasib for KRAS G12C)
    "MYC", "MYCN",                             # Myc (indirect targets)
    "TERT",                                    # telomerase
    "NFE2L2",                                  # NRF2
    "HIF1A", "EPAS1",                          # HIF (belzutifan)
    "STAT3", "STAT5A", "STAT5B"               # STAT (ruxolitinib via JAK)
  )
)

# Flatten all druggable targets into a lookup table
druggable_lookup <- dplyr::bind_rows(
  lapply(names(druggable_families), function(fam) {
    tibble(SYMBOL = druggable_families[[fam]], Family = fam)
  })
) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE)

message("Curated druggable target list: ", nrow(druggable_lookup), " proteins in ",
        length(druggable_families), " families")

# Map onto DE results (tumor vs normal)
de_druggable <- results %>%
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
  dplyr::inner_join(druggable_lookup, by = "SYMBOL") %>%
  dplyr::arrange(adj.P.Val)

de_druggable_sig <- de_druggable %>%
  dplyr::filter(adj.P.Val < DE_FDR, abs(logFC) > DE_LOGFC)

message("Druggable DE proteins (tumor vs normal): ",
        nrow(de_druggable_sig), " significant / ", nrow(de_druggable), " detected")

write.csv(de_druggable,
          file.path(SEC9_DIR, "9.2_druggable_proteome_all_detected.csv"),
          row.names = FALSE)
write.csv(de_druggable_sig,
          file.path(SEC9_DIR, "9.2_druggable_proteome_significant_DE.csv"),
          row.names = FALSE)

# Summary by family
family_summary <- de_druggable_sig %>%
  dplyr::group_by(Family) %>%
  dplyr::summarise(
    n_up   = sum(logFC > 0, na.rm = TRUE),
    n_down = sum(logFC < 0, na.rm = TRUE),
    genes_up   = paste(SYMBOL[logFC > 0], collapse = ", "),
    genes_down = paste(SYMBOL[logFC < 0], collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::mutate(n_total = n_up + n_down) %>%
  dplyr::arrange(desc(n_total))

write.csv(family_summary,
          file.path(SEC9_DIR, "9.2_druggable_family_summary.csv"),
          row.names = FALSE)

# Visualisation: volcano highlighting druggable targets
results_plot <- results %>%
  dplyr::filter(!is.na(SYMBOL)) %>%
  dplyr::left_join(druggable_lookup, by = "SYMBOL") %>%
  dplyr::mutate(
    is_druggable = !is.na(Family),
    is_sig       = adj.P.Val < DE_FDR & abs(logFC) > DE_LOGFC,
    point_cat    = dplyr::case_when(
      is_druggable & is_sig ~ "Druggable + Significant",
      is_druggable          ~ "Druggable (NS)",
      is_sig                ~ "Significant (not druggable)",
      TRUE                  ~ "NS"
    )
  )

# Label top druggable hits
druggable_labels <- results_plot %>%
  dplyr::filter(is_druggable, is_sig) %>%
  dplyr::arrange(adj.P.Val) %>%
  dplyr::slice_head(n = 30)

print(
  ggplot(results_plot, aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(aes(color = point_cat), alpha = 0.5, size = 1) +
    geom_point(data = results_plot %>% dplyr::filter(is_druggable & is_sig),
               aes(color = point_cat), size = 2.5, alpha = 0.8) +
    geom_text_repel(
      data = druggable_labels,
      aes(label = SYMBOL),
      size = 2.8, color = "black", max.overlaps = 30,
      fontface = "bold", segment.alpha = 0.4
    ) +
    scale_color_manual(values = c(
      "Druggable + Significant" = "darkorange",
      "Druggable (NS)"          = "gold3",
      "Significant (not druggable)" = "grey50",
      "NS"                       = "grey85"
    )) +
    geom_hline(yintercept = -log10(DE_FDR), linetype = "dashed", color = "black", linewidth = 0.4) +
    geom_vline(xintercept = c(-DE_LOGFC, DE_LOGFC), linetype = "dashed", color = "black", linewidth = 0.4) +
    theme_minimal() +
    labs(title = "Druggable proteome: tumour vs normal",
         subtitle = paste0(nrow(de_druggable_sig), " druggable targets differentially expressed"),
         x = "Log2 fold change", y = "-Log10 adjusted p-value", color = "") +
    theme(legend.position = "top")
)

# Map druggable targets onto clusters
cluster_druggable <- list()
for (cl in cluster_levels) {
  tt_cl <- cluster_marker_tables[[cl]]
  cl_drug <- tt_cl %>%
    dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
    dplyr::inner_join(druggable_lookup, by = "SYMBOL") %>%
    dplyr::filter(adj.P.Val < 0.05, logFC > 0.5) %>%   # upregulated markers only
    dplyr::arrange(adj.P.Val) %>%
    dplyr::mutate(Cluster = cl)
  cluster_druggable[[cl]] <- cl_drug
}

all_cluster_druggable <- dplyr::bind_rows(cluster_druggable)
write.csv(all_cluster_druggable,
          file.path(SEC9_DIR, "9.2_druggable_targets_per_cluster.csv"),
          row.names = FALSE)

message("Cluster-specific druggable upregulated markers:")
for (cl in cluster_levels) {
  n <- sum(all_cluster_druggable$Cluster == cl)
  message("  ", cl, ": ", n, " druggable targets")
}


# ==========================================================
# ---- 9.3  Kinase activity inference ----
# ==========================================================
#
# Without phosphoproteomics, we infer kinase pathway activity from
# expression levels of kinase substrates and pathway members using
# ssGSEA (single-sample GSEA).  We use KEGG and Reactome signalling
# pathway gene sets filtered for kinase-related terms.

message("\n---- 9.3 Kinase activity inference ----")

# Curate kinase-centric signalling pathways from Reactome and KEGG
c2_cp <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
kegg_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG_LEGACY")

kinase_keywords <- c("SIGNALING", "KINASE", "MAPK", "PI3K", "AKT", "MTOR",
                     "EGFR", "FGFR", "PDGF", "VEGF", "IGF", "ERBB",
                     "WNT", "NOTCH", "HEDGEHOG", "JAK_STAT",
                     "RAS", "RAF", "MEK", "ERK", "CDK",
                     "CELL_CYCLE", "CHECKPOINT", "APOPTOSIS",
                     "INSULIN", "GROWTH_FACTOR")

kinase_pattern <- paste(kinase_keywords, collapse = "|")

kinase_reactome <- c2_cp %>%
  dplyr::filter(grepl(kinase_pattern, gs_name, ignore.case = TRUE)) %>%
  dplyr::select(gs_name, gene_symbol)

kinase_kegg <- kegg_sets %>%
  dplyr::filter(grepl(kinase_pattern, gs_name, ignore.case = TRUE)) %>%
  dplyr::select(gs_name, gene_symbol)

kinase_t2g <- dplyr::bind_rows(kinase_reactome, kinase_kegg) %>%
  dplyr::distinct()

n_kinase_sets <- dplyr::n_distinct(kinase_t2g$gs_name)
message("Kinase-related signalling gene sets: ", n_kinase_sets)

# ssGSEA scoring: compute per-sample pathway scores
# Use the z-score matrix (rows = genes, cols = samples)
# We need SYMBOL as row names
ssgsea_mat <- z_score_normalized_data
rowname_symbols <- protein_annot_filt$SYMBOL[match(rownames(ssgsea_mat), protein_annot_filt$ProteinID)]
# For duplicated symbols, keep the row with highest variance
row_var <- apply(ssgsea_mat, 1, var, na.rm = TRUE)
keep_idx <- !is.na(rowname_symbols) & rowname_symbols != ""
ssgsea_mat <- ssgsea_mat[keep_idx, ]
rowname_symbols <- rowname_symbols[keep_idx]
row_var_kept <- row_var[keep_idx]

# Deduplicate
dup_order <- order(row_var_kept, decreasing = TRUE)
ssgsea_mat <- ssgsea_mat[dup_order, ]
rowname_symbols <- rowname_symbols[dup_order]
ssgsea_mat <- ssgsea_mat[!duplicated(rowname_symbols), ]
rownames(ssgsea_mat) <- rowname_symbols[!duplicated(rowname_symbols)]

message("ssGSEA input: ", nrow(ssgsea_mat), " unique SYMBOLs × ", ncol(ssgsea_mat), " samples")

# Convert gene sets to list format for GSVA/ssGSEA
kinase_gs_list <- split(kinase_t2g$gene_symbol, kinase_t2g$gs_name)

# Simple ssGSEA implementation (rank-based enrichment score per sample)
# Uses the same approach as Barbie et al. 2009
ssgsea_score <- function(mat, gene_sets, min_overlap = 5) {
  scores <- matrix(NA_real_, nrow = length(gene_sets), ncol = ncol(mat))
  rownames(scores) <- names(gene_sets)
  colnames(scores) <- colnames(mat)
  
  all_genes <- rownames(mat)
  
  for (i in seq_along(gene_sets)) {
    gs_genes <- intersect(gene_sets[[i]], all_genes)
    if (length(gs_genes) < min_overlap) next
    
    for (j in seq_len(ncol(mat))) {
      ranks <- rank(mat[, j], ties.method = "average", na.last = "keep")
      n <- sum(!is.na(ranks))
      in_set <- which(all_genes %in% gs_genes & !is.na(ranks))
      if (length(in_set) == 0) next
      
      # Weighted rank sum (enrichment score)
      r_in  <- sort(ranks[in_set])
      r_sum <- sum(r_in)
      
      n_in  <- length(in_set)
      n_out <- n - n_in
      
      # Normalised enrichment: compare to expected under uniform distribution
      expected <- n_in * (n + 1) / 2
      scores[i, j] <- (r_sum - expected) / (n_in * n_out / (n + 1))
    }
  }
  scores[!is.na(scores[, 1]), , drop = FALSE]
}

kinase_scores <- ssgsea_score(ssgsea_mat, kinase_gs_list, min_overlap = 5)
message("Computed ssGSEA scores for ", nrow(kinase_scores), " kinase pathways")

if (nrow(kinase_scores) >= 3) {
  # Compare kinase activity: tumor vs normal
  group_vec <- pheno_a$Group[match(colnames(kinase_scores), pheno_a$.sample_id)]
  
  kinase_results <- tibble(
    Pathway = rownames(kinase_scores),
    Mean_Tumor  = rowMeans(kinase_scores[, group_vec == "tumor", drop = FALSE], na.rm = TRUE),
    Mean_Normal = rowMeans(kinase_scores[, group_vec == "normal", drop = FALSE], na.rm = TRUE)
  ) %>%
    dplyr::mutate(Delta = Mean_Tumor - Mean_Normal)
  
  # Wilcoxon test per pathway
  kinase_results$P_value <- sapply(seq_len(nrow(kinase_scores)), function(i) {
    tumor_vals  <- kinase_scores[i, group_vec == "tumor"]
    normal_vals <- kinase_scores[i, group_vec == "normal"]
    if (length(tumor_vals) < 3 || length(normal_vals) < 3) return(NA_real_)
    tryCatch(wilcox.test(tumor_vals, normal_vals)$p.value, error = function(e) NA_real_)
  })
  
  kinase_results <- kinase_results %>%
    dplyr::mutate(P_adj = p.adjust(P_value, method = "BH")) %>%
    dplyr::arrange(P_adj)
  
  write.csv(kinase_results,
            file.path(SEC9_DIR, "9.3_kinase_activity_tumor_vs_normal.csv"),
            row.names = FALSE)
  
  # Visualisation: top activated and repressed kinase pathways
  kinase_plot <- kinase_results %>%
    dplyr::filter(P_adj < 0.1) %>%
    dplyr::arrange(Delta) %>%
    dplyr::mutate(
      short_name = gsub("REACTOME_|KEGG_", "", Pathway),
      short_name = gsub("_", " ", short_name),
      short_name = substr(short_name, 1, 55),
      Direction = ifelse(Delta > 0, "Activated in tumour", "Repressed in tumour")
    )
  
  if (nrow(kinase_plot) > 0) {
    # Show top 15 from each direction
    kinase_plot_top <- dplyr::bind_rows(
      kinase_plot %>% dplyr::filter(Delta > 0) %>% dplyr::slice_max(Delta, n = 15),
      kinase_plot %>% dplyr::filter(Delta < 0) %>% dplyr::slice_min(Delta, n = 15)
    )
    
    print(
      ggplot(kinase_plot_top, aes(x = Delta, y = reorder(short_name, Delta), fill = Direction)) +
        geom_col(alpha = 0.8) +
        scale_fill_manual(values = c("Activated in tumour" = "firebrick",
                                     "Repressed in tumour" = "steelblue")) +
        geom_vline(xintercept = 0, linetype = "solid", color = "grey30") +
        theme_minimal() +
        labs(title = "Inferred kinase/signalling pathway activity (ssGSEA)",
             subtitle = "Tumour vs normal (padj < 0.1)",
             x = "Mean score difference (tumour − normal)", y = "", fill = "") +
        theme(legend.position = "top", axis.text.y = element_text(size = 7))
    )
  }
  
  # Cluster-specific kinase activity (tumor-only)
  kinase_scores_t <- kinase_scores[, colnames(kinase_scores) %in% pheno_t$.sample_id, drop = FALSE]
  if (ncol(kinase_scores_t) >= 5 && nrow(kinase_scores_t) >= 5) {
    clust_vec <- pheno_t$Cluster_CCP[match(colnames(kinase_scores_t), pheno_t$.sample_id)]
    
    # Kruskal-Wallis per pathway across clusters
    kinase_cluster_p <- sapply(seq_len(nrow(kinase_scores_t)), function(i) {
      tryCatch(kruskal.test(kinase_scores_t[i, ] ~ clust_vec)$p.value,
               error = function(e) NA_real_)
    })
    names(kinase_cluster_p) <- rownames(kinase_scores_t)
    kinase_cluster_padj <- p.adjust(kinase_cluster_p, method = "BH")
    
    sig_kinase_paths <- names(which(kinase_cluster_padj < 0.1))
    message("Kinase pathways with cluster-differential activity (padj < 0.1): ",
            length(sig_kinase_paths))
    
    if (length(sig_kinase_paths) >= 3) {
      hm_mat <- kinase_scores_t[sig_kinase_paths[1:min(30, length(sig_kinase_paths))], , drop = FALSE]
      rownames(hm_mat) <- gsub("REACTOME_|KEGG_", "", rownames(hm_mat))
      rownames(hm_mat) <- gsub("_", " ", rownames(hm_mat))
      rownames(hm_mat) <- substr(rownames(hm_mat), 1, 55)
      
      ann_cl <- data.frame(
        Cluster = pheno_t$Cluster_CCP[match(colnames(hm_mat), pheno_t$.sample_id)],
        row.names = colnames(hm_mat)
      )
      
      pheatmap(
        hm_mat,
        scale             = "row",
        annotation_col    = ann_cl,
        annotation_colors = list(Cluster = cluster_pal),
        show_colnames     = FALSE,
        clustering_method = "ward.D2",
        fontsize_row      = 7,
        main              = "Cluster-differential kinase pathway activity (ssGSEA)"
      )
    }
  }
}


# ==========================================================
# ---- 9.4  Fetal vs adult adrenal cortex signature ----
# ==========================================================
#
# Paediatric ACTs frequently resemble the fetal adrenal cortex
# (high IGF2, DHEA-S production, fetal zone markers).  We score
# each tumour for "fetal-ness" using curated marker genes from
# the literature (Poli et al. 2019, Drelon et al. 2012,
# Lalli & Figueiredo 2015, Pihlajoki et al. 2015).

message("\n---- 9.4 Fetal vs adult adrenal cortex signature ----")

# Fetal adrenal cortex markers (fetal zone = primarily DHEA-S production)
# The fetal zone expresses CYP17A1 (17α-hydroxylase/17,20-lyase) but
# lacks HSD3B2, channelling steroids towards DHEA instead of cortisol.
FETAL_markers <- c(
  "IGF2",         # imprinted growth factor, consistently overexpressed in fetal zone & pediatric ACT
  "H19",          # imprinted lncRNA from same locus (anti-correlated with IGF2)
  "DLK1",         # delta-like 1, fetal zone marker (Poli et al.)
  "CITED2",       # fetal adrenal expressed (Drelon et al.)
  "NOV",          # nephroblastoma overexpressed / CCN3, fetal zone
  "FRZB",         # secreted frizzled-related protein 3, fetal zone (Wnt modulator)
  "SFRP1",        # secreted frizzled-related protein 1
  "CYP17A1",      # 17α-hydroxylase, high in fetal zone (DHEA pathway)
  "CYB5A",        # cytochrome b5a, allosteric activator of CYP17A1 lyase activity
  "SULT2A1",      # DHEA sulfotransferase, fetal zone / ZR marker
  "PEG3",         # paternally expressed gene 3
  "NNAT",         # neuronatin, imprinted gene expressed in fetal tissues
  "MEG3",         # maternally expressed gene 3 (imprinted lncRNA)
  "MEST"          # mesoderm-specific transcript, imprinted
)

# Adult (definitive) adrenal cortex markers — mature zonation
# Adult cortex has three functional zones with distinct steroidogenic enzymes.
ADULT_markers <- c(
  "HSD3B2",       # 3β-HSD2, adult cortex (ZG + ZF, absent in fetal zone)
  "CYP11B1",      # 11β-hydroxylase (cortisol synthesis, ZF marker)
  "CYP11B2",      # aldosterone synthase (ZG-specific)
  "CYP21A2",      # 21-hydroxylase (all cortical zones)
  "MC2R",         # ACTH receptor, functional in definitive cortex
  "MRAP",         # MC2R accessory protein
  "NR4A1",        # NGFI-B / Nur77, adult cortex TF
  "NR4A2",        # Nurr1, adult cortex TF
  "AKR1B1",       # aldo-keto reductase, adult cortex
  "STAR",         # StAR, mature steroidogenic cells
  "FDX1",         # ferredoxin 1, mitochondrial steroidogenesis
  "CYP11A1"       # cholesterol side-chain cleavage, pan-cortical
)

# Score each sample using the z-score matrix (all analysis samples)
fetal_score <- score_markers(FETAL_markers, z_score_normalized_data, protein_annot_filt, min_k = 2)
adult_score <- score_markers(ADULT_markers, z_score_normalized_data, protein_annot_filt, min_k = 2)

# Build a fetal-vs-adult ratio (positive = fetal-like)
if (!all(is.na(fetal_score)) && !all(is.na(adult_score))) {
  
  fa_df <- tibble(
    Sample      = colnames(z_score_normalized_data),
    Fetal_score = fetal_score,
    Adult_score = adult_score,
    FA_ratio    = fetal_score - adult_score   # positive = more fetal
  ) %>%
    dplyr::left_join(pheno_a, by = c("Sample" = ".sample_id"))
  
  # Add cluster labels for tumor samples
  fa_df <- fa_df %>%
    dplyr::left_join(
      pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
      by = c("Sample" = ".sample_id")
    )
  
  write.csv(fa_df,
            file.path(SEC9_DIR, "9.4_fetal_vs_adult_scores.csv"),
            row.names = FALSE)
  
  # Plot 1: Fetal score by group (normal vs tumor)
  print(
    ggplot(fa_df, aes(x = Group, y = Fetal_score, fill = Group)) +
      geom_violin(alpha = 0.4) +
      geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
      scale_fill_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Fetal adrenal signature score",
           subtitle = "Higher = more fetal-like expression programme",
           x = "", y = "Mean z-score (fetal markers)") +
      theme(legend.position = "none")
  )
  
  # Plot 2: Fetal vs adult score scatter (tumor only)
  fa_tumor <- fa_df %>% dplyr::filter(Group == "tumor")
  if (nrow(fa_tumor) > 3) {
    print(
      ggplot(fa_tumor, aes(x = Adult_score, y = Fetal_score)) +
        geom_point(aes(color = Dx3), size = 3, alpha = 0.8) +
        geom_smooth(method = "lm", se = TRUE, color = "grey40", linetype = "dashed") +
        scale_color_manual(values = c(ACC = "purple", ACA = "orange", ACX = "darkgreen"),
                           na.value = "grey60") +
        theme_minimal() +
        labs(title = "Fetal vs adult adrenal signature (tumour only)",
             x = "Adult cortex score", y = "Fetal zone score", color = "Diagnosis") +
        theme(legend.position = "right")
    )
  }
  
  # Plot 3: Fetal score by proteome cluster
  if (!all(is.na(fa_tumor$Cluster_CCP))) {
    print(
      ggplot(fa_tumor %>% dplyr::filter(!is.na(Cluster_CCP)),
             aes(x = Cluster_CCP, y = Fetal_score, fill = Cluster_CCP)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = "Fetal signature by proteome cluster",
             x = "", y = "Fetal zone score") +
        theme(legend.position = "none")
    )
    
    # KW test
    kw_fetal <- kruskal.test(Fetal_score ~ Cluster_CCP,
                             data = fa_tumor %>% dplyr::filter(!is.na(Cluster_CCP)))
    message("Fetal score × cluster (KW): p = ", signif(kw_fetal$p.value, 4))
  }
  
  # Wilcoxon: tumor vs normal
  wt_fetal <- wilcox.test(
    fa_df$Fetal_score[fa_df$Group == "tumor"],
    fa_df$Fetal_score[fa_df$Group == "normal"]
  )
  message("Fetal score: tumour vs normal (Wilcoxon p = ", signif(wt_fetal$p.value, 4), ")")
  
} else {
  message("Too few fetal/adult markers detected — skipping fetal signature analysis.")
}

# Detected markers summary
sel_fetal <- pick_best_row_per_symbol(FETAL_markers, z_score_normalized_data, protein_annot_filt)
sel_adult <- pick_best_row_per_symbol(ADULT_markers, z_score_normalized_data, protein_annot_filt)
message("Fetal markers detected: ", length(sel_fetal), " / ", length(FETAL_markers),
        " -> ", paste(names(sel_fetal), collapse = ", "))
message("Adult markers detected: ", length(sel_adult), " / ", length(ADULT_markers),
        " -> ", paste(names(sel_adult), collapse = ", "))


# ==========================================================
# ---- 9.5  IGF2 / IGF1R signalling pathway deep-dive ----
# ==========================================================
#
# IGF2 overexpression due to 11p15 LOH is the hallmark molecular
# event in paediatric ACT.  This subsection profiles the entire
# IGF signalling axis (ligands, receptors, binding proteins,
# downstream effectors) to identify subtype-specific vulnerability
# to IGF1R-targeted therapy (e.g., linsitinib, figitumumab).

message("\n---- 9.5 IGF2/IGF1R signalling pathway ----")

# Complete IGF signalling axis
IGF_pathway <- list(
  Ligands        = c("IGF2", "IGF1", "INS"),
  Receptors      = c("IGF1R", "IGF2R", "INSR", "INSRR"),
  Binding_Proteins = c("IGFBP1", "IGFBP2", "IGFBP3", "IGFBP4", "IGFBP5", "IGFBP6",
                       "IGFBP7"),
  Downstream_PI3K = c("IRS1", "IRS2", "PIK3CA", "PIK3CB", "PIK3R1",
                      "AKT1", "AKT2", "AKT3", "MTOR", "RPS6KB1",
                      "EIF4EBP1", "PTEN", "TSC1", "TSC2"),
  Downstream_MAPK = c("GRB2", "SOS1", "HRAS", "KRAS", "NRAS",
                      "RAF1", "BRAF", "MAP2K1", "MAP2K2",
                      "MAPK1", "MAPK3")
)

igf_all_genes <- unlist(IGF_pathway, use.names = FALSE)

# Extract expression for all detected IGF pathway members
igf_sel <- pick_best_row_per_symbol(igf_all_genes, z_score_normalized_data, protein_annot_filt)
message("IGF pathway members detected: ", length(igf_sel), " / ", length(igf_all_genes))

if (length(igf_sel) >= 5) {
  igf_mat <- z_score_normalized_data[igf_sel, , drop = FALSE]
  rownames(igf_mat) <- names(igf_sel)
  
  # Annotation: Group + Diagnosis + Cluster
  ann_igf <- data.frame(
    Group = pheno_a$Group,
    row.names = pheno_a$.sample_id,
    stringsAsFactors = FALSE
  )
  # Add diagnosis if available
  if ("Dx3" %in% colnames(pheno_t)) {
    dx_lookup <- setNames(as.character(pheno_t$Dx3), pheno_t$.sample_id)
    ann_igf$Diagnosis <- ifelse(ann_igf$Group == "normal", "normal",
                                dx_lookup[rownames(ann_igf)])
    ann_igf$Diagnosis <- factor(ann_igf$Diagnosis,
                                levels = c("ACA", "ACX", "ACC", "normal"))
  }
  # Add cluster
  if ("Cluster_CCP" %in% colnames(pheno_t)) {
    cl_lookup <- setNames(as.character(pheno_t$Cluster_CCP), pheno_t$.sample_id)
    ann_igf$Cluster <- cl_lookup[rownames(ann_igf)]
    ann_igf$Cluster[is.na(ann_igf$Cluster)] <- "Normal"
  }
  
  # Row annotation: pathway component
  pathway_membership <- sapply(names(igf_sel), function(g) {
    for (comp in names(IGF_pathway)) {
      if (g %in% IGF_pathway[[comp]]) return(comp)
    }
    return("Other")
  })
  ann_row_igf <- data.frame(Component = pathway_membership, row.names = names(igf_sel))
  
  comp_cols <- c(Ligands = "#E41A1C", Receptors = "#377EB8",
                 Binding_Proteins = "#4DAF4A", Downstream_PI3K = "#984EA3",
                 Downstream_MAPK = "#FF7F00")
  
  igf_ann_colors <- list(
    Group = GROUP_COLORS_TN,
    Component = comp_cols
  )
  if ("Diagnosis" %in% colnames(ann_igf)) {
    igf_ann_colors$Diagnosis <- c(ACC = "purple", ACA = "orange",
                                  ACX = "darkgreen", normal = "grey70")
  }
  if ("Cluster" %in% colnames(ann_igf)) {
    ext_pal <- c(cluster_pal, Normal = "grey80")
    igf_ann_colors$Cluster <- ext_pal[intersect(names(ext_pal),
                                                unique(na.omit(ann_igf$Cluster)))]
  }
  
  pheatmap(
    igf_mat,
    scale              = "row",
    annotation_col     = ann_igf,
    annotation_row     = ann_row_igf,
    annotation_colors  = igf_ann_colors,
    show_colnames      = FALSE,
    clustering_method  = "ward.D2",
    fontsize_row       = 8,
    main               = "IGF signalling axis: full pathway heatmap"
  )
  
  # Individual protein plots for key IGF members
  key_igf <- c("IGF2", "IGF1R", "IGF2R", "IGFBP2", "IGFBP3", "IRS1", "PTEN", "MTOR")
  key_igf_detected <- intersect(key_igf, names(igf_sel))
  
  for (gene in key_igf_detected) {
    pid <- igf_sel[gene]
    vals <- as.numeric(expr_log2[pid, ])
    names(vals) <- colnames(expr_log2)
    plot_df_igf <- tibble(
      Sample     = names(vals),
      Expression = vals
    ) %>%
      dplyr::left_join(pheno_a, by = c("Sample" = ".sample_id"))
    
    print(
      ggplot(plot_df_igf, aes(x = Group, y = Expression, color = Group)) +
        geom_violin(fill = NA, linewidth = 0.5, alpha = 0.5) +
        geom_jitter(width = 0.1, size = 2, alpha = 0.6) +
        scale_color_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = gene, x = "", y = "Expression (log2)") +
        theme(legend.position = "none",
              plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))
    )
  }
  
  # IGF pathway composite score
  igf_score <- colMeans(igf_mat[names(igf_sel) %in% c(IGF_pathway$Ligands, IGF_pathway$Receptors,
                                                      IGF_pathway$Downstream_PI3K), , drop = FALSE],
                        na.rm = TRUE)
  
  igf_score_df <- tibble(Sample = names(igf_score), IGF_score = igf_score) %>%
    dplyr::left_join(pheno_a, by = c("Sample" = ".sample_id")) %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                     by = c("Sample" = ".sample_id"))
  
  write.csv(igf_score_df,
            file.path(SEC9_DIR, "9.5_IGF_pathway_scores.csv"),
            row.names = FALSE)
  
  # Cluster-specific IGF activity
  igf_tumor <- igf_score_df %>% dplyr::filter(Group == "tumor", !is.na(Cluster_CCP))
  if (nrow(igf_tumor) >= 5) {
    kw_igf <- kruskal.test(IGF_score ~ Cluster_CCP, data = igf_tumor)
    message("IGF pathway score × cluster (KW): p = ", signif(kw_igf$p.value, 4))
    
    print(
      ggplot(igf_tumor, aes(x = Cluster_CCP, y = IGF_score, fill = Cluster_CCP)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = paste0("IGF pathway score by cluster (KW p = ",
                            signif(kw_igf$p.value, 3), ")"),
             x = "", y = "IGF composite score") +
        theme(legend.position = "none")
    )
  }
}


# ==========================================================
# ---- 9.6  Wnt / β-catenin pathway activity ----
# ==========================================================
#
# Activating CTNNB1 mutations define a subset of pediatric ACTs
# (often mutually exclusive with TP53 mutations).  The Wnt pathway
# also drives zona glomerulosa identity in the normal adrenal.
# We score Wnt activity using MSigDB Hallmark WNT_BETA_CATENIN
# and curated adrenal-specific Wnt targets.

message("\n---- 9.6 Wnt/β-catenin pathway activity ----")

# Curated Wnt pathway members and known target genes
WNT_markers <- c(
  # Core pathway
  "CTNNB1",        # β-catenin (stabilised in active Wnt)
  "APC",           # destruction complex (loss = Wnt activation)
  "AXIN1", "AXIN2",# Axin2 is also a canonical Wnt target gene
  "GSK3B",         # phosphorylates β-catenin for degradation
  "DVL1", "DVL2", "DVL3",  # Dishevelled
  # Wnt ligands
  "WNT4",          # key Wnt ligand in adrenal (ZG identity)
  "WNT2B", "WNT3", "WNT5A", "WNT7A", "WNT11",
  # Receptors
  "FZD1", "FZD2", "FZD5", "FZD7",
  "LRP5", "LRP6",
  # Canonical Wnt target genes
  "LEF1", "TCF7", "TCF7L1", "TCF7L2",   # TCF/LEF transcription factors
  "MYC",           # c-Myc (Wnt target)
  "CCND1",         # Cyclin D1 (Wnt target)
  # Wnt modulators relevant in adrenal
  "RSPO3",         # R-spondin 3, Wnt potentiator
  "RNF43", "ZNRF3",# E3 ligases, negative Wnt regulators
  "DKK1", "DKK3",  # Dickkopf, Wnt antagonists
  "SFRP1", "SFRP2",# secreted frizzled-related (Wnt inhibitors)
  "NKD1", "NKD2",  # Naked cuticle (Wnt pathway feedback)
  "NOTUM"          # Wnt deacylase, negative regulator
)

# Score Wnt pathway
wnt_score <- score_markers(WNT_markers, z_score_normalized_data, protein_annot_filt, min_k = 3)

# Also use MSigDB Hallmark Wnt signature via ssGSEA
h_wnt <- h_t2g %>% dplyr::filter(gs_name == "HALLMARK_WNT_BETA_CATENIN_SIGNALING")

if (!all(is.na(wnt_score))) {
  wnt_df <- tibble(
    Sample    = colnames(z_score_normalized_data),
    Wnt_score = wnt_score
  ) %>%
    dplyr::left_join(pheno_a, by = c("Sample" = ".sample_id")) %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                     by = c("Sample" = ".sample_id"))
  
  write.csv(wnt_df,
            file.path(SEC9_DIR, "9.6_Wnt_pathway_scores.csv"),
            row.names = FALSE)
  
  # Wnt score: tumor vs normal
  print(
    ggplot(wnt_df, aes(x = Group, y = Wnt_score, fill = Group)) +
      geom_violin(alpha = 0.4) +
      geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
      scale_fill_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Wnt/β-catenin pathway score",
           x = "", y = "Mean z-score (Wnt markers)") +
      theme(legend.position = "none")
  )
  
  # Wnt score by cluster (tumour-only)
  wnt_tumor <- wnt_df %>% dplyr::filter(Group == "tumor", !is.na(Cluster_CCP))
  if (nrow(wnt_tumor) >= 5) {
    kw_wnt <- kruskal.test(Wnt_score ~ Cluster_CCP, data = wnt_tumor)
    message("Wnt score × cluster (KW): p = ", signif(kw_wnt$p.value, 4))
    
    print(
      ggplot(wnt_tumor, aes(x = Cluster_CCP, y = Wnt_score, fill = Cluster_CCP)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = paste0("Wnt/β-catenin by cluster (KW p = ",
                            signif(kw_wnt$p.value, 3), ")"),
             x = "", y = "Wnt composite score") +
        theme(legend.position = "none")
    )
  }
  
  # Wnt score by Dx3
  wnt_dx <- wnt_df %>% dplyr::filter(Group == "tumor", !is.na(Dx3))
  if (nrow(wnt_dx) >= 5 && dplyr::n_distinct(wnt_dx$Dx3) >= 2) {
    kw_wnt_dx <- kruskal.test(Wnt_score ~ Dx3, data = wnt_dx)
    message("Wnt score × Dx3 (KW): p = ", signif(kw_wnt_dx$p.value, 4))
    
    print(
      ggplot(wnt_dx, aes(x = Dx3, y = Wnt_score, fill = Dx3)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        scale_fill_manual(values = c(ACC = "purple", ACA = "orange", ACX = "darkgreen"),
                          na.value = "grey60") +
        theme_minimal() +
        labs(title = paste0("Wnt/β-catenin by diagnosis (KW p = ",
                            signif(kw_wnt_dx$p.value, 3), ")"),
             x = "", y = "Wnt composite score") +
        theme(legend.position = "none")
    )
  }
  
  # Wnt pathway heatmap
  wnt_sel <- pick_best_row_per_symbol(WNT_markers, z_score_normalized_data, protein_annot_filt)
  if (length(wnt_sel) >= 5) {
    wnt_mat <- z_score_normalized_data[wnt_sel, , drop = FALSE]
    rownames(wnt_mat) <- names(wnt_sel)
    
    pheatmap(
      wnt_mat,
      scale             = "row",
      annotation_col    = ann_igf,    # reuse annotation from 9.5
      annotation_colors = igf_ann_colors,
      show_colnames     = FALSE,
      clustering_method = "ward.D2",
      fontsize_row      = 8,
      main              = "Wnt/β-catenin pathway members"
    )
  }
} else {
  message("Too few Wnt markers detected — skipping Wnt pathway analysis.")
}


# ==========================================================
# ---- 9.7  TP53 pathway status ----
# ==========================================================
#
# TP53 germline mutations (R337H in Brazil, Li-Fraumeni worldwide)
# are the most frequent genetic driver in paediatric ACT.  Even
# without mutation data, the proteome can reveal p53 pathway status:
# mutant p53 accumulates (stabilised), while p53 target genes may be
# repressed (loss of transactivation) or paradoxically activated
# (gain-of-function mutants).

message("\n---- 9.7 TP53 pathway status ----")

# p53 core pathway components
TP53_pathway <- list(
  # p53 protein itself (accumulation = likely mutant)
  Core = c("TP53"),
  # Direct p53 transcriptional targets (activated by wild-type p53)
  Targets_activated = c(
    "CDKN1A",      # p21 — cell cycle arrest
    "MDM2",        # p53 feedback inhibitor
    "BAX",         # pro-apoptotic
    "BBC3",        # PUMA, pro-apoptotic
    "PMAIP1",      # NOXA, pro-apoptotic
    "GADD45A", "GADD45B",  # DNA damage response
    "DDB2",        # DNA damage binding (NER)
    "XPC",         # xeroderma pigmentosum C (NER)
    "SESN1", "SESN2",      # sestrins (mTOR inhibition)
    "TIGAR",       # fructose-2,6-bisphosphatase (glycolysis regulation)
    "FAS",         # death receptor
    "PERP",        # p53 apoptosis effector
    "TP53I3",      # PIG3, oxidative stress
    "RRM2B",       # p53-inducible ribonucleotide reductase
    "SFN"          # 14-3-3σ, cell cycle arrest
  ),
  # p53 negative regulators (high = p53 suppression)
  Negative_regulators = c(
    "MDM2",        # E3 ligase, primary p53 degrader
    "MDM4",        # MDM2 partner (nutlin-3 does not target MDM4)
    "PPM1D",       # Wip1 phosphatase, dephosphorylates p53
    "USP7",        # HAUSP, deubiquitinates MDM2
    "COP1",        # RFWD2, p53 E3 ligase
    "PIRH2"        # RCHY1, p53 E3 ligase
  ),
  # Gain-of-function targets (activated by mutant p53)
  GOF_targets = c(
    "MYC",         # often upregulated by GOF p53
    "VEGFA",       # angiogenesis
    "PCNA",        # proliferation
    "EGR1",        # early growth response
    "STMN1",       # stathmin, microtubule destabiliser
    "PIN1"         # peptidyl-prolyl isomerase, enhances GOF p53
  )
)

tp53_all <- unique(unlist(TP53_pathway))
tp53_sel <- pick_best_row_per_symbol(tp53_all, z_score_normalized_data, protein_annot_filt)
message("TP53 pathway members detected: ", length(tp53_sel), " / ", length(tp53_all))

if (length(tp53_sel) >= 5) {
  tp53_mat <- z_score_normalized_data[tp53_sel, , drop = FALSE]
  rownames(tp53_mat) <- names(tp53_sel)
  
  # Row annotation: pathway component
  tp53_comp <- sapply(names(tp53_sel), function(g) {
    for (comp in names(TP53_pathway)) {
      if (g %in% TP53_pathway[[comp]]) return(comp)
    }
    return("Other")
  })
  ann_row_tp53 <- data.frame(Component = tp53_comp, row.names = names(tp53_sel))
  
  tp53_comp_cols <- c(Core = "black", Targets_activated = "#377EB8",
                      Negative_regulators = "#E41A1C", GOF_targets = "#FF7F00")
  
  tp53_ann_colors <- igf_ann_colors
  tp53_ann_colors$Component <- tp53_comp_cols
  
  pheatmap(
    tp53_mat,
    scale              = "row",
    annotation_col     = ann_igf,
    annotation_row     = ann_row_tp53,
    annotation_colors  = tp53_ann_colors,
    show_colnames      = FALSE,
    clustering_method  = "ward.D2",
    fontsize_row       = 8,
    main               = "TP53 pathway: core, targets, regulators, GOF markers"
  )
  
  # p53 functionality score:
  #   High target expression + low p53 accumulation = likely wild-type
  #   Low target expression + high p53 accumulation = likely mutant (LOF)
  #   High p53 + high GOF targets = gain-of-function mutant
  target_genes <- intersect(TP53_pathway$Targets_activated, names(tp53_sel))
  gof_genes    <- intersect(TP53_pathway$GOF_targets, names(tp53_sel))
  
  if (length(target_genes) >= 3) {
    target_score <- colMeans(tp53_mat[target_genes, , drop = FALSE], na.rm = TRUE)
    gof_score    <- if (length(gof_genes) >= 2) {
      colMeans(tp53_mat[gof_genes, , drop = FALSE], na.rm = TRUE)
    } else {
      rep(NA_real_, ncol(tp53_mat))
    }
    # p53 protein level (if detected)
    p53_level <- if ("TP53" %in% names(tp53_sel)) {
      as.numeric(tp53_mat["TP53", ])
    } else {
      rep(NA_real_, ncol(tp53_mat))
    }
    
    tp53_df <- tibble(
      Sample       = colnames(tp53_mat),
      P53_protein  = p53_level,
      Target_score = target_score,
      GOF_score    = gof_score
    ) %>%
      dplyr::left_join(pheno_a, by = c("Sample" = ".sample_id")) %>%
      dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                       by = c("Sample" = ".sample_id"))
    
    write.csv(tp53_df,
              file.path(SEC9_DIR, "9.7_TP53_pathway_scores.csv"),
              row.names = FALSE)
    
    # Plot: p53 target activity by group
    print(
      ggplot(tp53_df, aes(x = Group, y = Target_score, fill = Group)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        scale_fill_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = "p53 target gene activity",
             subtitle = "Low score may indicate p53 loss-of-function",
             x = "", y = "Mean z-score (p53 targets)") +
        theme(legend.position = "none")
    )
    
    # Plot: p53 protein vs target score scatter (tumour only)
    tp53_tumor <- tp53_df %>% dplyr::filter(Group == "tumor")
    if (!all(is.na(tp53_tumor$P53_protein)) && nrow(tp53_tumor) > 3) {
      print(
        ggplot(tp53_tumor, aes(x = P53_protein, y = Target_score)) +
          geom_point(aes(color = Dx3), size = 3, alpha = 0.8) +
          geom_smooth(method = "lm", se = TRUE, color = "grey40", linetype = "dashed") +
          scale_color_manual(values = c(ACC = "purple", ACA = "orange", ACX = "darkgreen"),
                             na.value = "grey60") +
          theme_minimal() +
          labs(title = "TP53: protein level vs target gene activity",
               subtitle = "High protein + low targets → missense mutant (stabilised, LOF)",
               x = "TP53 protein z-score", y = "p53 target score", color = "Diagnosis")
      )
    }
    
    # By cluster
    tp53_cl <- tp53_tumor %>% dplyr::filter(!is.na(Cluster_CCP))
    if (nrow(tp53_cl) >= 5) {
      kw_tp53 <- kruskal.test(Target_score ~ Cluster_CCP, data = tp53_cl)
      message("p53 target score × cluster (KW): p = ", signif(kw_tp53$p.value, 4))
      
      print(
        ggplot(tp53_cl, aes(x = Cluster_CCP, y = Target_score, fill = Cluster_CCP)) +
          geom_violin(alpha = 0.4) +
          geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
          scale_fill_manual(values = cluster_pal) +
          theme_minimal() +
          labs(title = paste0("p53 target score by cluster (KW p = ",
                              signif(kw_tp53$p.value, 3), ")"),
               x = "", y = "p53 target score") +
          theme(legend.position = "none")
      )
    }
  }
}


# ==========================================================
# ---- 9.8  Immune microenvironment estimation ----
# ==========================================================
#
# Estimate immune cell infiltration from proteomic data using
# established cell-type marker genes.  This addresses whether
# paediatric ACTs are "immunologically hot" (→ checkpoint therapy)
# or "cold" (→ need priming strategies).

message("\n---- 9.8 Immune microenvironment estimation ----")

# Curated immune cell-type markers (protein-level detectable)
# Source: Newman et al. 2015 (CIBERSORT), Bindea et al. 2013 (immunome)
immune_signatures <- list(
  T_cell_CD8    = c("CD8A", "CD8B", "GZMA", "GZMB", "GZMK", "PRF1", "IFNG", "NKG7"),
  T_cell_CD4    = c("CD4", "IL7R", "CCR7", "SELL", "LEF1", "TCF7"),
  T_reg         = c("FOXP3", "IL2RA", "CTLA4", "IKZF2", "TNFRSF18"),
  NK_cell       = c("NCAM1", "KLRB1", "KLRD1", "KLRK1", "NKG7", "GNLY"),
  B_cell        = c("CD19", "MS4A1", "CD79A", "CD79B", "BANK1", "PAX5"),
  Macrophage_M1 = c("CD68", "CD80", "CD86", "NOS2", "IL1B", "TNF", "CXCL10"),
  Macrophage_M2 = c("CD68", "CD163", "MRC1", "MSR1", "CD209", "IL10", "TGFB1"),
  Dendritic     = c("ITGAX", "CD1C", "CLEC10A", "FCER1A", "HLA-DRA",
                    "HLA-DRB1", "HLA-DPA1"),
  Neutrophil    = c("FCGR3B", "CEACAM8", "CSF3R", "CXCR1", "CXCR2"),
  Mast_cell     = c("TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2"),
  Checkpoint    = c("CD274", "PDCD1LG2", "PDCD1", "CTLA4", "LAG3",
                    "HAVCR2", "TIGIT", "IDO1", "CD47", "SIGLEC15")
)

# Score each cell type
immune_scores <- sapply(names(immune_signatures), function(ct) {
  score_markers(immune_signatures[[ct]], z_score_normalized_data, protein_annot_filt, min_k = 2)
})

# Detected markers per cell type
immune_detected <- sapply(names(immune_signatures), function(ct) {
  sel <- pick_best_row_per_symbol(immune_signatures[[ct]], z_score_normalized_data, protein_annot_filt)
  paste0(length(sel), "/", length(immune_signatures[[ct]]),
         " (", paste(names(sel), collapse = ", "), ")")
})
message("Immune marker detection:")
for (ct in names(immune_detected)) {
  message("  ", ct, ": ", immune_detected[ct])
}

# Build score data frame
if (!is.null(dim(immune_scores)) && ncol(immune_scores) >= 2) {
  immune_df <- as.data.frame(immune_scores)
  immune_df$Sample <- colnames(z_score_normalized_data)
  immune_df <- immune_df %>%
    dplyr::left_join(pheno_a, by = c("Sample" = ".sample_id")) %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                     by = c("Sample" = ".sample_id"))
  
  write.csv(immune_df,
            file.path(SEC9_DIR, "9.8_immune_scores.csv"),
            row.names = FALSE)
  
  # Long format for plotting
  immune_long <- immune_df %>%
    tidyr::pivot_longer(
      cols      = all_of(names(immune_signatures)),
      names_to  = "Cell_type",
      values_to = "Score"
    ) %>%
    dplyr::filter(!is.na(Score))
  
  # Plot: immune landscape, tumor vs normal
  if (nrow(immune_long) > 0) {
    print(
      ggplot(immune_long, aes(x = Cell_type, y = Score, fill = Group)) +
        geom_boxplot(alpha = 0.5, outlier.size = 1) +
        scale_fill_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = "Immune cell-type scores: tumour vs normal",
             x = "", y = "Mean z-score (marker genes)", fill = "") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              legend.position = "top")
    )
  }
  
  # Cluster-specific immune profile
  immune_tumor <- immune_long %>% dplyr::filter(Group == "tumor", !is.na(Cluster_CCP))
  if (nrow(immune_tumor) > 0) {
    print(
      ggplot(immune_tumor, aes(x = Cell_type, y = Score, fill = Cluster_CCP)) +
        geom_boxplot(alpha = 0.5, outlier.size = 1) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = "Immune landscape by proteome cluster",
             x = "", y = "Cell-type score", fill = "Cluster") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              legend.position = "top")
    )
  }
  
  # Heatmap: immune scores × samples (tumor only)
  immune_mat_t <- immune_scores[colnames(z_score_normalized_data) %in% pheno_t$.sample_id, , drop = FALSE]
  immune_mat_t <- immune_mat_t[, colSums(!is.na(immune_mat_t)) >= 3, drop = FALSE]
  
  if (nrow(immune_mat_t) >= 5 && ncol(immune_mat_t) >= 3) {
    ann_imm <- data.frame(
      Cluster = pheno_t$Cluster_CCP[match(rownames(immune_mat_t), pheno_t$.sample_id)],
      row.names = rownames(immune_mat_t)
    )
    if ("Dx3" %in% colnames(pheno_t)) {
      ann_imm$Diagnosis <- pheno_t$Dx3[match(rownames(immune_mat_t), pheno_t$.sample_id)]
    }
    
    imm_ann_colors <- list(Cluster = cluster_pal)
    if ("Diagnosis" %in% colnames(ann_imm)) {
      imm_ann_colors$Diagnosis <- c(ACC = "purple", ACA = "orange",
                                    ACX = "darkgreen")
    }
    
    pheatmap(
      t(immune_mat_t),   # cell types × samples
      scale             = "row",
      annotation_col    = ann_imm,
      annotation_colors = imm_ann_colors,
      show_colnames     = FALSE,
      clustering_method = "ward.D2",
      fontsize_row      = 8,
      main              = "Immune microenvironment by proteome cluster"
    )
  }
  
  # Statistical tests: immune scores across clusters
  message("\nImmune scores × cluster (Kruskal-Wallis):")
  imm_stats <- list()
  for (ct in names(immune_signatures)) {
    ct_data <- immune_df %>% dplyr::filter(Group == "tumor", !is.na(Cluster_CCP))
    if (ct %in% colnames(ct_data) && sum(!is.na(ct_data[[ct]])) >= 5) {
      kw <- tryCatch(
        kruskal.test(ct_data[[ct]] ~ ct_data$Cluster_CCP),
        error = function(e) NULL
      )
      if (!is.null(kw)) {
        imm_stats[[ct]] <- kw$p.value
        message("  ", ct, ": p = ", signif(kw$p.value, 4))
      }
    }
  }
  
  if (length(imm_stats) > 0) {
    imm_stats_df <- tibble(
      Cell_type = names(imm_stats),
      KW_p      = as.numeric(imm_stats),
      KW_padj   = p.adjust(as.numeric(imm_stats), method = "BH")
    ) %>%
      dplyr::arrange(KW_p)
    write.csv(imm_stats_df,
              file.path(SEC9_DIR, "9.8_immune_cluster_tests.csv"),
              row.names = FALSE)
  }
}


# ==========================================================
# ---- 9.9  Metabolic vulnerability analysis ----
# ==========================================================
#
# ACTs are steroidogenically active tumours with unique metabolic
# requirements.  Systematic profiling of metabolic pathways can
# reveal dependencies exploitable by metabolic inhibitors
# (e.g., fatty acid synthase inhibitors, glutaminase inhibitors,
# metformin/OXPHOS targeting).

message("\n---- 9.9 Metabolic vulnerability analysis ----")

# Curated metabolic gene sets from KEGG + Hallmark
kegg_metab_keywords <- c(
  "GLYCOLYSIS", "GLUCONEOGENESIS", "CITRATE_CYCLE", "TCA",
  "OXIDATIVE_PHOSPHORYLATION", "FATTY_ACID", "CHOLESTEROL",
  "STEROID", "AMINO_ACID", "GLUTATHIONE", "PURINE", "PYRIMIDINE",
  "PENTOSE_PHOSPHATE", "PYRUVATE", "PROPANOATE", "BUTANOATE",
  "VALINE_LEUCINE", "ALANINE_ASPARTATE", "ARGININE", "PROLINE",
  "TRYPTOPHAN", "TYROSINE", "HISTIDINE", "CYSTEINE_METHIONINE",
  "GLUTAMINE", "SPHINGOLIPID", "GLYCEROPHOSPHOLIPID",
  "DRUG_METABOLISM", "XENOBIOTIC", "PEROXISOME",
  "BETA_OXIDATION", "KETONE", "INOSITOL_PHOSPHATE"
)

# Hallmark metabolic sets
hallmark_metab <- c(
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
  "HALLMARK_BILE_ACID_METABOLISM",
  "HALLMARK_XENOBIOTIC_METABOLISM",
  "HALLMARK_ADIPOGENESIS",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
  "HALLMARK_PEROXISOME",
  "HALLMARK_HEME_METABOLISM"
)

metab_pattern <- paste(kegg_metab_keywords, collapse = "|")

# Collect metabolic gene sets from KEGG
kegg_metab <- kegg_sets %>%
  dplyr::filter(grepl(metab_pattern, gs_name, ignore.case = TRUE)) %>%
  dplyr::select(gs_name, gene_symbol)

# Add Hallmark metabolic sets
hallmark_metab_t2g <- h_t2g %>%
  dplyr::filter(gs_name %in% hallmark_metab)

metab_t2g <- dplyr::bind_rows(kegg_metab, hallmark_metab_t2g) %>%
  dplyr::distinct()

metab_gs_list <- split(metab_t2g$gene_symbol, metab_t2g$gs_name)
n_metab <- length(metab_gs_list)
message("Metabolic gene sets collected: ", n_metab)

# ssGSEA scoring for metabolic pathways
metab_scores <- ssgsea_score(ssgsea_mat, metab_gs_list, min_overlap = 5)
message("Scored ", nrow(metab_scores), " / ", n_metab, " metabolic pathways")

if (nrow(metab_scores) >= 3) {
  group_vec_m <- pheno_a$Group[match(colnames(metab_scores), pheno_a$.sample_id)]
  
  # Tumor vs normal comparison
  metab_results <- tibble(
    Pathway     = rownames(metab_scores),
    Mean_Tumor  = rowMeans(metab_scores[, group_vec_m == "tumor", drop = FALSE], na.rm = TRUE),
    Mean_Normal = rowMeans(metab_scores[, group_vec_m == "normal", drop = FALSE], na.rm = TRUE)
  ) %>%
    dplyr::mutate(Delta = Mean_Tumor - Mean_Normal)
  
  metab_results$P_value <- sapply(seq_len(nrow(metab_scores)), function(i) {
    tryCatch(
      wilcox.test(metab_scores[i, group_vec_m == "tumor"],
                  metab_scores[i, group_vec_m == "normal"])$p.value,
      error = function(e) NA_real_
    )
  })
  
  metab_results <- metab_results %>%
    dplyr::mutate(P_adj = p.adjust(P_value, method = "BH")) %>%
    dplyr::arrange(P_adj)
  
  write.csv(metab_results,
            file.path(SEC9_DIR, "9.9_metabolic_pathways_tumor_vs_normal.csv"),
            row.names = FALSE)
  
  # Visualisation
  metab_plot <- metab_results %>%
    dplyr::filter(P_adj < 0.15) %>%
    dplyr::mutate(
      short_name = gsub("HALLMARK_|KEGG_", "", Pathway),
      short_name = gsub("_", " ", short_name),
      short_name = substr(short_name, 1, 50),
      Direction = ifelse(Delta > 0, "Upregulated in tumour", "Downregulated in tumour")
    )
  
  if (nrow(metab_plot) > 0) {
    metab_plot_top <- dplyr::bind_rows(
      metab_plot %>% dplyr::filter(Delta > 0) %>% dplyr::slice_max(Delta, n = 15),
      metab_plot %>% dplyr::filter(Delta < 0) %>% dplyr::slice_min(Delta, n = 15)
    )
    
    print(
      ggplot(metab_plot_top, aes(x = Delta, y = reorder(short_name, Delta), fill = Direction)) +
        geom_col(alpha = 0.8) +
        scale_fill_manual(values = c("Upregulated in tumour" = "firebrick",
                                     "Downregulated in tumour" = "steelblue")) +
        geom_vline(xintercept = 0, linetype = "solid", color = "grey30") +
        theme_minimal() +
        labs(title = "Metabolic pathway activity: tumour vs normal",
             x = "Score difference (tumour − normal)", y = "", fill = "") +
        theme(legend.position = "top", axis.text.y = element_text(size = 7))
    )
  }
  
  # Cluster-specific metabolic activity
  metab_scores_t <- metab_scores[, colnames(metab_scores) %in% pheno_t$.sample_id, drop = FALSE]
  if (ncol(metab_scores_t) >= 5) {
    clust_vec_m <- pheno_t$Cluster_CCP[match(colnames(metab_scores_t), pheno_t$.sample_id)]
    
    metab_cluster_p <- sapply(seq_len(nrow(metab_scores_t)), function(i) {
      tryCatch(kruskal.test(metab_scores_t[i, ] ~ clust_vec_m)$p.value,
               error = function(e) NA_real_)
    })
    names(metab_cluster_p) <- rownames(metab_scores_t)
    metab_cluster_padj <- p.adjust(metab_cluster_p, method = "BH")
    
    sig_metab <- names(which(metab_cluster_padj < 0.1))
    message("Cluster-differential metabolic pathways (padj < 0.1): ", length(sig_metab))
    
    if (length(sig_metab) >= 3) {
      hm_metab <- metab_scores_t[sig_metab[1:min(25, length(sig_metab))], , drop = FALSE]
      rownames(hm_metab) <- gsub("HALLMARK_|KEGG_", "", rownames(hm_metab))
      rownames(hm_metab) <- gsub("_", " ", rownames(hm_metab))
      rownames(hm_metab) <- substr(rownames(hm_metab), 1, 50)
      
      ann_metab <- data.frame(
        Cluster = pheno_t$Cluster_CCP[match(colnames(hm_metab), pheno_t$.sample_id)],
        row.names = colnames(hm_metab)
      )
      
      pheatmap(
        hm_metab,
        scale             = "row",
        annotation_col    = ann_metab,
        annotation_colors = list(Cluster = cluster_pal),
        show_colnames     = FALSE,
        clustering_method = "ward.D2",
        fontsize_row      = 7,
        main              = "Cluster-differential metabolic pathways"
      )
    }
    
    # Save cluster metabolic comparison
    metab_cluster_df <- tibble(
      Pathway = names(metab_cluster_p),
      KW_p    = metab_cluster_p,
      KW_padj = metab_cluster_padj
    ) %>% dplyr::arrange(KW_p)
    write.csv(metab_cluster_df,
              file.path(SEC9_DIR, "9.9_metabolic_pathways_by_cluster.csv"),
              row.names = FALSE)
  }
  
  # Steroidogenesis-specific deep-dive
  steroid_genes <- c(
    "STAR", "CYP11A1", "CYP17A1", "CYP21A2", "CYP11B1", "CYP11B2",
    "HSD3B2", "HSD17B4", "HSD11B1", "HSD11B2",
    "SRD5A1", "SRD5A2", "AKR1C1", "AKR1C2", "AKR1C3",
    "SULT2A1", "CYB5A", "POR", "FDXR", "FDX1",
    "NR5A1", "NR0B1",
    "HMGCR", "HMGCS1", "SQLE", "LDLR", "SCARB1"  # cholesterol supply
  )
  steroid_sel <- pick_best_row_per_symbol(steroid_genes, z_score_normalized_data, protein_annot_filt)
  if (length(steroid_sel) >= 5) {
    ster_mat <- z_score_normalized_data[steroid_sel, , drop = FALSE]
    rownames(ster_mat) <- names(steroid_sel)
    
    pheatmap(
      ster_mat,
      scale              = "row",
      annotation_col     = ann_igf,
      annotation_colors  = igf_ann_colors,
      show_colnames      = FALSE,
      clustering_method  = "ward.D2",
      fontsize_row       = 8,
      main               = "Steroidogenic enzyme & cholesterol pathway expression"
    )
  }
}


# ==========================================================
# ---- 9.10  Prognostic protein risk score (LASSO Cox) ----
# ==========================================================
#
# Build a continuous risk score from proteomic data using LASSO-
# penalised Cox regression.  This identifies a sparse set of proteins
# whose combined expression predicts overall survival, enabling
# quantitative risk stratification beyond the discrete cluster labels.

message("\n---- 9.10 Prognostic protein risk score (LASSO Cox) ----")

if (!glmnet_available) {
  message("Skipping 9.10: 'glmnet' package not available.")
  message("Install with: install.packages('glmnet')")
} else {
  
  # Build survival + expression matrix for tumour samples with OS data
  surv_ids <- os_valid$.sample_id
  expr_surv <- expr_log2_t[, surv_ids, drop = FALSE]
  
  # Remove proteins with too many NAs
  na_frac <- rowMeans(is.na(expr_surv))
  expr_surv <- expr_surv[na_frac < 0.2, , drop = FALSE]
  
  # Impute remaining NAs with row median
  for (i in seq_len(nrow(expr_surv))) {
    na_idx <- is.na(expr_surv[i, ])
    if (any(na_idx)) {
      expr_surv[i, na_idx] <- median(expr_surv[i, !na_idx], na.rm = TRUE)
    }
  }
  
  message("LASSO Cox input: ", nrow(expr_surv), " proteins × ", ncol(expr_surv), " tumour samples with OS")
  
  if (ncol(expr_surv) >= 15 && nrow(expr_surv) >= 20) {
    
    # Prepare survival outcome
    y_surv <- Surv(time  = os_valid$OS_months_num[match(surv_ids, os_valid$.sample_id)],
                   event = os_valid$Death_num[match(surv_ids, os_valid$.sample_id)])
    
    x_mat <- t(as.matrix(expr_surv))  # samples × proteins
    
    # Pre-filter: keep the most prognostically informative proteins
    # Univariate Cox per protein, then take top 200 by |z-score|
    message("Pre-filtering proteins by univariate Cox ...")
    uni_z <- sapply(seq_len(ncol(x_mat)), function(j) {
      tryCatch({
        fit_u <- coxph(y_surv ~ x_mat[, j])
        summary(fit_u)$coefficients[1, "z"]
      }, error = function(e) NA_real_)
    })
    names(uni_z) <- colnames(x_mat)
    uni_z <- uni_z[is.finite(uni_z)]
    top_prog <- names(sort(abs(uni_z), decreasing = TRUE))[1:min(200, length(uni_z))]
    x_mat_filt <- x_mat[, top_prog, drop = FALSE]
    
    message("Pre-selected ", ncol(x_mat_filt), " proteins for LASSO Cox")
    
    # LASSO Cox with cross-validation
    set.seed(42)
    cv_fit <- tryCatch({
      cv.glmnet(
        x      = x_mat_filt,
        y      = y_surv,
        family = "cox",
        alpha  = 1,        # LASSO (alpha=1)
        nfolds = min(10, ncol(expr_surv)),
        type.measure = "deviance"
      )
    }, error = function(e) {
      message("LASSO Cox CV failed: ", e$message)
      NULL
    })
    
    if (!is.null(cv_fit)) {
      # Extract coefficients at lambda.1se (sparser, more robust)
      coefs <- as.matrix(coef(cv_fit, s = "lambda.1se"))
      nonzero <- coefs[coefs[, 1] != 0, , drop = FALSE]
      n_selected <- nrow(nonzero)
      message("LASSO Cox selected ", n_selected, " proteins at lambda.1se")
      
      if (n_selected >= 2) {
        # Map to gene symbols
        selected_proteins <- rownames(nonzero)
        selected_symbols <- protein_annot_filt$SYMBOL[
          match(selected_proteins, protein_annot_filt$ProteinID)
        ]
        selected_symbols[is.na(selected_symbols)] <- selected_proteins[is.na(selected_symbols)]
        
        lasso_results <- tibble(
          ProteinID   = selected_proteins,
          SYMBOL      = selected_symbols,
          Coefficient = nonzero[, 1]
        ) %>%
          dplyr::arrange(desc(abs(Coefficient)))
        
        write.csv(lasso_results,
                  file.path(SEC9_DIR, "9.10_LASSO_Cox_selected_proteins.csv"),
                  row.names = FALSE)
        
        # Compute risk score for all tumour samples (not just those with OS)
        risk_proteins <- intersect(selected_proteins, rownames(expr_log2_t))
        risk_coefs    <- nonzero[risk_proteins, 1]
        
        risk_score_all <- as.numeric(
          t(risk_coefs) %*% as.matrix(expr_log2_t[risk_proteins, , drop = FALSE])
        )
        names(risk_score_all) <- colnames(expr_log2_t)
        
        # Add to pheno
        risk_df <- tibble(
          Sample     = names(risk_score_all),
          Risk_score = risk_score_all
        ) %>%
          dplyr::left_join(pheno_t, by = c("Sample" = ".sample_id"))
        
        # Dichotomise at median for KM plot
        risk_df$Risk_group <- ifelse(risk_df$Risk_score > median(risk_df$Risk_score),
                                     "High risk", "Low risk")
        
        write.csv(risk_df,
                  file.path(SEC9_DIR, "9.10_risk_scores_all_tumours.csv"),
                  row.names = FALSE)
        
        # KM survival by risk group
        risk_surv_df <- risk_df %>%
          dplyr::mutate(
            OS_days_num   = as.numeric(as.character(OS_days)),
            OS_months_num = OS_days_num / 30.44,
            Death_num     = as.numeric(as.character(Death))
          ) %>%
          dplyr::filter(is.finite(OS_months_num), OS_months_num > 0, is.finite(Death_num))
        
        if (nrow(risk_surv_df) >= 10) {
          surv_obj <- Surv(time = risk_surv_df$OS_months_num,
                           event = risk_surv_df$Death_num)
          km_fit <- survfit(surv_obj ~ Risk_group, data = risk_surv_df)
          
          km_plot <- ggsurvplot(
            km_fit,
            data         = risk_surv_df,
            pval         = TRUE,
            risk.table   = TRUE,
            palette      = c("High risk" = "firebrick", "Low risk" = "steelblue"),
            title        = paste0("Proteomic risk score: overall survival (n=",
                                  nrow(risk_surv_df), ")"),
            subtitle     = paste0("LASSO Cox, ", n_selected, " protein(s), median split"),
            xlab         = "Months",
            ylab         = "OS probability",
            legend.title = "Risk group",
            ggtheme      = theme_minimal()
          )
          print(km_plot)
        }
        
        # Risk score by cluster
        print(
          ggplot(risk_df %>% dplyr::filter(!is.na(Cluster_CCP)),
                 aes(x = Cluster_CCP, y = Risk_score, fill = Cluster_CCP)) +
            geom_violin(alpha = 0.4) +
            geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
            scale_fill_manual(values = cluster_pal) +
            theme_minimal() +
            labs(title = "Proteomic risk score by cluster",
                 x = "", y = "Risk score (LASSO Cox)") +
            theme(legend.position = "none")
        )
        
        # Risk score by diagnosis
        print(
          ggplot(risk_df %>% dplyr::filter(!is.na(Dx3)),
                 aes(x = Dx3, y = Risk_score, fill = Dx3)) +
            geom_violin(alpha = 0.4) +
            geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
            scale_fill_manual(values = c(ACC = "purple", ACA = "orange", ACX = "darkgreen")) +
            theme_minimal() +
            labs(title = "Proteomic risk score by diagnosis",
                 x = "", y = "Risk score (LASSO Cox)") +
            theme(legend.position = "none")
        )
        
        # Coefficient bar plot
        print(
          ggplot(lasso_results, aes(x = Coefficient, y = reorder(SYMBOL, Coefficient),
                                    fill = ifelse(Coefficient > 0, "Risk", "Protective"))) +
            geom_col(alpha = 0.8) +
            scale_fill_manual(values = c(Risk = "firebrick", Protective = "steelblue")) +
            theme_minimal() +
            labs(title = paste0("LASSO Cox: selected proteins (n=", n_selected, ")"),
                 subtitle = "Positive = higher risk, Negative = protective",
                 x = "Cox coefficient", y = "", fill = "") +
            theme(legend.position = "top")
        )
        
        # Cross-validation plot
        plot(cv_fit, main = "LASSO Cox: cross-validation curve")
        abline(v = log(cv_fit$lambda.1se), lty = 2, col = "blue")
        
      } else {
        message("LASSO selected < 2 proteins — risk score model too sparse.")
      }
    }
    
  } else {
    message("Insufficient samples (n=", ncol(expr_surv),
            ") or proteins (p=", nrow(expr_surv), ") for LASSO Cox.")
  }
}


# ==========================================================
# ---- 9.11  Section 9 summary ----
# ==========================================================
#
# Collect all results into a summary table.

message("\n", strrep("=", 60))
message("Section 9 complete — translational & therapeutic analyses")
message(strrep("=", 60))
message("All outputs saved to: ", SEC9_DIR)
message("\nKey output files:")
message("  9.1  Drug repurposing hits (global + cluster-specific)")
message("  9.2  Druggable proteome (families, volcano, per-cluster)")
message("  9.3  Kinase/signalling activity (ssGSEA scores)")
message("  9.4  Fetal vs adult adrenal signature scores")
message("  9.5  IGF2/IGF1R pathway heatmap + composite score")
message("  9.6  Wnt/β-catenin pathway scores")
message("  9.7  TP53 pathway: protein level, target score, GOF score")
message("  9.8  Immune cell-type infiltration estimates")
message("  9.9  Metabolic pathway activity (global + cluster)")
message("  9.10 LASSO Cox prognostic risk score + KM curves")