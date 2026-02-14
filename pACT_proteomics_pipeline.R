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
})

set.seed(42)

# ---- 0.1  File paths ----
BASE_DIR  <- normalizePath("~/Dokumente/projects/", mustWork = FALSE)
PATH_EXPR  <- file.path(BASE_DIR, "proteomic_data_ACT_final_analysis/RaC/data/report.pg_matrix.tsv")
PATH_PHENO <- file.path(BASE_DIR, "proteomic_data_ACT_final_analysis/RaC/sample_information/sample_info.csv")
OUTDIR     <- file.path(BASE_DIR, "proteomic_data_ACT_final_analysis/RaC/results_new/")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ---- 0.2  Column name mapping ----
COL_GENE_SYMBOL <- "Genes"
FIRST_EXPR_COL  <- 6

COL_SAMPLE_ID   <- "file_name"
COL_GROUP       <- "sample_type"    # normal / tumor / empty (controls)
COL_DIAGNOSIS   <- "Diagnosis"      # optional

# ---- 0.3  Analysis parameters ----
MIN_PRESENCE_PER_PROTEIN <- 0.50
MIN_PRESENCE_PER_SAMPLE  <- 0.50
LOG_PSEUDOCOUNT          <- 1
Z_FOR_VISUALIZATION      <- TRUE
DE_FDR                   <- 0.05
DE_LOGFC                 <- 1
ENRICH_LOGFC             <- DE_LOGFC
ROBUST_EBAYES            <- TRUE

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

proteomics_data <- read.delim(PATH_EXPR, sep = "\t", header = TRUE, check.names = FALSE)
stopifnot(COL_GENE_SYMBOL %in% colnames(proteomics_data))

gene_symbol_raw <- as.character(proteomics_data[[COL_GENE_SYMBOL]])

expr_raw <- proteomics_data[, FIRST_EXPR_COL:ncol(proteomics_data)]
expr_raw <- as.data.frame(expr_raw, check.names = FALSE)
expr_raw <- as.data.frame(lapply(expr_raw, function(x) as.numeric(as.character(x))),
                          check.names = FALSE)

rownames(expr_raw) <- make.unique(ifelse(is.na(gene_symbol_raw) | gene_symbol_raw == "",
                                         "UNKNOWN", gene_symbol_raw))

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

sample_ids_can <- canon_id(sample_ids_raw)
expr_cols_can  <- canon_id(expr_cols_raw)

missing_in_expr <- setdiff(sample_ids_can, expr_cols_can)
extra_in_expr   <- setdiff(expr_cols_can, sample_ids_can)

message("Missing samples in expression (canonical match): ", length(missing_in_expr))
message("Extra samples in expression (canonical match): ", length(extra_in_expr))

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
detected_per_sample <- colSums(!is.na(expr_raw))
total_proteins      <- nrow(expr_raw)
fraction_detected   <- detected_per_sample / total_proteins

qc_samples <- tibble(
  Sample           = colnames(expr_raw),
  Detected         = detected_per_sample,
  FractionDetected = fraction_detected,
  Group            = pheno$Group_all
)

print(
  ggplot(qc_samples, aes(x = Group, y = Detected, color = Group)) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
    scale_color_manual(values = GROUP_COLORS_QC, drop = FALSE) +
    theme_minimal() +
    labs(title = "Detected proteins per sample (QC incl. empty controls)",
         x = "", y = "Detected proteins", color = NULL)
)

write.csv(qc_samples,
          file.path(OUTDIR, "QC_detected_proteins_per_sample_including_empty.csv"),
          row.names = FALSE)

low_cov <- qc_samples %>% filter(FractionDetected < MIN_PRESENCE_PER_SAMPLE)
if (nrow(low_cov) > 0) {
  message("WARNING: low-coverage samples (<", MIN_PRESENCE_PER_SAMPLE * 100, "% detected):")
  print(low_cov)
}

# ---- 2.2  Create analysis-only subsets (exclude empties) ----
keep_analysis <- pheno$Group_all %in% c("normal", "tumor")
pheno_a <- pheno %>%
  filter(keep_analysis) %>%
  mutate(Group = factor(as.character(Group_all), levels = c("normal", "tumor")))

expr_a <- expr_raw[, pheno_a$.sample_id, drop = FALSE]

stopifnot(ncol(expr_a) == nrow(pheno_a))
message("Group counts (analysis only; empty removed):")
print(table(pheno_a$Group, useNA = "ifany"))

############################################################
##                                                        ##
##  SECTION 3 — PROTEIN FILTERING (analysis-only)         ##
##                                                        ##
############################################################

# Apply group-aware presence filtering: retain only proteins detected
# in ≥ MIN_PRESENCE_PER_PROTEIN fraction of samples in EVERY group.

group_levels <- levels(pheno_a$Group)

present_by_group <- lapply(group_levels, function(g) {
  idx <- which(pheno_a$Group == g)
  if (length(idx) == 0) stop("No samples in group: ", g)
  rowMeans(!is.na(expr_a[, idx, drop = FALSE]))
})
names(present_by_group) <- group_levels

keep_protein <- Reduce(`&`, lapply(present_by_group, function(p) p >= MIN_PRESENCE_PER_PROTEIN))

expr_filt <- expr_a[keep_protein, , drop = FALSE]
protein_annot_filt <- protein_annot %>% filter(ProteinID %in% rownames(expr_filt))

message("Proteins before filtering (analysis set): ", nrow(expr_a))
message("Proteins after group-aware filtering:     ", nrow(expr_filt))

############################################################
##                                                        ##
##  SECTION 4 — DATA TRANSFORMATIONS                      ##
##                                                        ##
############################################################

# Log2-transform (if not already log-scale), compute z-scores for
# visualisation, and generate a per-sample skewness report.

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

expr_z <- if (Z_FOR_VISUALIZATION) zscore_rows_na_safe(expr_log2, na_to_zero = TRUE) else NULL
z_score_normalized_data <- if (!is.null(expr_z)) expr_z else zscore_rows_na_safe(expr_log2, na_to_zero = TRUE)

# ---- 4.1  Skewness report (analysis-only) ----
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

############################################################
##                                                        ##
##  SECTION 5 — GLOBAL EXPLORATION                        ##
##                                                        ##
############################################################

# Unsupervised dimensionality reduction (PCA, UMAP) on the
# analysis-only z-score matrix to visualise sample separation.

stopifnot(identical(colnames(z_score_normalized_data), pheno_a$.sample_id))
stopifnot(identical(colnames(expr_log2), pheno_a$.sample_id))

# ---- 5.1  PCA ----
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
    dx_chr == "4" ~ "other",
    TRUE ~ dx_chr
  )
  
  # Ensure consistent legend ordering
  ann$Diagnosis <- factor(dx_chr, levels = c("ACC", "ACA", "ACX", "other", "normal"))
  
  # Diagnosis colors (NOT red/blue; distinct from Group)
  diagnosis_colors <- c(
    "ACC"    = "purple",
    "ACA"    = "orange",
    "ACX"    = "darkgreen",
    "other"    = "grey30",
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
row_vars <- apply(z_score_normalized_data, 1, var, na.rm = TRUE)
top500_ids <- names(sort(row_vars, decreasing = TRUE))[1:min(500, length(row_vars))]
heat_mat <- z_score_normalized_data[top500_ids, , drop = FALSE]

sample_annotation <- data.frame(
  SampleType = factor(pheno_a$Group, levels = c("normal", "tumor"))
)
rownames(sample_annotation) <- pheno_a$.sample_id

ann_colors2 <- list(SampleType = GROUP_COLORS_TN)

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
design <- model.matrix(~ 0 + Group, data = pheno_a)
colnames(design) <- levels(pheno_a$Group)

fit <- lmFit(expr_log2, design)
contrast_matrix <- makeContrasts(tumor - normal, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2, robust = ROBUST_EBAYES)

results <- topTable(fit2, adjust = "BH", number = Inf) %>%
  tibble::rownames_to_column("ProteinID") %>%
  left_join(protein_annot_filt, by = c("ProteinID" = "ProteinID")) %>%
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
PROT_OF_INTEREST <- "E2F"

# Make a "safe" plain data.frame copy for dplyr/base operations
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

# Optional: save mapping stats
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

# Optional: cnetplot for top terms (good for interpretation)
# NOTE: cnetplot needs fold change named vector (SYMBOL -> logFC) for GO results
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

tt_tn <- topTable(fit2, coef = 1, number = Inf, adjust = "BH", sort.by = "none") %>%
  tibble::rownames_to_column("ProteinID") %>%
  left_join(protein_annot_filt, by = "ProteinID") %>%
  mutate(
    SYMBOL = as.character(SYMBOL),
    t      = as.numeric(t)
  ) %>%
  filter(!is.na(SYMBOL) & SYMBOL != "", is.finite(t))

# Deduplicate SYMBOLs: keep largest |t| per SYMBOL
geneList_tn <- tt_tn$t
names(geneList_tn) <- tt_tn$SYMBOL

geneList_tn <- geneList_tn[order(abs(geneList_tn), decreasing = TRUE)]
geneList_tn <- geneList_tn[!duplicated(names(geneList_tn))]
geneList_tn <- sort(geneList_tn, decreasing = TRUE)

message("GSEA ranked list (tumor vs normal): ", length(geneList_tn), " unique SYMBOLs")

# ---- 6.7.2  MSigDB Hallmark (H) — GSEA + ORA ----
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
pheno_t <- pheno_a %>%
  filter(Group == "tumor") %>%
  droplevels()

tumor_ids <- pheno_t$.sample_id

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
design3 <- model.matrix(~ 0 + Subgroup, data = pheno_3)
colnames(design3) <- levels(pheno_3$Subgroup)

fit3 <- lmFit(expr3, design3)
fit3 <- eBayes(fit3, robust = ROBUST_EBAYES)

# Overall test: any difference among ACC/ACA/ACX?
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

sub_cols <- c(ACC = "purple", ACA = "orange", ACX = "darkgreen")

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

# We want a ranked list. Best is moderated t-stat from limma.
# If you have fit3c, you can extract it robustly; otherwise fall back to logFC.
# NOTE: fit3c should exist from your contrasts step: fit3c <- eBayes(contrasts.fit(...))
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

topN <- 12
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

# Pseudotime = PC1 in tumor-only ACC/ACA/ACX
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


DX_COLS <- c(ACC = "purple", ACA = "orange", ACX = "darkgreen")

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

z_clust <- z_t  # full protein × sample matrix

message("Clustering input: ", nrow(z_clust), " proteins × ",
        ncol(z_clust), " tumor samples (full proteome)")

# For NMF: need non-negative matrix -> shift so minimum = 0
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

# Extract ICL (item-consensus, cluster-consensus) for evaluation
ccp_icl <- calcICL(ccp_results, title = CCP_DIR, plot = "pdf")

message("Consensus clustering complete. Results saved to: ", CCP_DIR)

# ---- Programmatic delta-area (CDF change) to guide k selection ----
# The "elbow" in the relative change in area under the CDF is a standard metric.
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

dx_pal <- c(ACC = "purple", ACA = "orange", ACX = "darkgreen", Other = "grey30")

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

# Build annotation data frame
ann_clust <- data.frame(
  Cluster   = pheno_t$Cluster_CCP,
  Diagnosis = pheno_t$Dx3,
  row.names = pheno_t$.sample_id
)

# Add more clinical variables if present
if ("tumor_stage" %in% colnames(pheno_t)) {
  ann_clust$Stage <- factor(pheno_t$tumor_stage)
}
if ("Ki67_index" %in% colnames(pheno_t)) {
  ki67 <- as.numeric(as.character(pheno_t$Ki67_index))
  ann_clust$Ki67 <- cut(ki67,
                        breaks = c(-Inf, 10, 30, Inf),
                        labels = c("Low", "Mid", "High"))
}
if ("Sex" %in% colnames(pheno_t)) {
  sex_raw <- as.character(pheno_t$Sex)
  ann_clust$Sex <- factor(dplyr::case_when(
    sex_raw == "1" ~ "Male",
    sex_raw == "2" ~ "Female",
    TRUE ~ sex_raw
  ))
}

# Color palettes (cluster_pal and dx_pal already defined in 8.4)
ann_clust_colors <- list(
  Cluster   = cluster_pal,
  Diagnosis = dx_pal[levels(ann_clust$Diagnosis)[levels(ann_clust$Diagnosis) %in% names(dx_pal)]]
)
if ("Stage" %in% colnames(ann_clust)) {
  stage_levs <- levels(ann_clust$Stage)
  stage_pal <- setNames(
    head(RColorBrewer::brewer.pal(max(3, length(stage_levs)), "YlOrRd"), length(stage_levs)),
    stage_levs
  )
  ann_clust_colors$Stage <- stage_pal
}
if ("Ki67" %in% colnames(ann_clust)) {
  ann_clust_colors$Ki67 <- c(Low = "#2166AC", Mid = "#F4A582", High = "#B2182B")
}
if ("Sex" %in% colnames(ann_clust)) {
  ann_clust_colors$Sex <- c(Male = "#4393C3", Female = "#D6604D")
}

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

# One-vs-rest contrasts for each cluster
design_clust <- model.matrix(~ 0 + Cluster_CCP, data = pheno_t)
colnames(design_clust) <- levels(pheno_t$Cluster_CCP)

fit_clust <- lmFit(expr_log2_t, design_clust)
fit_clust <- eBayes(fit_clust, robust = ROBUST_EBAYES)

# Build one-vs-rest contrasts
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

# Deduplicate: keep each protein assigned to the cluster where |logFC| is largest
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

message("\n---- 8.8.1 Alluvial: Cluster ↔ Diagnosis ----")

alluv_dx <- pheno_t %>%
  filter(!is.na(Dx3)) %>%
  dplyr::count(Cluster_CCP, Dx3) %>%
  dplyr::rename(Cluster = Cluster_CCP, Diagnosis = Dx3, Freq = n)

if (nrow(alluv_dx) > 0) {
  # Fisher test
  tbl_dx <- table(Cluster = pheno_t$Cluster_CCP, Diagnosis = pheno_t$Dx3)
  fisher_dx <- tryCatch(fisher.test(tbl_dx, simulate.p.value = TRUE, B = 10000),
                        error = function(e) NULL)
  if (!is.null(fisher_dx)) {
    message("Cluster × Diagnosis (Fisher): p = ", signif(fisher_dx$p.value, 4))
    clinical_assoc$Diagnosis_Fisher_p <- fisher_dx$p.value
  }
  dx_fisher_p <- if (!is.null(fisher_dx)) signif(fisher_dx$p.value, 3) else "NA"
  
  # Combined palette: cluster labels → cluster colors, diagnosis labels → dx colors
  strata_pal_dx <- c(cluster_pal, dx_pal)
  
  print(
    ggplot(alluv_dx,
           aes(axis1 = Cluster, axis2 = Diagnosis, y = Freq)) +
      # 1) Flows first (behind strata), colored by cluster
      geom_alluvium(aes(fill = Cluster), width = 1/5, alpha = 0.6) +
      scale_fill_manual(values = cluster_pal, guide = "none") +
      # 2) Strata on top, colored by their own label
      ggnewscale::new_scale_fill() +
      geom_stratum(aes(fill = after_stat(stratum)), width = 1/5, color = "grey40") +
      scale_fill_manual(values = strata_pal_dx, guide = "none") +
      geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.5) +
      scale_x_discrete(limits = c("Proteome Cluster", "Diagnosis"),
                       expand = c(0.15, 0.05)) +
      theme_minimal() +
      labs(title = paste0("Proteome cluster ↔ Diagnosis (Fisher p = ",
                          dx_fisher_p, ")"),
           y = "Number of samples") +
      theme(legend.position = "none",
            axis.text.y = element_blank(),
            axis.ticks = element_blank(),
            panel.grid = element_blank())
  )
}

# ==================================================================
# ---- 8.8.2  Alluvial: Cluster ↔ Methylation group ----
# ==================================================================

message("\n---- 8.8.2 Alluvial: Cluster ↔ Methylation group ----")

if ("Methylierungsgruppe" %in% colnames(pheno_t)) {
  mg_raw <- as.character(pheno_t$Methylierungsgruppe)
  # Keep only valid methylation groups (1–4), everything else → NA
  pheno_t$MethGroup <- ifelse(mg_raw %in% c("1", "2", "3", "4"),
                              paste0("MG", mg_raw), NA_character_)
  pheno_t$MethGroup <- factor(pheno_t$MethGroup,
                              levels = c("MG1", "MG2", "MG3", "MG4"))
  
  alluv_mg <- pheno_t %>%
    filter(!is.na(MethGroup)) %>%
    dplyr::count(Cluster_CCP, MethGroup) %>%
    dplyr::rename(Cluster = Cluster_CCP, Freq = n)
  
  if (nrow(alluv_mg) > 0 && dplyr::n_distinct(alluv_mg$MethGroup) > 1) {
    # Fisher test
    tbl_mg <- table(Cluster = pheno_t$Cluster_CCP, MethGroup = pheno_t$MethGroup)
    fisher_mg <- tryCatch(fisher.test(tbl_mg, simulate.p.value = TRUE, B = 10000),
                          error = function(e) NULL)
    if (!is.null(fisher_mg)) {
      message("Cluster × Methylation group (Fisher): p = ", signif(fisher_mg$p.value, 4))
      clinical_assoc$MethGroup_Fisher_p <- fisher_mg$p.value
    }
    mg_fisher_p <- if (!is.null(fisher_mg)) signif(fisher_mg$p.value, 3) else "NA"
    
    mg_pal <- c(MG1 = "grey20", MG2 = "grey45", MG3 = "grey65", MG4 = "grey85")
    
    # Combined palette: cluster labels → cluster colors, MG labels → grey scale
    strata_pal_mg <- c(cluster_pal, mg_pal)
    
    print(
      ggplot(alluv_mg,
             aes(axis1 = Cluster, axis2 = MethGroup, y = Freq)) +
        # 1) Flows first (behind strata), colored by cluster
        geom_alluvium(aes(fill = Cluster), width = 1/5, alpha = 0.6) +
        scale_fill_manual(values = cluster_pal, guide = "none") +
        # 2) Strata on top, colored by their own label
        ggnewscale::new_scale_fill() +
        geom_stratum(aes(fill = after_stat(stratum)), width = 1/5, color = "grey40") +
        scale_fill_manual(values = strata_pal_mg, guide = "none") +
        geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.5) +
        scale_x_discrete(limits = c("Proteome Cluster", "Methylation"),
                         expand = c(0.15, 0.05)) +
        theme_minimal() +
        labs(title = paste0("Proteome cluster ↔ Methylation group (Fisher p = ",
                            mg_fisher_p, ")"),
             y = "Number of samples") +
        theme(legend.position = "none",
              axis.text.y = element_blank(),
              axis.ticks = element_blank(),
              panel.grid = element_blank())
    )
  } else {
    message("  Too few methylation groups for alluvial plot.")
  }
} else {
  message("  Methylierungsgruppe column not found.")
}


# ==================================================================
# ---- 8.8.3  Mosaic bar: Cluster × tumor_stage ----
# ==================================================================

message("\n---- 8.8.3 Cluster × tumor_stage ----")

if ("tumor_stage" %in% colnames(pheno_t)) {
  stage_raw <- as.character(pheno_t$tumor_stage)
  stage_clean <- ifelse(stage_raw %in% c("", "x", "9"), NA, stage_raw)
  pheno_t$Stage_clean <- factor(stage_clean)
  
  tbl_stage <- table(Cluster = pheno_t$Cluster_CCP, Stage = stage_clean)
  if (all(dim(tbl_stage) > 0) && ncol(tbl_stage) > 1) {
    fisher_stage <- tryCatch(fisher.test(tbl_stage, simulate.p.value = TRUE, B = 10000),
                             error = function(e) NULL)
    if (!is.null(fisher_stage)) {
      message("Cluster × Stage (Fisher): p = ", signif(fisher_stage$p.value, 4))
      clinical_assoc$Stage_Fisher_p <- fisher_stage$p.value
    }
    stage_p <- if (!is.null(fisher_stage)) signif(fisher_stage$p.value, 3) else "NA"
    
    tbl_stage_df <- as.data.frame(tbl_stage, stringsAsFactors = TRUE)
    stage_levs <- levels(tbl_stage_df$Stage)
    stage_pal_fill <- setNames(
      head(RColorBrewer::brewer.pal(max(3, length(stage_levs)), "YlOrRd"), length(stage_levs)),
      stage_levs
    )
    print(
      ggplot(tbl_stage_df, aes(x = Cluster, y = Freq, fill = Stage)) +
        geom_col(position = "fill") +
        scale_fill_manual(values = stage_pal_fill, drop = FALSE, na.value = "grey60") +
        theme_minimal() +
        labs(title = paste0("Tumor stage per cluster (Fisher p = ", stage_p, ")"),
             x = "", y = "Proportion", fill = "Stage")
    )
  }
}

# ==================================================================
# ---- 8.8.4  Mosaic bar: Cluster × pT ----
# ==================================================================

message("\n---- 8.8.4 Cluster × pT ----")

if ("pT" %in% colnames(pheno_t)) {
  pt_raw <- as.character(pheno_t$pT)
  pt_clean <- ifelse(pt_raw %in% c("", "x", "9"), NA, pt_raw)
  pheno_t$pT_clean <- factor(pt_clean)
  
  tbl_pt <- table(Cluster = pheno_t$Cluster_CCP, pT = pt_clean)
  if (all(dim(tbl_pt) > 0) && ncol(tbl_pt) > 1) {
    fisher_pt <- tryCatch(fisher.test(tbl_pt, simulate.p.value = TRUE, B = 10000),
                          error = function(e) NULL)
    if (!is.null(fisher_pt)) {
      message("Cluster × pT (Fisher): p = ", signif(fisher_pt$p.value, 4))
      clinical_assoc$pT_Fisher_p <- fisher_pt$p.value
    }
    pt_p <- if (!is.null(fisher_pt)) signif(fisher_pt$p.value, 3) else "NA"
    
    tbl_pt_df <- as.data.frame(tbl_pt, stringsAsFactors = TRUE)
    pt_levs <- levels(tbl_pt_df$pT)
    pt_pal <- setNames(
      head(RColorBrewer::brewer.pal(max(3, length(pt_levs)), "PuBu"), length(pt_levs)),
      pt_levs
    )
    print(
      ggplot(tbl_pt_df, aes(x = Cluster, y = Freq, fill = pT)) +
        geom_col(position = "fill") +
        scale_fill_manual(values = pt_pal, drop = FALSE, na.value = "grey60") +
        theme_minimal() +
        labs(title = paste0("pT stage per cluster (Fisher p = ", pt_p, ")"),
             x = "", y = "Proportion", fill = "pT")
    )
  }
}

# ==================================================================
# ---- 8.8.5  Mosaic bar: Cluster × Functional activity ----
# ==================================================================

message("\n---- 8.8.5 Cluster × Functional activity ----")

if ("Functional_activ" %in% colnames(pheno_t)) {
  fa_raw <- as.character(pheno_t$Functional_activ)
  # 1 = functional, 2 = non-functional, 9/other = unknown
  fa_clean <- dplyr::case_when(
    fa_raw == "1" ~ "Functional",
    fa_raw == "2" ~ "Non-functional",
    fa_raw == "3" ~ "Sub-clinical",
    TRUE ~ NA_character_
  )
  pheno_t$FuncActiv <- factor(fa_clean,
                              levels = c("Functional", "Non-functional", "Sub-clinical"))
  
  tbl_fa <- table(Cluster = pheno_t$Cluster_CCP, FuncActiv = fa_clean)
  if (all(dim(tbl_fa) > 0) && ncol(tbl_fa) > 1) {
    fisher_fa <- tryCatch(fisher.test(tbl_fa, simulate.p.value = TRUE, B = 10000),
                          error = function(e) NULL)
    if (!is.null(fisher_fa)) {
      message("Cluster × Functional activity (Fisher): p = ", signif(fisher_fa$p.value, 4))
      clinical_assoc$FuncActiv_Fisher_p <- fisher_fa$p.value
    }
    fa_p <- if (!is.null(fisher_fa)) signif(fisher_fa$p.value, 3) else "NA"
    
    fa_pal <- c(Functional = "#E41A1C", `Non-functional` = "#377EB8",
                `Sub-clinical` = "#4DAF4A")
    
    tbl_fa_df <- as.data.frame(tbl_fa, stringsAsFactors = TRUE)
    print(
      ggplot(tbl_fa_df, aes(x = Cluster, y = Freq, fill = FuncActiv)) +
        geom_col(position = "fill") +
        scale_fill_manual(values = fa_pal, drop = FALSE, na.value = "grey60") +
        theme_minimal() +
        labs(title = paste0("Functional activity per cluster (Fisher p = ", fa_p, ")"),
             x = "", y = "Proportion", fill = "Functional\nactivity")
    )
  }
}

# ==================================================================
# ---- 8.8.6  Cluster × Ki67 (Kruskal-Wallis + violin) ----
# ==================================================================

message("\n---- 8.8.6 Cluster × Ki67 ----")

if ("Ki67_index" %in% colnames(pheno_t)) {
  ki67_num <- as.numeric(as.character(pheno_t$Ki67_index))
  ki67_valid <- is.finite(ki67_num)
  if (sum(ki67_valid) > 5) {
    kw_ki67 <- kruskal.test(ki67_num[ki67_valid] ~ pheno_t$Cluster_CCP[ki67_valid])
    message("Cluster × Ki67 (Kruskal-Wallis): p = ", signif(kw_ki67$p.value, 4))
    clinical_assoc$Ki67_KW_p <- kw_ki67$p.value
    
    print(
      ggplot(data.frame(Ki67 = ki67_num[ki67_valid],
                        Cluster = pheno_t$Cluster_CCP[ki67_valid]),
             aes(x = Cluster, y = Ki67, fill = Cluster)) +
        geom_violin(alpha = 0.5, linewidth = 0.4) +
        geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = paste0("Ki67 index by cluster (KW p = ",
                            signif(kw_ki67$p.value, 3), ")"),
             x = "", y = "Ki67 index (%)") +
        theme(legend.position = "none")
    )
  }
}

# ==================================================================
# ---- 8.8.7  Cluster × Tumor volume (Kruskal-Wallis) ----
# ==================================================================

message("\n---- 8.8.7 Cluster × Tumor volume ----")

if ("Tumor_volume" %in% colnames(pheno_t)) {
  vol_num <- as.numeric(as.character(pheno_t$Tumor_volume))
  vol_valid <- is.finite(vol_num)
  if (sum(vol_valid) > 5) {
    kw_vol <- kruskal.test(vol_num[vol_valid] ~ pheno_t$Cluster_CCP[vol_valid])
    message("Cluster × Tumor volume (Kruskal-Wallis): p = ", signif(kw_vol$p.value, 4))
    clinical_assoc$Volume_KW_p <- kw_vol$p.value
  }
}

# ==================================================================
# ---- 8.8.8  Cluster × Age at diagnosis (Kruskal-Wallis) ----
# ==================================================================

message("\n---- 8.8.8 Cluster × Age at diagnosis ----")

if ("Age_at_diagnosis" %in% colnames(pheno_t)) {
  age_num <- as.numeric(as.character(pheno_t$Age_at_diagnosis))
  age_valid <- is.finite(age_num)
  if (sum(age_valid) > 5) {
    kw_age <- kruskal.test(age_num[age_valid] ~ pheno_t$Cluster_CCP[age_valid])
    message("Cluster × Age at diagnosis (Kruskal-Wallis): p = ", signif(kw_age$p.value, 4))
    clinical_assoc$Age_KW_p <- kw_age$p.value
  }
}

# ==================================================================
# ---- 8.8.9  Cluster × Sex (Fisher) ----
# ==================================================================

message("\n---- 8.8.9 Cluster × Sex ----")

if ("Sex" %in% colnames(pheno_t)) {
  sex_raw <- as.character(pheno_t$Sex)
  sex_clean <- dplyr::case_when(sex_raw == "1" ~ "Male", sex_raw == "2" ~ "Female",
                                TRUE ~ NA_character_)
  tbl_sex <- table(Cluster = pheno_t$Cluster_CCP, Sex = sex_clean)
  if (all(dim(tbl_sex) > 0) && ncol(tbl_sex) > 1) {
    fisher_sex <- tryCatch(fisher.test(tbl_sex, simulate.p.value = TRUE, B = 10000),
                           error = function(e) NULL)
    if (!is.null(fisher_sex)) {
      message("Cluster × Sex (Fisher): p = ", signif(fisher_sex$p.value, 4))
      clinical_assoc$Sex_Fisher_p <- fisher_sex$p.value
    }
  }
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

# ==========================================================
# ---- 8.10  Pathway enrichment per cluster (cancer focus) ----
# ==========================================================

message("\n---- 8.10 Pathway enrichment per cluster (cancer-specific focus) ----")

# ---- Prepare gene set collections (loaded once, reused per cluster) ----
h_sets_8  <- msigdbr(species = "Homo sapiens", category = "H")
h_t2g_8   <- h_sets_8 %>% dplyr::select(gs_name, gene_symbol)

c6_sets_8 <- msigdbr(species = "Homo sapiens", category = "C6")
c6_t2g_8  <- c6_sets_8 %>% dplyr::select(gs_name, gene_symbol)

c2_cgp_8  <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP")
cgp_t2g_8 <- c2_cgp_8 %>% dplyr::select(gs_name, gene_symbol)

# Collector for cross-cluster comparison at the end
cluster_pathway_summary <- list()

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
MIN_PANEL_SIZE <-  5   # minimum panel size to consider
MAX_PANEL_SIZE <- 20   # maximum panel size
N_PERM         <- 1000 # permutations for significance testing

# ---- 8.13.1  Build candidate protein pool ----
message("---- 8.13.1 Building candidate protein pool ----")

# From each cluster's one-vs-rest limma results, take proteins that are
# significantly UP in that cluster (logFC > 0, FDR < 0.05).
# We want proteins that are POSITIVE markers (high in cluster = present by IHC).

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

# Deduplicate: if a protein appears for multiple clusters, assign to strongest
candidate_pool <- candidate_pool %>%
  dplyr::group_by(ProteinID) %>%
  dplyr::slice_max(abs(logFC), n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

message("Candidate pool: ", nrow(candidate_pool), " proteins across ",
        dplyr::n_distinct(candidate_pool$MarkerOf), " clusters")

# ---- Expression matrix for candidates (log2, tumor-only) ----
# Impute NA with row median for classification (simple, robust)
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

# Pre-rank candidates by absolute t-statistic (most discriminative first)
candidate_pool <- candidate_pool %>% dplyr::arrange(desc(abs(t)))

# Greedy forward selection: add one protein at a time, keep if accuracy improves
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

# ---- Choose optimal panel size ----
# Pick the smallest panel that reaches ≥95% of the maximum accuracy,
# but at least MIN_PANEL_SIZE proteins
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
