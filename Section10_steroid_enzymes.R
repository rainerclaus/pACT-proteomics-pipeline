############################################################
##                                                        ##
##  SECTION 10 — STEROID METABOLIZING ENZYME PROFILING    ##
##                                                        ##
############################################################
#
# Comprehensive proteomic analysis of steroidogenic enzyme
# abundance, co-regulation, and clinical relevance in pACT.
#
# NARRATIVE STRUCTURE:
#
#   PART A — UNSUPERVISED DISCOVERY (proteomics-first)
#     10.0   Gene panel (72 genes, 14 categories) + helpers
#     10.1   Detection table & coverage
#     10.2   Tumor vs Normal: differential abundance
#     10.2b  Shared setup (z-score matrix, annotations)
#     10.3   Steroid-only PCA
#     10.4   Steroid-only consensus clustering
#     10.5   Cluster-centric enzyme profiles (KW + limma)
#     10.6   Pairwise post-hoc (Dunn test)
#
#   PART B — PATHWAY BIOLOGY & ENZYME ACTIVITY
#     10.7   Functional pathway modules (14 modules)
#     10.8   Protein-ratio enzyme activity surrogates
#            (expanded with Wudy et al. JCEM 2025 ratios)
#     10.9   Zona-of-origin hypothesis test (ZR/ZF/ZG scores)
#     10.10  3betaHSD isoform paradox & delta5-pathway block
#     10.11  CYP11B1 block & THS pathway (ACC-defining)
#     10.12  Proteome-derived rewiring scores
#     10.13  Matched urine metabolomics states
#     10.14  Primary matched hypothesis tests
#     10.15  Secondary predictive models
#     10.16  Exploratory protein-metabolite wiring map
#
#   PART D — ADDITIONAL DOWNSTREAM INTERPRETATION
#     10.17  Broader enrichment (steroid-active vs -poor)
#     10.18  Clinical & survival correlations
#     10.19  Differentiation state scoring
#     10.20  Outlier analysis
#
#   PART E — SYNTHESIS
#     10.21  Integrated rewiring summary
#     10.22  Summary
#
# Design:
#   Part A is entirely unsupervised / proteomics-driven.
#   Part B tests specific pathway hypotheses from the proteomics.
#   Part C adds matched proteome–urine integration and small predictive models.
#   Part D extends interpretation toward clinical/phenotypic context.
#   Part E synthesizes convergent evidence for steroidogenic rewiring.
#
# Terminology: "protein abundance" throughout (not "expression").
#
# Prerequisites (from Sections 0-9):
#   pheno_a, pheno_t, expr_log2, expr_log2_t, expr_log2_imp,
#   z_score_normalized_data, protein_annot_filt, protein_annot_filt_de,
#   results (limma DE), GROUP_COLORS_TN, cluster_pal, dx_pal,
#   CHOSEN_K, cluster_levels, pheno_t$Cluster_CCP, pheno_t$Dx3,
#   pick_best_row_per_symbol(), zscore_rows_na_safe(),
#   DE_FDR, DE_LOGFC, LOG_PSEUDOCOUNT, ROBUST_EBAYES,
#   OUTDIR, COL_DIAGNOSIS

message("\n",strrep("#",60),"\n",
        "##  SECTION 10 -- STEROID METABOLIZING ENZYME PROFILING  ##\n",
        strrep("#",60),"\n")

SEC10_DIR <- file.path(OUTDIR, "Section10_steroid_enzymes")
dir.create(SEC10_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Required packages ----
if (!requireNamespace("gridExtra", quietly = TRUE)) install.packages("gridExtra")
if (!requireNamespace("dunn.test", quietly = TRUE)) install.packages("dunn.test")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(tibble)
  library(pheatmap); library(gridExtra); library(dunn.test)
})


###########################################################
##                                                       ##
##        PART A — UNSUPERVISED DISCOVERY                ##
##                                                       ##
###########################################################

# ==========================================================
# ---- 10.0  Gene panel + helpers ----
# ==========================================================
#
# COMPREHENSIVE STEROIDOGENESIS PANEL (72 genes, 14 categories)
# Covers cholesterol supply → import → CYP hydroxylation →
# HSD metabolism → conjugation → transport → regulation.

STEROID_GENES <- c(
  # 1. Cholesterol supply (de novo + uptake + trafficking)
  "HMGCR","HMGCS1","SQLE","DHCR7","CYP51A1",
  "LDLR","SCARB1","NPC1","NPC2","STARD3",
  # 2. Mitochondrial cholesterol import
  "STAR","TSPO","VDAC1",
  # 3. Core steroidogenic CYP hydroxylases
  "CYP11A1","CYP11B1","CYP11B2","CYP17A1","CYP21A2",
  # 4. Hydroxysteroid dehydrogenases
  "HSD3B1","HSD3B2","HSD11B1","HSD11B2",
  "HSD17B1","HSD17B2","HSD17B3","HSD17B4","HSD17B6",
  "HSD17B10","HSD17B12","HSD17B14",
  # 5. Aldo-keto reductases + carbonyl reductases
  "AKR1C1","AKR1C2","AKR1C3","AKR1C4","AKR1D1","CBR1",
  # 6. 5-alpha/beta reductases
  "SRD5A1","SRD5A2","SRD5A3",
  # 7. Conjugation & phase II metabolism
  "SULT2A1","SULT1E1","PAPSS2","STS",
  "UGT2B7","UGT2B15","UGT2B17","COMT",
  # 8. Electron transfer & cofactors
  "POR","FDX1","FDXR","CYB5A","H6PD","G6PD",
  # 9. CYP3A family
  "CYP3A4","CYP3A5","CYP3A7",
  # 10. Estrogen metabolism
  "CYP19A1","CYP1A1","CYP1B1",
  # 11. Steroidogenic regulation
  "NR5A1","NR0B1","MC2R","MRAP","NR4A1","NR4A2",
  # 12. Steroid transport
  "ABCB1","ABCC1","ABCG2","SLCO2B1","SLC10A6",
  # 13. Oxysterol / bile acid
  "CYP7B1","CYP27A1"
)
message("Steroid enzyme panel: ", length(STEROID_GENES), " genes defined")

# ---- Category definitions ----
CATEGORY_LEVELS <- c(
  "Cholesterol supply","Cholesterol import","CYP hydroxylases","HSDs",
  "AKR/carbonyl reductases","5a/b-reductases","Conjugation & phase II",
  "Electron transfer & cofactors","CYP3A family","Estrogen metabolism",
  "Steroidogenic regulation","Steroid transport","Oxysterol/bile acid","Other")

assign_steroid_category <- function(g) {
  dplyr::case_when(
    g %in% c("HMGCR","HMGCS1","SQLE","DHCR7","CYP51A1",
             "LDLR","SCARB1","NPC1","NPC2","STARD3")            ~ "Cholesterol supply",
    g %in% c("STAR","TSPO","VDAC1")                             ~ "Cholesterol import",
    g %in% c("CYP11A1","CYP11B1","CYP11B2","CYP17A1","CYP21A2")~ "CYP hydroxylases",
    g %in% c("HSD3B1","HSD3B2","HSD11B1","HSD11B2","HSD17B1",
             "HSD17B2","HSD17B3","HSD17B4","HSD17B6",
             "HSD17B10","HSD17B12","HSD17B14")                   ~ "HSDs",
    g %in% c("AKR1C1","AKR1C2","AKR1C3","AKR1C4","AKR1D1","CBR1") ~ "AKR/carbonyl reductases",
    g %in% c("SRD5A1","SRD5A2","SRD5A3")                        ~ "5a/b-reductases",
    g %in% c("SULT2A1","SULT1E1","PAPSS2","STS",
             "UGT2B7","UGT2B15","UGT2B17","COMT")               ~ "Conjugation & phase II",
    g %in% c("POR","FDX1","FDXR","CYB5A","H6PD","G6PD")        ~ "Electron transfer & cofactors",
    g %in% c("CYP3A4","CYP3A5","CYP3A7")                       ~ "CYP3A family",
    g %in% c("CYP19A1","CYP1A1","CYP1B1")                      ~ "Estrogen metabolism",
    g %in% c("NR5A1","NR0B1","MC2R","MRAP","NR4A1","NR4A2")    ~ "Steroidogenic regulation",
    g %in% c("ABCB1","ABCC1","ABCG2","SLCO2B1","SLC10A6")      ~ "Steroid transport",
    g %in% c("CYP7B1","CYP27A1")                                ~ "Oxysterol/bile acid",
    TRUE                                                         ~ "Other")
}

cat_cols <- c(
  "Cholesterol supply"="#8DD3C7","Cholesterol import"="#E41A1C",
  "CYP hydroxylases"="#377EB8","HSDs"="#4DAF4A",
  "AKR/carbonyl reductases"="#984EA3","5a/b-reductases"="#FF7F00",
  "Conjugation & phase II"="#A65628","Electron transfer & cofactors"="#F781BF",
  "CYP3A family"="#999999","Estrogen metabolism"="#E7298A",
  "Steroidogenic regulation"="#66A61E","Steroid transport"="#E6AB02",
  "Oxysterol/bile acid"="#A6761D","Other"="#CCCCCC")

# ---- Helper functions (base R, grepl-fallback for protein groups) ----
find_best_proteinid <- function(symbol, mat, annot) {
  sv <- as.character(annot$SYMBOL); pv <- as.character(annot$ProteinID); im <- pv %in% rownames(mat)
  idx <- which(sv == symbol & im)
  if(length(idx)==0){p<-paste0("(^|;|,|\\s)",symbol,"($|;|,|\\s)"); idx<-which(grepl(p,sv)&im)}
  if(length(idx)==0) return(NA_character_); pids<-pv[idx]
  if(length(pids)==1) return(pids)
  v<-apply(mat[pids,,drop=FALSE],1,var,na.rm=TRUE); pids[which.max(v)]
}

pick_best_row_per_symbol <- function(symbols, mat, annot_tbl) {
  sv<-as.character(annot_tbl$SYMBOL); pv<-as.character(annot_tbl$ProteinID); im<-pv %in% rownames(mat)
  op<-character(0); os<-character(0)
  for(sym in symbols){
    idx<-which(sv==sym & im)
    if(length(idx)==0){p<-paste0("(^|;|,|\\s)",sym,"($|;|,|\\s)"); idx<-which(grepl(p,sv)&im)}
    if(length(idx)==0) next; pids<-pv[idx]
    if(length(pids)==1){op<-c(op,pids);os<-c(os,sym);next}
    v<-apply(mat[pids,,drop=FALSE],1,var,na.rm=TRUE); op<-c(op,pids[which.max(v)]);os<-c(os,sym)}
  out<-op; names(out)<-os; out
}

find_de_result <- function(sym, results_df) {
  sv<-as.character(results_df$SYMBOL); idx<-which(sv==sym)
  if(length(idx)==0){p<-paste0("(^|;|,|\\s)",sym,"($|;|,|\\s)"); idx<-which(grepl(p,sv))}
  if(length(idx)==0) return(results_df[0,])
  dr<-results_df[idx,,drop=FALSE]; dr[order(dr$adj.P.Val),][1,,drop=FALSE]
}

# ---- Functional pathway modules (biologically coherent) ----
STEROID_MODULES <- list(
  Cholesterol_supply       = c("HMGCR","HMGCS1","SQLE","LDLR","SCARB1","NPC1"),
  Cholesterol_import       = c("STAR","TSPO","VDAC1"),
  Mito_initiation          = c("CYP11A1","FDX1","FDXR"),
  Androgenic_routing       = c("CYP17A1","CYB5A","AKR1C3","HSD17B3"),
  Corticosteroid_completion= c("CYP11B1","CYP11B2","CYP21A2","POR"),
  bHSD3_axis               = c("HSD3B1","HSD3B2"),
  Conjugation_sulfation    = c("SULT2A1","SULT1E1","PAPSS2","STS"),
  Glucuronidation          = c("UGT2B7","UGT2B15","UGT2B17"),
  AKR_metabolism           = c("AKR1C1","AKR1C2","AKR1C3","AKR1C4","AKR1D1"),
  Electron_transfer        = c("FDX1","FDXR","POR","CYB5A","H6PD","G6PD"),
  Estrogen_pathway         = c("CYP19A1","HSD17B1","CYP1A1","CYP1B1","SULT1E1"),
  Steroidogenic_regulation = c("NR5A1","NR0B1","MC2R","MRAP","NR4A1"),
  Steroid_export           = c("ABCB1","ABCC1","ABCG2"),
  Fetal_steroidogenesis    = c("CYP3A7","CYP17A1","CYB5A","SULT2A1"))
module_cols <- c(
  Cholesterol_supply="#8DD3C7",Cholesterol_import="#E41A1C",
  Mito_initiation="#377EB8",Androgenic_routing="#FF7F00",
  Corticosteroid_completion="#4DAF4A",bHSD3_axis="#984EA3",
  Conjugation_sulfation="#A65628",Glucuronidation="#FDBF6F",
  AKR_metabolism="#F781BF",Electron_transfer="#66C2A5",
  Estrogen_pathway="#E7298A",Steroidogenic_regulation="#66A61E",
  Steroid_export="#E6AB02",Fetal_steroidogenesis="#B3B3B3")

# ---- Protein ratios (enzyme activity surrogates) ----
# Classical ratios + Wudy et al. JCEM 2025 metabolomics-inspired additions
RATIO_DEFS <- list(
  # --- Classical proteomics ratios ---
  list(name="HSD3B2/HSD3B1",      num="HSD3B2", den="HSD3B1",
       bio="Adrenal vs peripheral 3bHSD isoform switch"),
  list(name="STAR/CYP11A1",       num="STAR",    den="CYP11A1",
       bio="Cholesterol import vs side-chain cleavage"),
  list(name="CYP17A1/CYP11B1",    num="CYP17A1", den="CYP11B1",
       bio="Androgenic routing vs glucocorticoid completion"),
  list(name="CYP17A1/CYP11B2",    num="CYP17A1", den="CYP11B2",
       bio="Androgenic routing vs mineralocorticoid completion"),
  list(name="SULT2A1/STS",        num="SULT2A1", den="STS",
       bio="Sulfation vs desulfation balance"),
  list(name="FDX1/POR",           num="FDX1",    den="POR",
       bio="Mitochondrial vs microsomal electron transfer"),
  list(name="CYB5A/POR",          num="CYB5A",   den="POR",
       bio="CYP17A1 lyase cofactor vs general microsomal"),
  list(name="CYP19A1/CYP17A1",    num="CYP19A1", den="CYP17A1",
       bio="Estrogen vs androgen pathway routing"),
  list(name="HMGCR/LDLR",         num="HMGCR",   den="LDLR",
       bio="De novo synthesis vs uptake cholesterol supply"),
  list(name="NR5A1/NR0B1",        num="NR5A1",   den="NR0B1",
       bio="SF-1 activation vs DAX1 repression"),
  list(name="STAR/TSPO",          num="STAR",    den="TSPO",
       bio="Classical vs alternative mito cholesterol import"),
  list(name="AKR1D1/SRD5A1",      num="AKR1D1",  den="SRD5A1",
       bio="5-beta (bile) vs 5-alpha (androgen) reduction"),
  # --- Wudy JCEM 2025 metabolomics-derived ratios ---
  # These mirror precursor/product ratios from urinary GC-MS
  list(name="CYP11B1/CYP21A2",    num="CYP11B1", den="CYP21A2",
       bio="11-hydroxylase step (THS pathway; reduced in pACTs, Wudy 2025)"),
  list(name="CYP17A1*CYB5A",      num=c("CYP17A1","CYB5A"), den="HSD3B2",
       bio="17,20-lyase capacity vs 3bHSD (Delta5 block; Wudy 2025)"),
  list(name="CYP17A1/CYP11B2",    num="CYP17A1", den="CYP11B2",
       bio="Androgen vs corticosterone routing (THB reduced in ACC; Wudy 2025)"),
  list(name="SRD5A1/AKR1D1",      num="SRD5A1",  den="AKR1D1",
       bio="5a-reductase vs 5b-reductase (elevated in ACC; Wudy 2025)")
)

# Remove duplicate ratio names (CYP17A1/CYP11B2 appears twice)
RATIO_DEFS <- RATIO_DEFS[!duplicated(sapply(RATIO_DEFS, `[[`, "name"))]

fisher_z_test <- function(r1,r2,n1,n2) {
  r1<-pmin(pmax(r1,-0.999),0.999); r2<-pmin(pmax(r2,-0.999),0.999)
  2*pnorm(-abs((atanh(r1)-atanh(r2))/sqrt(1/(n1-3)+1/(n2-3))))
}

# ---- Zona-of-origin signature genes (Wudy 2025 hypothesis) ----
# The metabolomics data suggest zona reticularis as common origin for
# both pACAs and pACCs (Delta5-steroid dominance = low 3bHSD + high lyase)
ZONA_SIGNATURES <- list(
  Zona_Reticularis = c("CYB5A","SULT2A1","CYP17A1","AKR1C3","SLC27A2","TSPAN12"),
  Zona_Fasciculata = c("CYP11B1","CYP21A2","MC2R","MRAP","HSD3B2","CYP11A1"),
  Zona_Glomerulosa = c("CYP11B2","DAB2","VSNL1","WNT4","AGTR1"),
  Fetal_adrenal    = c("IGF2","DLK1","CYP17A1","CYB5A","SULT2A1","FRZB","CYP3A7"),
  Mature_cortex    = c("HSD3B2","CYP11B1","CYP11B2","CYP21A2","MC2R","STAR","CYP11A1")
)

# ---- Curated known biochemical interactions (54 edges) ----
known_interactions <- tibble::tribble(~from, ~to, ~relation,
  "LDLR","NPC1","LDL cholesterol -> endosomal trafficking",
  "SCARB1","STAR","HDL cholesterol -> mito import",
  "NPC1","NPC2","Endosomal cholesterol handoff",
  "NPC2","STAR","Endosome -> mito transfer",
  "HMGCR","SQLE","De novo cholesterol pathway",
  "SQLE","DHCR7","De novo cholesterol pathway",
  "STAR","CYP11A1","Cholesterol -> pregnenolone",
  "TSPO","STAR","Mito import cooperation",
  "VDAC1","TSPO","Outer mito membrane complex",
  "CYP11A1","CYP17A1","Pregnenolone -> 17OH-pregnenolone",
  "CYP11A1","HSD3B2","Pregnenolone -> progesterone",
  "HSD3B2","CYP21A2","Progesterone -> 11-deoxycortisol",
  "HSD3B2","CYP17A1","Progesterone -> 17OH-progesterone",
  "CYP21A2","CYP11B1","11-deoxycortisol -> cortisol",
  "CYP21A2","CYP11B2","11-deoxycorticosterone -> aldosterone",
  "CYP17A1","CYB5A","Lyase activity allosteric activation",
  "CYP17A1","HSD17B3","Androstenedione -> testosterone",
  "CYP17A1","AKR1C3","Androstenedione -> testosterone (alt)",
  "CYP17A1","SULT2A1","DHEA -> DHEA-S",
  "CYP19A1","HSD17B1","Estrone -> estradiol",
  "CYP19A1","CYP1A1","Estradiol -> 2-OH-estradiol",
  "CYP19A1","CYP1B1","Estradiol -> 4-OH-estradiol",
  "CYP1A1","COMT","Catechol estrogen methylation",
  "CYP1B1","COMT","Catechol estrogen methylation",
  "SULT2A1","PAPSS2","PAPS cofactor for DHEA sulfation",
  "STS","SULT2A1","Sulfatase <-> sulfotransferase",
  "SULT1E1","PAPSS2","PAPS cofactor for estrogen sulfation",
  "SRD5A1","UGT2B17","DHT -> DHT-glucuronide",
  "AKR1C2","UGT2B7","3-alpha-diol -> glucuronide",
  "POR","CYP17A1","Electron donor (microsomal)",
  "POR","CYP21A2","Electron donor (microsomal)",
  "POR","CYP19A1","Electron donor (microsomal)",
  "POR","CYP3A4","Electron donor (microsomal)",
  "FDXR","FDX1","Electron transfer chain (mito)",
  "FDX1","CYP11A1","Electron donor (mito)",
  "FDX1","CYP11B1","Electron donor (mito)",
  "FDX1","CYP11B2","Electron donor (mito)",
  "H6PD","HSD11B1","ER NADPH for cortisone reductase",
  "HSD11B1","HSD11B2","Cortisol <-> cortisone",
  "SRD5A1","AKR1C1","DHT downstream metabolism",
  "SRD5A1","AKR1C2","5-alpha-reduced steroid metabolism",
  "AKR1D1","AKR1C4","5-beta -> 3-alpha reduction (bile acid)",
  "MC2R","MRAP","ACTH receptor complex",
  "MC2R","STAR","ACTH -> STAR transcription",
  "MC2R","CYP11A1","ACTH -> steroidogenic enzyme induction",
  "NR5A1","STAR","SF-1 transcriptional activation",
  "NR5A1","CYP11A1","SF-1 transcriptional activation",
  "NR5A1","CYP17A1","SF-1 transcriptional activation",
  "NR0B1","NR5A1","DAX1 repression of SF-1 targets",
  "ABCB1","HSD11B2","Cortisol efflux reduces inactivation need",
  "ABCC1","SULT2A1","Sulfated steroid efflux",
  "SLCO2B1","STS","Sulfated steroid uptake -> desulfation",
  "CYP27A1","CYP7B1","27-OH-cholesterol -> 7a-hydroxylation",
  "CYP7B1","HSD3B1","7a-OH-DHEA metabolism"
)

message("Panel: ",length(STEROID_GENES)," genes, ",length(STEROID_MODULES)," modules, ",
        length(RATIO_DEFS)," ratios, ",nrow(known_interactions)," interactions, ",
        length(ZONA_SIGNATURES)," zona signatures defined")

# ==========================================================
# ---- 10.1  Detection table ----
# ==========================================================
message("\n---- 10.1 Detection table ----")

detection_list <- lapply(STEROID_GENES, function(sym) {
  ps<-find_best_proteinid(sym,expr_log2,protein_annot_filt)
  pl<-find_best_proteinid(sym,expr_log2_imp,protein_annot_filt_de)
  pr<-find_best_proteinid(sym,as.matrix(expr_a),protein_annot)
  is<-!is.na(ps); il<-!is.na(pl); ir<-!is.na(pr)
  bp<-dplyr::coalesce(ps,pl,pr)
  nn<-nt<-NA_integer_; mn<-mt<-NA_real_
  if(!is.na(bp)&&bp %in% rownames(expr_a)){
    nids<-pheno_a$.sample_id[pheno_a$Group=="normal"]; tids<-pheno_a$.sample_id[pheno_a$Group=="tumor"]
    vn<-as.numeric(expr_a[bp,intersect(nids,colnames(expr_a))])
    vt<-as.numeric(expr_a[bp,intersect(tids,colnames(expr_a))])
    nn<-sum(!is.na(vn));nt<-sum(!is.na(vt))
    mn<-mean(log2(vn+LOG_PSEUDOCOUNT),na.rm=TRUE);mt<-mean(log2(vt+LOG_PSEUDOCOUNT),na.rm=TRUE)}
  dr<-find_de_result(sym, results)
  lfc<-if(nrow(dr)>0) as.numeric(dr$logFC[1]) else NA_real_
  ap<-if(nrow(dr)>0) as.numeric(dr$adj.P.Val[1]) else NA_real_
  tibble::tibble(Gene=sym, Category=assign_steroid_category(sym),
    ProteinID=ifelse(is.na(bp),"--",bp), In_Strict=is, In_Liberal=il,
    Status=dplyr::case_when(is~"Strict+Liberal",il~"Liberal only",ir~"Raw only",TRUE~"Not detected"),
    N_normal=nn, N_tumor=nt, Mean_log2_N=round(mn,2), Mean_log2_T=round(mt,2),
    logFC_TvN=round(lfc,3), adj_P_Val=signif(ap,4))
})
detection_df <- dplyr::bind_rows(detection_list)
write.csv(detection_df,file.path(SEC10_DIR,"10.1_detection.csv"),row.names=FALSE)

message("\nDetection summary (", nrow(detection_df), " genes in panel):")
print(table(detection_df$Status))

# Per-category coverage
cat_det <- detection_df %>% dplyr::group_by(Category) %>%
  dplyr::summarise(n_panel=dplyr::n(), n_strict=sum(In_Strict),
    n_liberal=sum(In_Liberal & !In_Strict), n_detected=sum(Status!="Not detected"),
    pct=round(100*n_detected/n_panel,0),
    genes_missing=paste(Gene[Status=="Not detected"],collapse=", "), .groups="drop") %>%
  dplyr::arrange(dplyr::desc(n_panel))
print(as.data.frame(cat_det %>% dplyr::select(-genes_missing)))
if(any(cat_det$genes_missing!="")){
  message("\nMissing genes by category:")
  for(i in seq_len(nrow(cat_det)))
    if(cat_det$genes_missing[i]!="") message("  ",cat_det$Category[i],": ",cat_det$genes_missing[i])}

# Plot: detection by status
ds<-detection_df %>% dplyr::count(Status)
print(ggplot(ds,aes(x=Status,y=n,fill=Status))+geom_col(alpha=0.85)+geom_text(aes(label=n),vjust=-0.5)+
  scale_fill_manual(values=c("Strict+Liberal"="steelblue","Liberal only"="darkorange",
    "Raw only"="grey50","Not detected"="grey80"))+
  scale_y_continuous(breaks=function(x) seq(0,max(x),by=max(1,ceiling(max(x)/10))))+
  theme_minimal()+labs(title=paste0("Steroid enzyme detection (",sum(ds$n[ds$Status!="Not detected"]),
    "/",sum(ds$n)," detected)"),x="",y="Count")+theme(legend.position="none",
    axis.text.x=element_text(angle=25,hjust=1)))

# Plot: tier per category
n_strict<-sum(detection_df$Status=="Strict+Liberal"); n_liberal<-sum(detection_df$Status=="Liberal only")
n_raw<-sum(detection_df$Status=="Raw only"); n_notdet<-sum(detection_df$Status=="Not detected")
cat_tier<-detection_df %>% dplyr::mutate(Category=factor(Category,levels=rev(CATEGORY_LEVELS)),
  Tier=factor(Status,levels=c("Strict+Liberal","Liberal only","Raw only","Not detected")))
print(ggplot(cat_tier,aes(x=Category,fill=Tier))+geom_bar(alpha=0.85,position="stack")+coord_flip()+
  scale_fill_manual(values=c("Strict+Liberal"="steelblue","Liberal only"="darkorange",
    "Raw only"="#B0B0B0","Not detected"="#E8E8E8"),
    labels=c(paste0("Strict+Liberal (n=",n_strict,")"),paste0("Liberal only (n=",n_liberal,")"),
      paste0("Raw only (n=",n_raw,")"),paste0("Not detected (n=",n_notdet,")")))+
  scale_y_continuous(breaks=function(x)seq(0,max(x),by=1))+theme_minimal()+
  labs(title=paste0("Detection tier per category (",n_strict+n_liberal+n_raw,"/",nrow(detection_df)," detected)"),
    x="",y="Number of genes",fill="")+theme(legend.position="top"))


# ==========================================================
# ---- 10.2  TUMOR vs NORMAL: differential abundance ----
# ==========================================================
message("\n---- 10.2 Tumor vs Normal differential abundance ----")

detected_strict<-detection_df %>% dplyr::filter(In_Strict) %>% dplyr::pull(Gene)
detected_liberal_only<-detection_df %>% dplyr::filter(!In_Strict,In_Liberal) %>% dplyr::pull(Gene)
detected_raw_only<-detection_df %>% dplyr::filter(!In_Strict,!In_Liberal,Status=="Raw only") %>% dplyr::pull(Gene)
detected_all<-c(detected_strict,detected_liberal_only)
detected_all_extended<-c(detected_all, detected_raw_only)

message("Detected: strict=",length(detected_strict),"  liberal=",length(detected_liberal_only),
  "  raw=",length(detected_raw_only),"  total_usable=",length(detected_all_extended),"/",length(STEROID_GENES))

# Collect abundance data
sl<-list()
for(sym in detected_all_extended){
  if(sym %in% detected_strict){pid<-find_best_proteinid(sym,expr_log2,protein_annot_filt);mu<-expr_log2;src<-"strict"
  } else if(sym %in% detected_liberal_only){pid<-find_best_proteinid(sym,expr_log2_imp,protein_annot_filt_de);mu<-expr_log2_imp;src<-"liberal"
  } else {pid<-find_best_proteinid(sym,expr_log2_imp,protein_annot_filt_de)
    if(!is.na(pid)){mu<-expr_log2_imp;src<-"raw_imp"} else {
      pid<-find_best_proteinid(sym,as.matrix(expr_a),protein_annot)
      if(!is.na(pid)){mu<-log2(as.matrix(expr_a)+LOG_PSEUDOCOUNT);src<-"raw"} else next}}
  if(is.na(pid)) next; v<-as.numeric(mu[pid,]); names(v)<-colnames(mu)
  sl[[sym]]<-tibble::tibble(Gene=sym,Sample=names(v),Abundance=v,Source=src)}
steroid_long<-dplyr::bind_rows(sl) %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id")) %>%
  dplyr::filter(!is.na(Group)) %>%
  dplyr::mutate(Category=assign_steroid_category(Gene),Category=factor(Category,levels=CATEGORY_LEVELS))

# Facet labels with stats
stl<-steroid_long %>% dplyr::group_by(Gene,Category) %>%
  dplyr::summarise(p_val=tryCatch(wilcox.test(Abundance[Group=="tumor"],Abundance[Group=="normal"])$p.value,
    error=function(e)NA_real_),.groups="drop") %>%
  dplyr::left_join(detection_df %>% dplyr::select(Gene,logFC_TvN,adj_P_Val,Status),by="Gene") %>%
  dplyr::mutate(tier_mark=dplyr::case_when(Status=="Liberal only"~"*",Status=="Raw only"~"\u2020",TRUE~""),
    fl=paste0(Gene,tier_mark,"\n(p=",ifelse(is.finite(p_val),signif(p_val,2),"NA"),
      ifelse(is.finite(logFC_TvN),paste0(", FC=",round(logFC_TvN,2)),""),")")) %>%
  dplyr::arrange(Category,dplyr::desc(abs(logFC_TvN)))
steroid_long<-steroid_long %>% dplyr::left_join(stl %>% dplyr::select(Gene,fl),by="Gene") %>%
  dplyr::mutate(fl=factor(fl,levels=stl$fl))

# Violin panel
ng<-dplyr::n_distinct(steroid_long$Gene); nc<-6; nr<-ceiling(ng/nc)
cp<-ggplot(steroid_long,aes(x=Group,y=Abundance,color=Group))+
  geom_violin(fill=NA,linewidth=0.4,alpha=0.5)+geom_jitter(width=0.12,size=1.2,alpha=0.55)+
  scale_color_manual(values=GROUP_COLORS_TN)+facet_wrap(~fl,scales="free_y",ncol=nc)+
  theme_minimal(base_size=10)+labs(title=paste0("Steroid enzyme abundance: Normal vs Tumor (",ng,"/",length(STEROID_GENES)," detected)"),
    subtitle="* = liberal only, \u2020 = raw only",x="",y="log2 abundance")+
  theme(legend.position="none",strip.text=element_text(size=7.5,face="bold"))
print(cp); ggsave(file.path(SEC10_DIR,"10.2_violin_combined.pdf"),cp,width=nc*2.5,height=nr*2.8,limitsize=FALSE)

# Volcano
sde<-detection_df %>% dplyr::filter(Status!="Not detected") %>%
  dplyr::mutate(Category=factor(assign_steroid_category(Gene),levels=CATEGORY_LEVELS),
    significant=!is.na(adj_P_Val)&adj_P_Val<DE_FDR&!is.na(logFC_TvN)&abs(logFC_TvN)>DE_LOGFC,
    nlp=ifelse(is.finite(adj_P_Val)&adj_P_Val>0,-log10(adj_P_Val),NA_real_),
    sig_star=dplyr::case_when(is.na(adj_P_Val)~"",adj_P_Val<0.001~"***",adj_P_Val<0.01~"**",
      adj_P_Val<0.05~"*",adj_P_Val<0.1~"+",TRUE~""))
bg<-results %>% dplyr::mutate(logFC=as.numeric(logFC),adj.P.Val=as.numeric(adj.P.Val),
  nlp=ifelse(is.finite(adj.P.Val)&adj.P.Val>0,-log10(adj.P.Val),NA_real_)) %>%
  dplyr::filter(is.finite(logFC),is.finite(nlp))
fg<-sde %>% dplyr::filter(is.finite(logFC_TvN),is.finite(nlp))
vp<-ggplot()+geom_point(data=bg,aes(x=logFC,y=nlp),color="grey80",size=0.6,alpha=0.4)+
  geom_hline(yintercept=-log10(DE_FDR),linetype="dashed",linewidth=0.4)+
  geom_vline(xintercept=c(-DE_LOGFC,DE_LOGFC),linetype="dashed",linewidth=0.4)+
  geom_point(data=fg,aes(x=logFC_TvN,y=nlp,color=Category,shape=significant),size=3.5,alpha=0.9)+
  scale_color_manual(values=cat_cols)+scale_shape_manual(values=c("TRUE"=17,"FALSE"=16))+
  ggrepel::geom_text_repel(data=fg,aes(x=logFC_TvN,y=nlp,label=Gene),size=3,fontface="bold",max.overlaps=30)+
  theme_minimal()+labs(title="Volcano: steroid enzymes in proteome context",x="log2 FC (T vs N)",y="-log10 adj.P")
print(vp); ggsave(file.path(SEC10_DIR,"10.2_volcano.pdf"),vp,width=10,height=7)

# Lollipop
rd<-sde %>% dplyr::filter(is.finite(logFC_TvN)) %>% dplyr::arrange(logFC_TvN)
lp<-ggplot(rd,aes(x=logFC_TvN,y=reorder(Gene,logFC_TvN),color=Category))+
  geom_segment(aes(xend=0,yend=reorder(Gene,logFC_TvN)),linewidth=0.6,alpha=0.7)+
  geom_point(aes(size=nlp,shape=significant),alpha=0.85)+scale_color_manual(values=cat_cols)+
  scale_size_continuous(range=c(2,7))+scale_shape_manual(values=c("TRUE"=17,"FALSE"=16))+
  geom_text(aes(label=sig_star),hjust=ifelse(rd$logFC_TvN>0,-0.8,1.8),size=3.5,color="grey30")+
  geom_vline(xintercept=0)+geom_vline(xintercept=c(-DE_LOGFC,DE_LOGFC),linetype="dashed",color="grey60")+
  theme_minimal()+labs(title="Steroid enzymes ranked by fold-change",x="log2 FC",y="")+
  theme(axis.text.y=element_text(size=8,face="bold"))
print(lp); ggsave(file.path(SEC10_DIR,"10.2_lollipop.pdf"),lp,width=10,height=max(5,nrow(rd)*0.3))

# Category bar
cr<-sde %>% dplyr::filter(is.finite(logFC_TvN)) %>% dplyr::group_by(Category) %>%
  dplyr::summarise(n=dplyr::n(),mfc=mean(logFC_TvN),se=sd(logFC_TvN)/sqrt(dplyr::n()),
    ns=sum(significant,na.rm=TRUE),
    cp=tryCatch({if(dplyr::n()>=3)t.test(logFC_TvN)$p.value else NA_real_},error=function(e)NA_real_),
    .groups="drop") %>%
  dplyr::mutate(ss=dplyr::case_when(is.na(cp)~"",cp<0.001~"***",cp<0.01~"**",cp<0.05~"*",cp<0.1~"+",TRUE~""))
print(ggplot(cr,aes(x=mfc,y=reorder(Category,mfc),fill=Category))+geom_col(alpha=0.8)+
  geom_errorbarh(aes(xmin=mfc-se,xmax=mfc+se),height=0.25,color="grey30")+
  geom_text(aes(label=paste0(ss," (n=",n,")")),hjust=ifelse(cr$mfc>0,-0.05,1.05),size=3)+
  scale_fill_manual(values=cat_cols,guide="none")+geom_vline(xintercept=0)+theme_minimal()+
  labs(title="Category mean FC (T vs N)",x="Mean log2 FC",y=""))
write.csv(sde %>% dplyr::arrange(logFC_TvN),file.path(SEC10_DIR,"10.2_DE_ranked.csv"),row.names=FALSE)


# ==========================================================
# Build z-score matrix for all downstream analyses
# ==========================================================
steroid_sel<-pick_best_row_per_symbol(detected_all_extended,z_score_normalized_data,protein_annot_filt)
strict_mat<-if(length(steroid_sel)>0){m<-z_score_normalized_data[steroid_sel,,drop=FALSE];rownames(m)<-names(steroid_sel);m} else NULL
liberal_sel<-list()
for(sym in detected_liberal_only){if(sym %in% names(steroid_sel)) next
  pid<-find_best_proteinid(sym,expr_log2_imp,protein_annot_filt_de); if(!is.na(pid)) liberal_sel[[sym]]<-pid}
lib_z<-if(length(liberal_sel)>0){m<-zscore_rows_na_safe(expr_log2_imp[unlist(liberal_sel),pheno_a$.sample_id,drop=FALSE],na_to_zero=TRUE);rownames(m)<-names(liberal_sel);m} else NULL
raw_sel<-list()
for(sym in detected_raw_only){
  if(sym %in% names(steroid_sel)||sym %in% names(liberal_sel)) next
  pid<-find_best_proteinid(sym,expr_log2_imp,protein_annot_filt_de)
  if(is.na(pid)) pid<-find_best_proteinid(sym,as.matrix(expr_a),protein_annot)
  if(!is.na(pid)&&pid %in% rownames(expr_log2_imp)) raw_sel[[sym]]<-pid}
raw_z<-if(length(raw_sel)>0){m<-zscore_rows_na_safe(expr_log2_imp[unlist(raw_sel),pheno_a$.sample_id,drop=FALSE],na_to_zero=TRUE);rownames(m)<-names(raw_sel);m} else NULL
hm_steroid<-rbind(strict_mat,lib_z,raw_z)
message("Z-score matrix: ",nrow(hm_steroid)," genes x ",ncol(hm_steroid)," samples")

# ==========================================================
# ---- 10.2b  SHARED SETUP ----
# ==========================================================
STEROID_READY <- !is.null(hm_steroid) && nrow(hm_steroid) >= 3
if(!STEROID_READY){message("Fewer than 3 enzymes -- skipping 10.3-10.22.")
} else {
  message("STEROID_READY = TRUE  (",nrow(hm_steroid)," genes)")
  steroid_categories<-assign_steroid_category(rownames(hm_steroid))
  tumor_cols_10<-intersect(colnames(hm_steroid),pheno_t$.sample_id)
  normal_cols_10<-intersect(colnames(hm_steroid),pheno_a$.sample_id[pheno_a$Group=="normal"])
  ann_col_10<-data.frame(Group=pheno_a$Group,row.names=pheno_a$.sample_id,stringsAsFactors=FALSE)
  if(exists("pheno_t")&&"Cluster_CCP" %in% colnames(pheno_t)){
    clk<-setNames(as.character(pheno_t$Cluster_CCP),pheno_t$.sample_id)
    ann_col_10$Cluster<-ifelse(rownames(ann_col_10) %in% names(clk),clk[rownames(ann_col_10)],"Normal")}
  if(COL_DIAGNOSIS %in% colnames(pheno_a)){
    dx10<-dplyr::case_when(is.na(pheno_a[[COL_DIAGNOSIS]])|as.character(pheno_a[[COL_DIAGNOSIS]])==""~"normal",
      as.character(pheno_a[[COL_DIAGNOSIS]])=="1"~"ACC",as.character(pheno_a[[COL_DIAGNOSIS]])=="2"~"ACA",
      as.character(pheno_a[[COL_DIAGNOSIS]])=="3"~"ACX",TRUE~as.character(pheno_a[[COL_DIAGNOSIS]]))
    ann_col_10$Diagnosis<-factor(dx10,levels=c("ACC","ACA","ACX","normal"))}
  if("Cluster" %in% colnames(ann_col_10)) ann_col_10<-ann_col_10[,c("Cluster",setdiff(colnames(ann_col_10),"Cluster")),drop=FALSE]
  ann_row_10<-data.frame(Category=factor(steroid_categories,levels=CATEGORY_LEVELS),row.names=rownames(hm_steroid))
  ann_colors_10<-list(Group=GROUP_COLORS_TN,Category=cat_cols)
  if("Cluster" %in% colnames(ann_col_10)){ep<-c(cluster_pal,Normal="grey80");ann_colors_10$Cluster<-ep[intersect(names(ep),unique(ann_col_10$Cluster))]}
  if("Diagnosis" %in% colnames(ann_col_10)) ann_colors_10$Diagnosis<-c(ACC="deepskyblue",ACA="orange",ACX="darkgreen",normal="grey70")
  hc10<-colorRampPalette(rev(RColorBrewer::brewer.pal(11,"RdBu")))(100)
  ep10<-c(cluster_pal,Normal="grey70")
}

# ==========================================================
# ---- 10.3  Steroid-only PCA ----
# ==========================================================
message("\n---- 10.3 PCA (unsupervised) ----")
if(!STEROID_READY){ message("  Skip 10.3.") } else {
pca_s<-prcomp(t(hm_steroid),scale.=FALSE)
pve<-round(100*summary(pca_s)$importance[2,1:5],1)
pdf_s<-as.data.frame(pca_s$x) %>% tibble::rownames_to_column("Sample") %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
if("Cluster" %in% colnames(ann_col_10)){ck<-ann_col_10$Cluster;names(ck)<-rownames(ann_col_10);pdf_s$Cluster<-ck[pdf_s$Sample]}
print(ggplot(pdf_s,aes(x=PC1,y=PC2,color=Cluster,shape=Group))+geom_point(size=3.5,alpha=0.85)+
  scale_color_manual(values=ep10)+scale_shape_manual(values=c(normal=17,tumor=16))+theme_minimal()+
  labs(x=paste0("PC1 (",pve[1],"%)"),y=paste0("PC2 (",pve[2],"%)"),title="PCA steroid panel -- by cluster"))
print(ggplot(pdf_s,aes(x=PC1,y=PC2,color=Group))+geom_point(size=3,alpha=0.8)+
  scale_color_manual(values=GROUP_COLORS_TN)+theme_minimal()+
  labs(x=paste0("PC1 (",pve[1],"%)"),y=paste0("PC2 (",pve[2],"%)"),title="PCA steroid panel -- T vs N"))
ld<-as.data.frame(pca_s$rotation[,1:2]) %>% tibble::rownames_to_column("Gene") %>%
  dplyr::mutate(Category=assign_steroid_category(Gene))
print(ggplot(ld,aes(x=PC1,y=PC2,color=Category))+geom_point(size=3)+
  ggrepel::geom_text_repel(aes(label=Gene),size=3,fontface="bold",max.overlaps=25)+
  geom_hline(yintercept=0,linetype="dashed")+geom_vline(xintercept=0,linetype="dashed")+
  scale_color_manual(values=cat_cols)+theme_minimal()+
  labs(title="PCA loadings: which enzymes drive separation?"))
write.csv(ld,file.path(SEC10_DIR,"10.3_PCA_loadings.csv"),row.names=FALSE)
} # end 10.3

# ==========================================================
# ---- 10.4  Steroid-only consensus clustering ----
# ==========================================================
message("\n---- 10.4 Steroid-only consensus clustering ----")
if(!STEROID_READY){ message("  Skip 10.4.") } else {
zts<-hm_steroid[,tumor_cols_10,drop=FALSE]
if(ncol(zts)>=10){
  CCPSD<-file.path(SEC10_DIR,"CCP_steroid"); dir.create(CCPSD,showWarnings=FALSE)
  set.seed(42)
  ccps<-ConsensusClusterPlus(as.matrix(zts),maxK=5,reps=500,pItem=0.8,pFeature=1,
    clusterAlg="hc",innerLinkage="ward.D2",finalLinkage="ward.D2",distance="euclidean",
    seed=42,plot=NULL,title=CCPSD)
  for(k in 2:4){
    scl<-paste0("S",ccps[[k]]$consensusClass); names(scl)<-colnames(zts)
    cdf<-tibble::tibble(Sample=colnames(zts),Steroid_cl=scl,
      Proteome_cl=as.character(pheno_t$Cluster_CCP[match(colnames(zts),pheno_t$.sample_id)]))
    ct<-table(cdf$Steroid_cl,cdf$Proteome_cl)
    fp<-tryCatch(fisher.test(ct,simulate.p.value=TRUE,B=5000)$p.value,error=function(e)NA_real_)
    message("  k=",k," vs proteome: Fisher p=",signif(fp,3))
    if(nrow(ct)>=2&&ncol(ct)>=2) print(mosaicplot(ct,color=TRUE,main=paste0("Steroid k=",k," vs proteome (p=",signif(fp,3),")")))
  }
  write.csv(cdf,file.path(SEC10_DIR,"10.4_steroid_vs_proteome_clusters.csv"),row.names=FALSE)
}
} # end 10.4

# ==========================================================
# ---- 10.5  Cluster-centric enzyme profiles ----
# ==========================================================
message("\n---- 10.5 Cluster-centric profiles ----")
if(!STEROID_READY){ message("  Skip 10.5.") } else {

# Per-enzyme by cluster
slt<-steroid_long %>% dplyr::filter(Group=="tumor") %>%
  dplyr::left_join(pheno_t %>% dplyr::select(.sample_id,Cluster_CCP,Dx3),by=c("Sample"=".sample_id")) %>%
  dplyr::filter(!is.na(Cluster_CCP))
if(nrow(slt)>0){
  kwg<-slt %>% dplyr::group_by(Gene,Category) %>%
    dplyr::summarise(kp=tryCatch(kruskal.test(Abundance~Cluster_CCP)$p.value,error=function(e)NA_real_),
      .groups="drop") %>% dplyr::mutate(kl=paste0(Gene,"\n(KW p=",signif(kp,2),")"),padj=p.adjust(kp,"BH")) %>%
    dplyr::arrange(Category,kp)
  write.csv(kwg,file.path(SEC10_DIR,"10.5_KW_per_gene.csv"),row.names=FALSE)
  slt<-slt %>% dplyr::left_join(kwg %>% dplyr::select(Gene,kl),by="Gene") %>%
    dplyr::mutate(kl=factor(kl,levels=kwg$kl))
  nct<-5; nrt<-ceiling(dplyr::n_distinct(slt$Gene)/nct)
  cep<-ggplot(slt,aes(x=Cluster_CCP,y=Abundance,fill=Cluster_CCP))+
    geom_violin(alpha=0.4,linewidth=0.3)+geom_jitter(aes(shape=Dx3),width=0.12,size=1.2,alpha=0.6)+
    scale_fill_manual(values=cluster_pal)+
    scale_shape_manual(values=c(ACA=16,ACX=17,ACC=15,Other=3),na.value=4)+
    facet_wrap(~kl,scales="free_y",ncol=nct)+theme_minimal(base_size=9)+
    labs(title="Steroid enzymes per cluster (shape=diagnosis)",x="",y="log2 abundance",fill="Cluster",shape="Dx")+
    theme(legend.position="bottom",strip.text=element_text(size=7,face="bold"),
      axis.text.x=element_text(size=7,angle=45,hjust=1))
  print(cep); ggsave(file.path(SEC10_DIR,"10.5_per_enzyme_cluster.pdf"),cep,width=nct*3,height=nrt*2.8,limitsize=FALSE)
}

# Category scores per cluster
csp<-list(); for(cat in intersect(CATEGORY_LEVELS,unique(steroid_categories[steroid_categories!="Other"]))){
  cg<-rownames(hm_steroid)[steroid_categories==cat]
  if(length(cg)>=1) csp[[cat]]<-colMeans(hm_steroid[cg,,drop=FALSE],na.rm=TRUE)}
csm<-do.call(rbind,csp)
csdf<-as.data.frame(t(csm)) %>% tibble::rownames_to_column("Sample") %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
if("Cluster" %in% colnames(ann_col_10)){ck4<-ann_col_10$Cluster;names(ck4)<-rownames(ann_col_10);csdf$Cluster<-ck4[csdf$Sample]}
csl<-csdf %>% tidyr::pivot_longer(cols=all_of(names(csp)),names_to="EC",values_to="Score") %>%
  dplyr::filter(!is.na(Score)) %>% dplyr::mutate(EC=factor(EC,levels=CATEGORY_LEVELS))
if("Cluster" %in% colnames(csdf)){
  cst<-csl %>% dplyr::filter(Group=="tumor",!is.na(Cluster))
  if(nrow(cst)>0){
    kwc<-cst %>% dplyr::group_by(EC) %>% dplyr::summarise(
      kp=tryCatch(kruskal.test(Score~Cluster)$p.value,error=function(e)NA_real_),.groups="drop") %>%
      dplyr::mutate(lb=paste0(EC,"\n(KW p=",signif(kp,2),")"))
    cst<-cst %>% dplyr::left_join(kwc %>% dplyr::select(EC,lb),by="EC") %>%
      dplyr::mutate(lb=factor(lb,levels=kwc$lb))
    print(ggplot(cst,aes(x=Cluster,y=Score,fill=Cluster))+geom_violin(alpha=0.4)+
      geom_jitter(width=0.15,size=1.3,alpha=0.6)+facet_wrap(~lb,scales="free_y",ncol=3)+
      scale_fill_manual(values=cluster_pal)+theme_minimal()+
      labs(title="Category scores per cluster",x="",y="Score (mean z)")+theme(legend.position="none"))
  }
}

# Heatmap (category-grouped with gaps)
ro<-order(factor(steroid_categories,levels=CATEGORY_LEVELS))
hmo<-hm_steroid[ro,,drop=FALSE]; aro<-ann_row_10[ro,,drop=FALSE]
co<-aro$Category; gaps<-which(co[-1]!=co[-length(co)])
lm10<-quantile(hmo,c(0.01,0.99),na.rm=TRUE); br10<-seq(lm10[1],lm10[2],length.out=101)
print(pheatmap(hmo,scale="none",cluster_rows=FALSE,cluster_cols=TRUE,clustering_method="ward.D2",
  annotation_col=ann_col_10,annotation_row=aro,annotation_colors=ann_colors_10,
  gaps_row=gaps,show_rownames=TRUE,show_colnames=FALSE,fontsize_row=8,breaks=br10,color=hc10,
  main="Steroid enzymes -- category-grouped, cluster-annotated"))
if(nrow(csm)>=2) print(pheatmap(csm,scale="none",cluster_rows=TRUE,cluster_cols=TRUE,clustering_method="ward.D2",
  annotation_col=ann_col_10,annotation_colors=ann_colors_10,show_colnames=FALSE,fontsize_row=9,
  color=hc10,main="Category composite scores (cluster-annotated)"))

# Cluster-defining enzymes (limma one-vs-rest)
spids<-c(steroid_sel,unlist(liberal_sel)); spt<-spids[spids %in% rownames(expr_log2_t)]
if(length(spt)>=5&&exists("cluster_levels")&&length(cluster_levels)>=2){
  est<-expr_log2_t[spt,,drop=FALSE]; sn<-names(spids)[match(spt,c(steroid_sel,unlist(liberal_sel)))]
  if(all(!is.na(sn))) rownames(est)<-sn
  dst<-model.matrix(~0+Cluster_CCP,data=pheno_t); colnames(dst)<-levels(pheno_t$Cluster_CCP)
  fst<-eBayes(lmFit(est,dst),robust=ROBUST_EBAYES)
  css<-sapply(cluster_levels,function(cl){ot<-setdiff(cluster_levels,cl);paste0(cl," - (",paste(ot,collapse=" + "),")/",length(ot))})
  names(css)<-paste0(cluster_levels,"_vs_rest")
  cms<-makeContrasts(contrasts=css,levels=dst)
  fst2<-eBayes(contrasts.fit(fst,cms),robust=ROBUST_EBAYES)
  csm_list<-list()
  for(i in seq_along(cluster_levels)){cl<-cluster_levels[i]
    tt<-topTable(fst2,coef=i,number=Inf,adjust="BH") %>% tibble::rownames_to_column("Gene") %>%
      dplyr::mutate(Cluster=cl,Category=assign_steroid_category(Gene))
    csm_list[[cl]]<-tt}
  asm<-dplyr::bind_rows(csm_list)
  write.csv(asm,file.path(SEC10_DIR,"10.5_cluster_defining_enzymes.csv"),row.names=FALSE)
  lfw<-asm %>% dplyr::select(Gene,Cluster,logFC) %>%
    tidyr::pivot_wider(names_from=Cluster,values_from=logFC) %>% tibble::column_to_rownames("Gene")
  ars<-data.frame(Category=assign_steroid_category(rownames(lfw)),row.names=rownames(lfw))
  mx<-max(abs(lfw),na.rm=TRUE)
  print(pheatmap(as.matrix(lfw),scale="none",cluster_rows=TRUE,cluster_cols=FALSE,clustering_method="ward.D2",
    annotation_row=ars,annotation_colors=list(Category=cat_cols),
    color=colorRampPalette(c("steelblue","white","firebrick"))(100),breaks=seq(-mx,mx,length.out=101),
    display_numbers=TRUE,number_format="%.2f",fontsize_number=7,fontsize_row=8,angle_col=45,
    main="Steroid enzymes: logFC per cluster (one-vs-rest)"))
}
write.csv(csdf,file.path(SEC10_DIR,"10.5_category_scores.csv"),row.names=FALSE)
} # end 10.5

# ==========================================================
# ---- 10.6  Pairwise post-hoc (Dunn) ----
# ==========================================================
message("\n---- 10.6 Dunn tests ----")
if(!STEROID_READY){ message("  Skip 10.6.") } else {
ste<-steroid_long %>% dplyr::filter(Group=="tumor") %>%
  dplyr::left_join(pheno_t %>% dplyr::select(.sample_id,Cluster_CCP),by=c("Sample"=".sample_id")) %>%
  dplyr::filter(!is.na(Cluster_CCP))
dunn_res<-list()
for(gene in unique(ste$Gene)){sub<-ste %>% dplyr::filter(Gene==gene)
  if(dplyr::n_distinct(sub$Cluster_CCP)<2) next
  dt<-tryCatch({invisible(capture.output(
    r<-dunn.test::dunn.test(sub$Abundance,sub$Cluster_CCP,method="bh",list=TRUE)))
    tibble::tibble(Gene=gene,Comparison=r$comparisons,Z=r$Z,P_adj=r$P.adjusted)
  },error=function(e)NULL)
  if(!is.null(dt)) dunn_res[[gene]]<-dt}
if(length(dunn_res)==0){
  dunn_all<-tibble::tibble(Gene=character(),Comparison=character(),Z=numeric(),P_adj=numeric(),Category=character())
} else {
  dunn_all<-dplyr::bind_rows(dunn_res) %>% dplyr::mutate(Category=assign_steroid_category(Gene)) %>% dplyr::arrange(P_adj)}
write.csv(dunn_all,file.path(SEC10_DIR,"10.6_dunn_pairwise.csv"),row.names=FALSE)
if(nrow(dunn_all)>0){
  sm<-dunn_all %>% dplyr::mutate(v=-log10(pmax(P_adj,1e-10))*sign(Z)) %>%
    dplyr::select(Gene,Comparison,v) %>% tidyr::pivot_wider(names_from=Comparison,values_from=v) %>%
    tibble::column_to_rownames("Gene")
  ard<-data.frame(Category=assign_steroid_category(rownames(sm)),row.names=rownames(sm))
  print(pheatmap(as.matrix(sm),scale="none",cluster_cols=FALSE,clustering_method="ward.D2",
    annotation_row=ard,annotation_colors=list(Category=cat_cols),
    color=colorRampPalette(c("#2166AC","white","#B2182B"))(100),
    main="Pairwise comparisons: signed -log10(adj.P)",fontsize_row=7,fontsize_col=8))
}
} # end 10.6


###########################################################
##                                                       ##
##   PART B — PATHWAY BIOLOGY & ENZYME ACTIVITY          ##
##   (Metabolomics-guided hypothesis testing)            ##
##                                                       ##
###########################################################

# ==========================================================
# ---- 10.7  Functional pathway modules ----
# ==========================================================
message("\n---- 10.7 Pathway modules ----")
if(!STEROID_READY){ message("  Skip 10.7.") } else {
msl<-list()
for(mod in names(STEROID_MODULES)){
  gi<-intersect(STEROID_MODULES[[mod]],rownames(hm_steroid))
  if(length(gi)>=1) msl[[mod]]<-colMeans(hm_steroid[gi,,drop=FALSE],na.rm=TRUE)}
msm<-do.call(rbind,msl)
mdf<-as.data.frame(t(msm)) %>% tibble::rownames_to_column("Sample") %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
if("Cluster" %in% colnames(ann_col_10)){ck2<-ann_col_10$Cluster;names(ck2)<-rownames(ann_col_10);mdf$Cluster<-ck2[mdf$Sample]}
ml<-mdf %>% tidyr::pivot_longer(cols=all_of(names(msl)),names_to="Module",values_to="Score") %>%
  dplyr::mutate(Module=factor(Module,levels=names(STEROID_MODULES)))
# T vs N
mtn<-ml %>% dplyr::group_by(Module) %>% dplyr::summarise(
  delta=mean(Score[Group=="tumor"],na.rm=TRUE)-mean(Score[Group=="normal"],na.rm=TRUE),
  wp=tryCatch(wilcox.test(Score[Group=="tumor"],Score[Group=="normal"])$p.value,error=function(e)NA_real_),
  .groups="drop") %>% dplyr::mutate(ss=dplyr::case_when(wp<0.001~"***",wp<0.01~"**",wp<0.05~"*",wp<0.1~"+",TRUE~""))
print(ggplot(mtn,aes(x=delta,y=reorder(Module,delta),fill=Module))+geom_col(alpha=0.8)+
  scale_fill_manual(values=module_cols,guide="none")+
  geom_text(aes(label=ss),hjust=ifelse(mtn$delta>0,-0.3,1.3),size=4)+
  geom_vline(xintercept=0)+theme_minimal()+
  labs(title="Pathway modules: Tumor vs Normal",x="Score difference (T-N)",y=""))
# Per cluster
mt<-ml %>% dplyr::filter(Group=="tumor",!is.na(Cluster))
if(nrow(mt)>0){
  kwm<-mt %>% dplyr::group_by(Module) %>% dplyr::summarise(
    kp=tryCatch(kruskal.test(Score~Cluster)$p.value,error=function(e)NA_real_),.groups="drop") %>%
    dplyr::mutate(lb=paste0(Module,"\n(KW p=",signif(kp,2),")"))
  mt<-mt %>% dplyr::left_join(kwm %>% dplyr::select(Module,lb),by="Module") %>%
    dplyr::mutate(lb=factor(lb,levels=kwm$lb))
  print(ggplot(mt,aes(x=Cluster,y=Score,fill=Cluster))+geom_violin(alpha=0.4)+
    geom_jitter(width=0.15,size=1.2,alpha=0.6)+facet_wrap(~lb,scales="free_y",ncol=3)+
    scale_fill_manual(values=cluster_pal)+theme_minimal()+
    labs(title="Module scores per cluster",x="",y="Score")+theme(legend.position="none"))}
print(pheatmap(msm,scale="none",cluster_rows=TRUE,cluster_cols=TRUE,clustering_method="ward.D2",
  annotation_col=ann_col_10,annotation_colors=ann_colors_10,show_colnames=FALSE,fontsize_row=9,
  color=hc10,main="Pathway module scores per sample"))
write.csv(mdf,file.path(SEC10_DIR,"10.7_module_scores.csv"),row.names=FALSE)
} # end 10.7

# ==========================================================
# ---- 10.8  Protein ratios (enzyme activity surrogates) ----
# ==========================================================
# Includes classical proteomics ratios + Wudy JCEM 2025 metabolomics-derived ratios
message("\n---- 10.8 Protein ratios (incl. Wudy 2025) ----")
if(!STEROID_READY){ message("  Skip 10.8.") } else {
rl<-list()
for(rd2 in RATIO_DEFS){
  ng2<-intersect(rd2$num,rownames(hm_steroid)); dg2<-intersect(rd2$den,rownames(hm_steroid))
  if(length(ng2)==0||length(dg2)==0) next
  nv<-if(length(ng2)==1) hm_steroid[ng2,] else colMeans(hm_steroid[ng2,,drop=FALSE],na.rm=TRUE)
  dv<-if(length(dg2)==1) hm_steroid[dg2,] else colMeans(hm_steroid[dg2,,drop=FALSE],na.rm=TRUE)
  rl[[rd2$name]]<-tibble::tibble(Sample=colnames(hm_steroid),Ratio=as.numeric(nv-dv),
    Ratio_name=rd2$name,Biology=rd2$bio)}
ratio_long<-dplyr::bind_rows(rl) %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
if("Cluster" %in% colnames(ann_col_10)){ck3<-ann_col_10$Cluster;names(ck3)<-rownames(ann_col_10);ratio_long$Cluster<-ck3[ratio_long$Sample]}
if(nrow(ratio_long)>0){
  print(ggplot(ratio_long,aes(x=Group,y=Ratio,color=Group))+geom_violin(fill=NA,alpha=0.5)+
    geom_jitter(width=0.12,size=1.5,alpha=0.6)+scale_color_manual(values=GROUP_COLORS_TN)+
    facet_wrap(~Ratio_name,scales="free_y",ncol=3)+theme_minimal()+
    labs(title="Protein ratios: T vs N (incl. Wudy 2025-derived)",y="log2 ratio")+theme(legend.position="none"))
  rt<-ratio_long %>% dplyr::filter(Group=="tumor",!is.na(Cluster))
  if(nrow(rt)>0) print(ggplot(rt,aes(x=Cluster,y=Ratio,fill=Cluster))+geom_violin(alpha=0.4)+
    geom_jitter(width=0.15,size=1.3,alpha=0.6)+facet_wrap(~Ratio_name,scales="free_y",ncol=3)+
    scale_fill_manual(values=cluster_pal)+theme_minimal()+
    labs(title="Protein ratios per cluster",y="log2 ratio")+theme(legend.position="none"))}
write.csv(ratio_long,file.path(SEC10_DIR,"10.8_ratios.csv"),row.names=FALSE)
} # end 10.8

# ==========================================================
# ---- 10.9  Zona-of-origin hypothesis ----
# ==========================================================
# Wudy et al. 2025: Delta5-steroid dominance in BOTH pACAs and pACCs
# suggests zona reticularis as common site of origin.
# Test: score each tumor for ZR/ZF/ZG/Fetal/Mature signatures.
message("\n---- 10.9 Zona-of-origin hypothesis (Wudy 2025) ----")
if(!STEROID_READY){ message("  Skip 10.9.") } else {
zona_scores<-list()
for(sig in names(ZONA_SIGNATURES)){
  dg<-intersect(ZONA_SIGNATURES[[sig]],rownames(z_score_normalized_data))
  sel<-pick_best_row_per_symbol(dg,z_score_normalized_data,protein_annot_filt)
  if(length(sel)>=2){zona_scores[[sig]]<-colMeans(z_score_normalized_data[sel,,drop=FALSE],na.rm=TRUE)
    message("  ",sig,": ",length(sel)," markers detected")}}
if(length(zona_scores)>=2){
  zm<-do.call(rbind,zona_scores)
  zdf<-as.data.frame(t(zm)) %>% tibble::rownames_to_column("Sample") %>%
    dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
  if("Cluster" %in% colnames(ann_col_10)){ckd<-ann_col_10$Cluster;names(ckd)<-rownames(ann_col_10);zdf$Cluster<-ckd[zdf$Sample]}
  # Add Dx3
  if(exists("pheno_t")&&"Dx3" %in% colnames(pheno_t)){
    dxk<-setNames(as.character(pheno_t$Dx3),pheno_t$.sample_id); zdf$Dx3<-dxk[zdf$Sample]}
  write.csv(zdf,file.path(SEC10_DIR,"10.9_zona_scores.csv"),row.names=FALSE)

  # Heatmap: zona signatures per sample
  adf_z<-data.frame(row.names=colnames(zm))
  adf_z$Group<-pheno_a$Group[match(rownames(adf_z),pheno_a$.sample_id)]
  if("Cluster" %in% colnames(ann_col_10)){adf_z$Cluster<-ann_col_10$Cluster[match(rownames(adf_z),rownames(ann_col_10))]}
  adc_z<-list(Group=GROUP_COLORS_TN)
  if("Cluster" %in% colnames(adf_z)) adc_z$Cluster<-c(cluster_pal,Normal="grey80")[intersect(names(c(cluster_pal,Normal="grey80")),unique(adf_z$Cluster))]
  print(pheatmap(zm,scale="none",clustering_method="ward.D2",annotation_col=adf_z,annotation_colors=adc_z,
    show_colnames=FALSE,fontsize_row=10,color=hc10,main="Zona-of-origin signatures per sample"))

  # Violin: zona scores by cluster (tumor only)
  zl<-zdf %>% tidyr::pivot_longer(cols=all_of(names(zona_scores)),names_to="Zona",values_to="Score")
  zt<-zl %>% dplyr::filter(Group=="tumor",!is.na(Cluster))
  if(nrow(zt)>0)
    print(ggplot(zt,aes(x=Cluster,y=Score,fill=Cluster))+geom_violin(alpha=0.4)+
      geom_jitter(width=0.15,size=1.3,alpha=0.6)+facet_wrap(~Zona,scales="free_y",ncol=3)+
      scale_fill_manual(values=cluster_pal)+theme_minimal()+
      labs(title="Zona-of-origin signatures per cluster",y="Score")+theme(legend.position="none"))

  # KEY TEST: Do both ACC and ACA show ZR > ZF/ZG? (Wudy hypothesis)
  if("Dx3" %in% colnames(zdf) && "Zona_Reticularis" %in% names(zona_scores)){
    dx_zona<-zl %>% dplyr::filter(Group=="tumor",!is.na(Dx3)) %>%
      dplyr::group_by(Dx3,Zona) %>%
      dplyr::summarise(mean_score=mean(Score,na.rm=TRUE),se=sd(Score,na.rm=TRUE)/sqrt(dplyr::n()),
        .groups="drop")
    print(ggplot(dx_zona,aes(x=Dx3,y=mean_score,fill=Dx3))+geom_col(alpha=0.8)+
      geom_errorbar(aes(ymin=mean_score-se,ymax=mean_score+se),width=0.2)+
      facet_wrap(~Zona,scales="free_y",ncol=3)+theme_minimal()+
      labs(title="Zona-of-origin scores by diagnosis\n(Wudy 2025: ZR = common origin for both pACA and pACC)",
        x="",y="Mean score")+theme(legend.position="none"))
    write.csv(dx_zona,file.path(SEC10_DIR,"10.9_zona_by_diagnosis.csv"),row.names=FALSE)
  }
}
} # end 10.9

# ==========================================================
# ---- 10.10  3betaHSD isoform paradox & Delta5 block ----
# ==========================================================
# Wudy 2025: Massive Delta5-steroid elevation -> 3bHSD block.
# But two isoforms exist: HSD3B1 (peripheral) vs HSD3B2 (adrenal).
# Which one drives the block?
message("\n---- 10.10 3bHSD isoform paradox (Wudy 2025) ----")
if(!STEROID_READY){ message("  Skip 10.10.") } else {
hsd_genes <- c("HSD3B1","HSD3B2","CYP17A1","CYB5A")
hsd_detected <- intersect(hsd_genes, rownames(hm_steroid))

if(length(hsd_detected)>=2){
  # Isoform abundance: T vs N
  hsd_long <- steroid_long %>% dplyr::filter(Gene %in% hsd_detected)
  print(ggplot(hsd_long,aes(x=Group,y=Abundance,color=Group))+geom_violin(fill=NA,alpha=0.5)+
    geom_jitter(width=0.12,size=2,alpha=0.7)+scale_color_manual(values=GROUP_COLORS_TN)+
    facet_wrap(~Gene,scales="free_y",ncol=4)+theme_minimal()+
    labs(title="3bHSD isoforms & lyase pathway: Tumor vs Normal\n(Wudy 2025: low 3bHSD + high 17,20-lyase = Delta5-steroid block)",
      x="",y="log2 abundance")+theme(legend.position="none"))

  # Per cluster (tumor)
  hsd_t <- hsd_long %>% dplyr::filter(Group=="tumor") %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id,Cluster_CCP,Dx3),by=c("Sample"=".sample_id"))
  if(nrow(hsd_t)>0 && "Cluster_CCP" %in% colnames(hsd_t)){
    print(ggplot(hsd_t,aes(x=Cluster_CCP,y=Abundance,fill=Cluster_CCP))+
      geom_violin(alpha=0.4)+geom_jitter(aes(shape=Dx3),width=0.12,size=1.5,alpha=0.6)+
      scale_fill_manual(values=cluster_pal)+
      scale_shape_manual(values=c(ACA=16,ACX=17,ACC=15,Other=3),na.value=4)+
      facet_wrap(~Gene,scales="free_y",ncol=4)+theme_minimal()+
      labs(title="3bHSD isoforms per cluster (shape=Dx)\n(Are there clusters with retained HSD3B2 = less Delta5 block?)",
        x="",y="log2 abundance")+theme(legend.position="bottom"))
  }

  # Isoform ratio if both detected
  if(all(c("HSD3B2","HSD3B1") %in% hsd_detected)){
    message("HSD3B2/HSD3B1 ratio (isoform switch) available")
  }

  # Lyase capacity score: CYP17A1 * CYB5A (Wudy: increased 17,20-lyase)
  if(all(c("CYP17A1","CYB5A") %in% hsd_detected)){
    lyase_score<-hm_steroid["CYP17A1",]+hm_steroid["CYB5A",]
    lyase_df<-data.frame(Sample=names(lyase_score),Lyase_score=as.numeric(lyase_score),stringsAsFactors=FALSE) %>%
      dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
    if("Cluster" %in% colnames(ann_col_10)){ck_ly<-ann_col_10$Cluster;names(ck_ly)<-rownames(ann_col_10);lyase_df$Cluster<-ck_ly[lyase_df$Sample]}
    print(ggplot(lyase_df,aes(x=Group,y=Lyase_score,color=Group))+geom_violin(fill=NA)+
      geom_jitter(width=0.12,size=2,alpha=0.7)+scale_color_manual(values=GROUP_COLORS_TN)+
      theme_minimal()+labs(title="17,20-Lyase capacity (CYP17A1 + CYB5A)\n(Wudy 2025: increased in pACTs)",
        y="Combined z-score"))
  }
}
} # end 10.10

# ==========================================================
# ---- 10.11  CYP11B1 block & THS pathway ----
# ==========================================================
# Wudy 2025: THS (tetrahydro-11-deoxycortisol) = THE ACC-defining metabolite.
# THS elevation = 11-hydroxylase (CYP11B1) block.
# Key question: Is the block PRIMARY (CYP11B1 protein absent) or
# SECONDARY (electron transfer chain FDX1->CYP11B1 disrupted)?
message("\n---- 10.11 CYP11B1 block / THS pathway (Wudy 2025) ----")
if(!STEROID_READY){ message("  Skip 10.11.") } else {
ths_genes <- c("CYP21A2","CYP11B1","CYP11B2","FDX1","FDXR","POR")
ths_detected <- intersect(ths_genes, rownames(hm_steroid))
message("  THS pathway genes detected: ",paste(ths_detected,collapse=", "))

if(length(ths_detected)>=2){
  # Abundance comparison T vs N
  ths_long <- steroid_long %>% dplyr::filter(Gene %in% ths_detected)
  print(ggplot(ths_long,aes(x=Group,y=Abundance,color=Group))+geom_violin(fill=NA,alpha=0.5)+
    geom_jitter(width=0.12,size=2,alpha=0.7)+scale_color_manual(values=GROUP_COLORS_TN)+
    facet_wrap(~Gene,scales="free_y",ncol=3)+theme_minimal()+
    labs(title="THS pathway: 11-hydroxylase block\n(Wudy 2025: THS elevated in pACTs, especially pACCs)",
      x="",y="log2 abundance")+theme(legend.position="none"))

  # Per Dx3 (ACC vs ACA) -- the key Wudy test
  if(exists("pheno_t")&&"Dx3" %in% colnames(pheno_t)){
    ths_dx <- ths_long %>% dplyr::filter(Group=="tumor") %>%
      dplyr::left_join(pheno_t %>% dplyr::select(.sample_id,Dx3),by=c("Sample"=".sample_id")) %>%
      dplyr::filter(!is.na(Dx3))
    if(nrow(ths_dx)>0){
      # Stats per gene
      ths_stats <- ths_dx %>% dplyr::group_by(Gene) %>%
        dplyr::summarise(
          mean_ACC=mean(Abundance[Dx3=="ACC"],na.rm=TRUE),
          mean_ACA=mean(Abundance[Dx3=="ACA"],na.rm=TRUE),
          delta=mean_ACC-mean_ACA,
          wp=tryCatch(wilcox.test(Abundance[Dx3=="ACC"],Abundance[Dx3=="ACA"])$p.value,
            error=function(e)NA_real_),.groups="drop") %>%
        dplyr::mutate(label=paste0(Gene,"\n(ACC-ACA=",round(delta,2),", p=",signif(wp,2),")"))
      ths_dx <- ths_dx %>% dplyr::left_join(ths_stats %>% dplyr::select(Gene,label),by="Gene")
      print(ggplot(ths_dx,aes(x=Dx3,y=Abundance,fill=Dx3))+geom_violin(alpha=0.4)+
        geom_jitter(width=0.12,size=2,alpha=0.7)+
        scale_fill_manual(values=c(ACC="deepskyblue",ACA="orange",ACX="darkgreen",Other="grey60"))+
        facet_wrap(~label,scales="free_y",ncol=3)+theme_minimal()+
        labs(title="THS pathway enzymes: ACC vs ACA\n(Wudy 2025: CYP11B1 more reduced in ACC -> higher THS)",
          x="",y="log2 abundance")+theme(legend.position="none"))
      write.csv(ths_stats,file.path(SEC10_DIR,"10.11_THS_pathway_ACC_vs_ACA.csv"),row.names=FALSE)
      message("CYP11B1 ACC vs ACA: ",
        ifelse("CYP11B1" %in% ths_stats$Gene,
          paste0("delta=",round(ths_stats$delta[ths_stats$Gene=="CYP11B1"],3),
            ", p=",signif(ths_stats$wp[ths_stats$Gene=="CYP11B1"],3)),"not detected"))
    }
  }

  # Electron transfer bottleneck test
  if(all(c("FDX1","CYP11B1") %in% ths_detected)){
    message("  Testing: is CYP11B1 block primary or secondary (electron transfer)?")
    fdx1_vals<-as.numeric(hm_steroid["FDX1",tumor_cols_10])
    cyp11b1_vals<-as.numeric(hm_steroid["CYP11B1",tumor_cols_10])
    cor_test<-cor.test(fdx1_vals,cyp11b1_vals,method="spearman")
    message("  FDX1 vs CYP11B1 (tumor): rho=",round(cor_test$estimate,3)," p=",signif(cor_test$p.value,3))
    # If NOT correlated: block is primary (CYP11B1 itself)
    # If correlated: could be secondary (electron transfer chain)
  }
}
} # end 10.11

###########################################################
##                                                       ##
##   PART C — MATCHED MULTI-OMIC INTEGRATION             ##
##                                                       ##
###########################################################

# ---- Optional packages for this block ----
for (pkg in c("readr", "stringr", "purrr", "broom", "ggrepel")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  library(readr)
  library(stringr)
  library(purrr)
  library(broom)
})

# ----------------------------------------------------------
# Shared configuration for matched metabolomics integration
# ----------------------------------------------------------
PATH_METAB_TABLE    <- if (exists("PATH_METAB_TABLE", inherits = TRUE)) get("PATH_METAB_TABLE", inherits = TRUE) else NA_character_   # e.g. file.path(OUTDIR, "input", "urine_metabolites.csv")
PATH_METAB_ID_LIST  <- if (exists("PATH_METAB_ID_LIST", inherits = TRUE)) get("PATH_METAB_ID_LIST", inherits = TRUE) else NA_character_   # optional file with shared IDs only
PATH_METAB_GROUPS   <- if (exists("PATH_METAB_GROUPS", inherits = TRUE)) get("PATH_METAB_GROUPS", inherits = TRUE) else NA_character_   # optional CSV mapping metabolites to groups
METAB_SAMPLE_ID_COL <- if (exists("METAB_SAMPLE_ID_COL", inherits = TRUE)) get("METAB_SAMPLE_ID_COL", inherits = TRUE) else "Sample"
METAB_TRANSFORM_MODE <- if (exists("METAB_TRANSFORM_MODE", inherits = TRUE)) get("METAB_TRANSFORM_MODE", inherits = TRUE) else "log1p_z"      # one of: raw, log_z, log1p_z
METAB_PSEUDOCOUNT    <- if (exists("METAB_PSEUDOCOUNT", inherits = TRUE)) get("METAB_PSEUDOCOUNT", inherits = TRUE) else 1
MIN_GROUP_FEATURES   <- if (exists("MIN_GROUP_FEATURES", inherits = TRUE)) get("MIN_GROUP_FEATURES", inherits = TRUE) else 2
TOP_FEATURE_CORR_N   <- if (exists("TOP_FEATURE_CORR_N", inherits = TRUE)) get("TOP_FEATURE_CORR_N", inherits = TRUE) else 20
CV_MIN_N             <- if (exists("CV_MIN_N", inherits = TRUE)) get("CV_MIN_N", inherits = TRUE) else 12

# ----------------------------------------------------------
# Helper functions
# ----------------------------------------------------------
.safe_scale <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  sx <- sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

.row_mean_safe <- function(mat) {
  if (is.null(mat) || length(mat) == 0) return(numeric(0))
  if (is.vector(mat)) return(as.numeric(mat))
  rowMeans(mat, na.rm = TRUE)
}

.col_mean_safe <- function(mat) {
  if (is.null(mat) || length(mat) == 0) return(numeric(0))
  if (is.vector(mat)) return(as.numeric(mat))
  colMeans(mat, na.rm = TRUE)
}

.compute_score_from_features <- function(df, feature_cols, sample_col = "Sample", min_k = 2) {
  keep <- intersect(feature_cols, colnames(df))
  out <- df[, c(sample_col, keep), drop = FALSE]
  if (length(keep) < 1) {
    out$Score <- NA_real_
    out$N_features <- 0L
    return(out[, c(sample_col, "Score", "N_features")])
  }
  x <- as.matrix(out[, keep, drop = FALSE])
  score <- apply(x, 1, function(v) {
    n_ok <- sum(is.finite(v))
    if (n_ok < min_k) return(NA_real_)
    mean(v, na.rm = TRUE)
  })
  n_feat <- apply(x, 1, function(v) sum(is.finite(v)))
  tibble::tibble(
    !!sample_col := out[[sample_col]],
    Score = as.numeric(score),
    N_features = as.integer(n_feat)
  )
}

.fit_loocv_lm <- function(df, outcome, predictors) {
  cc <- stats::complete.cases(df[, c(outcome, predictors), drop = FALSE])
  d <- df[cc, c(outcome, predictors), drop = FALSE]
  if (nrow(d) < CV_MIN_N) {
    return(list(summary = tibble::tibble(
      Outcome = outcome, N = nrow(d), RMSE = NA_real_, Rsq = NA_real_, Spearman = NA_real_
    ), pred = tibble::tibble()))
  }
  pred_vals <- rep(NA_real_, nrow(d))
  frm <- as.formula(paste(outcome, "~", paste(predictors, collapse = " + ")))
  for (i in seq_len(nrow(d))) {
    tr <- d[-i, , drop = FALSE]
    te <- d[i, , drop = FALSE]
    fit <- tryCatch(lm(frm, data = tr), error = function(e) NULL)
    if (!is.null(fit)) pred_vals[i] <- tryCatch(predict(fit, newdata = te), error = function(e) NA_real_)
  }
  obs <- d[[outcome]]
  rmse <- sqrt(mean((obs - pred_vals)^2, na.rm = TRUE))
  rsq  <- suppressWarnings(cor(obs, pred_vals, use = "pairwise.complete.obs")^2)
  rho  <- suppressWarnings(cor(obs, pred_vals, method = "spearman", use = "pairwise.complete.obs"))
  list(
    summary = tibble::tibble(Outcome = outcome, N = nrow(d), RMSE = rmse, Rsq = rsq, Spearman = rho),
    pred = tibble::tibble(Observed = obs, Predicted = pred_vals, Outcome = outcome)
  )
}

.read_metab_table <- function(path) {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("csv", "txt")) return(readr::read_csv(path, show_col_types = FALSE))
  if (ext %in% c("tsv", "tab")) return(readr::read_tsv(path, show_col_types = FALSE))
  stop("Unsupported metabolomics table format: ", ext)
}

.transform_metab <- function(df, sample_col, mode = "log1p_z", pseudocount = 1) {
  stopifnot(sample_col %in% colnames(df))
  meta_cols <- sample_col
  feat_cols <- setdiff(colnames(df), meta_cols)
  out <- df
  for (nm in feat_cols) {
    x <- suppressWarnings(as.numeric(out[[nm]]))
    if (mode == "raw") {
      out[[nm]] <- x
    } else if (mode == "log_z") {
      out[[nm]] <- .safe_scale(log(x + pseudocount))
    } else if (mode == "log1p_z") {
      out[[nm]] <- .safe_scale(log1p(x))
    } else {
      stop("Unknown METAB_TRANSFORM_MODE: ", mode)
    }
  }
  out
}

# ----------------------------------------------------------
# Define biologically constrained score sets
# ----------------------------------------------------------
PROTEOME_SCORE_SETS <- list(
  Cholesterol_Supply = c("HMGCR","HMGCS1","SQLE","CYP51A1","DHCR7","LDLR","SCARB1","NPC1","STARD3"),
  Steroidogenic_Entry = c("STAR","TSPO","CYP11A1","FDX1","FDXR"),
  Downstream_Completion = c("CYP17A1","CYP21A2","CYP11B1","CYP11B2","POR","CYB5A"),
  Androgenic_Routing = c("HSD3B2","CYP17A1","CYB5A","AKR1C3","SRD5A1"),
  Conjugation_PhaseII = c("SULT2A1","PAPSS2","STS","COMT")
)

PRIMARY_HYPOTHESES <- tibble::tribble(
  ~ProteomeScore,            ~UrineScore,              ~ExpectedDirection, ~Priority,
  "Steroidogenic_Imbalance", "Precursor_Bias",        "positive",         1L,
  "Downstream_Completion",   "GC_Completion",         "positive",         1L,
  "Androgenic_Routing",      "Androgen_Output",       "positive",         1L,
  "Conjugation_PhaseII",     "Conjugation_Output",    "positive",         2L
)

# ----------------------------------------------------------
# ---- 10.12 Proteome-derived rewiring scores ----
# ----------------------------------------------------------
message("
---- 10.12 Proteome-derived rewiring scores ----")
if (!STEROID_READY) {
  message("  Skip 10.12.")
} else {

  tumor_score_df <- tibble::tibble(Sample = tumor_cols_10)
  for (sc in names(PROTEOME_SCORE_SETS)) {
    genes <- intersect(PROTEOME_SCORE_SETS[[sc]], rownames(hm_steroid))
    if (length(genes) == 0) {
      tumor_score_df[[sc]] <- NA_real_
    } else {
      tumor_score_df[[sc]] <- colMeans(hm_steroid[genes, tumor_cols_10, drop = FALSE], na.rm = TRUE)
    }
  }

  tumor_score_df <- tumor_score_df %>%
    mutate(
      Steroidogenic_Imbalance = Steroidogenic_Entry - Downstream_Completion,
      Entry_vs_Completion = Steroidogenic_Entry - Downstream_Completion
    ) %>%
    left_join(pheno_t %>% dplyr::select(.sample_id, Dx3, Cluster_CCP), by = c("Sample" = ".sample_id"))

  write.csv(tumor_score_df,
            file.path(SEC10_DIR, "10.12_proteome_rewiring_scores.csv"),
            row.names = FALSE)

  # cluster means for manuscript narrative
  if ("Cluster_CCP" %in% colnames(tumor_score_df)) {
    cluster_score_means <- tumor_score_df %>%
      group_by(Cluster_CCP) %>%
      summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
    write.csv(cluster_score_means,
              file.path(SEC10_DIR, "10.12_cluster_rewiring_score_means.csv"),
              row.names = FALSE)
  }

  # Heatmap-ready matrix
  score_cols_10_12 <- c("Cholesterol_Supply","Steroidogenic_Entry","Downstream_Completion",
                        "Androgenic_Routing","Conjugation_PhaseII","Steroidogenic_Imbalance")
  hm_scores_10_12 <- tumor_score_df %>%
    dplyr::select(Sample, all_of(score_cols_10_12)) %>%
    tibble::column_to_rownames("Sample") %>%
    t() %>%
    as.matrix()

  ann_scores_10_12 <- tumor_score_df %>%
    dplyr::select(Sample, Dx3, Cluster_CCP) %>%
    tibble::column_to_rownames("Sample")

  pheatmap::pheatmap(
    hm_scores_10_12,
    scale = "row",
    annotation_col = ann_scores_10_12,
    annotation_colors = list(Cluster_CCP = cluster_pal, Dx3 = dx_pal),
    clustering_method = "ward.D2",
    main = "Proteome-derived rewiring scores (tumors)",
    fontsize_row = 9,
    fontsize_col = 6
  )

  score_long_10_12 <- tumor_score_df %>%
    tidyr::pivot_longer(cols = all_of(score_cols_10_12), names_to = "Score", values_to = "Value")

  print(
    ggplot(score_long_10_12, aes(x = Cluster_CCP, y = Value, fill = Cluster_CCP)) +
      geom_violin(alpha = 0.25, trim = FALSE) +
      geom_jitter(width = 0.12, size = 1.3, alpha = 0.75) +
      facet_wrap(~ Score, scales = "free_y", ncol = 3) +
      scale_fill_manual(values = cluster_pal) +
      theme_minimal() +
      theme(legend.position = "none") +
      labs(title = "Proteomic rewiring scores by proteomic cluster", x = "Cluster", y = "Mean z-score")
  )
}

# ----------------------------------------------------------
# ---- 10.13 Load urine metabolomics + define urine states ----
# ----------------------------------------------------------
message("
---- 10.13 Matched urine metabolomics states ----")
if (!STEROID_READY) {
  message("  Skip 10.13.")
} else {

  # overlap IDs from proteomics side
  overlap_id_df <- pheno_t %>%
    dplyr::select(.sample_id, Dx3, Cluster_CCP) %>%
    dplyr::rename(Sample = .sample_id)
  write.csv(overlap_id_df,
            file.path(SEC10_DIR, "10.13_overlap_id_template.csv"),
            row.names = FALSE)

  metab_raw <- .read_metab_table(PATH_METAB_TABLE)

  if (is.null(metab_raw)) {
    message("  No metabolomics table found yet. Writing templates only.")

    metab_group_template <- tibble::tribble(
      ~Metabolite, ~UrineGroup,
      "EXAMPLE_METABOLITE_1", "Precursor_Bias",
      "EXAMPLE_METABOLITE_2", "GC_Completion",
      "EXAMPLE_METABOLITE_3", "Androgen_Output",
      "EXAMPLE_METABOLITE_4", "Conjugation_Output"
    )
    write.csv(metab_group_template,
              file.path(SEC10_DIR, "10.13_metabolite_group_template.csv"),
              row.names = FALSE)

  } else {
    stopifnot(METAB_SAMPLE_ID_COL %in% colnames(metab_raw))
    metab_raw <- metab_raw %>% dplyr::rename(Sample = !!METAB_SAMPLE_ID_COL)

    # Restrict to matched proteomics samples
    matched_samples <- intersect(overlap_id_df$Sample, metab_raw$Sample)
    metab_raw_m <- metab_raw %>% dplyr::filter(Sample %in% matched_samples)
    proteome_matched <- tumor_score_df %>% dplyr::filter(Sample %in% matched_samples)

    message("  Matched samples with proteome + urine data: ", length(matched_samples))
    write.csv(tibble::tibble(Sample = matched_samples),
              file.path(SEC10_DIR, "10.13_matched_samples.csv"),
              row.names = FALSE)

    metab_proc <- .transform_metab(metab_raw_m, sample_col = "Sample",
                                   mode = METAB_TRANSFORM_MODE,
                                   pseudocount = METAB_PSEUDOCOUNT)

    # feature-group map must be provided once the urine table is known
    if (is.na(PATH_METAB_GROUPS) || !file.exists(PATH_METAB_GROUPS)) {
      message("  No metabolite-group mapping file supplied. Writing auto-template from current columns.")
      auto_map <- tibble::tibble(
        Metabolite = setdiff(colnames(metab_proc), "Sample"),
        UrineGroup = NA_character_
      )
      write.csv(auto_map,
                file.path(SEC10_DIR, "10.13_metabolite_group_autotemplate.csv"),
                row.names = FALSE)
    } else {
      metab_group_map <- read.csv(PATH_METAB_GROUPS, stringsAsFactors = FALSE)
      stopifnot(all(c("Metabolite", "UrineGroup") %in% colnames(metab_group_map)))

      urine_groups <- metab_group_map %>%
        dplyr::filter(!is.na(UrineGroup), nzchar(UrineGroup)) %>%
        split(.$UrineGroup) %>%
        purrr::map(~ unique(.x$Metabolite))

      urine_score_df <- tibble::tibble(Sample = metab_proc$Sample)
      for (grp in names(urine_groups)) {
        grp_scores <- .compute_score_from_features(metab_proc, urine_groups[[grp]], sample_col = "Sample",
                                                   min_k = MIN_GROUP_FEATURES)
        urine_score_df[[grp]] <- grp_scores$Score
      }

      # Optional ratio examples if you define these groups
      if (all(c("Precursor_Bias", "GC_Completion") %in% colnames(urine_score_df))) {
        urine_score_df$Precursor_to_GC_Ratio <- urine_score_df$Precursor_Bias - urine_score_df$GC_Completion
      }
      if (all(c("Androgen_Output", "GC_Completion") %in% colnames(urine_score_df))) {
        urine_score_df$Androgen_to_GC_Ratio <- urine_score_df$Androgen_Output - urine_score_df$GC_Completion
      }

      urine_score_df <- urine_score_df %>%
        left_join(overlap_id_df, by = "Sample")

      write.csv(urine_score_df,
                file.path(SEC10_DIR, "10.13_urine_pathway_scores.csv"),
                row.names = FALSE)

      urine_long_10_13 <- urine_score_df %>%
        tidyr::pivot_longer(cols = where(is.numeric), names_to = "UrineScore", values_to = "Value")

      print(
        ggplot(urine_long_10_13, aes(x = Cluster_CCP, y = Value, fill = Cluster_CCP)) +
          geom_violin(alpha = 0.25, trim = FALSE) +
          geom_jitter(width = 0.12, size = 1.3, alpha = 0.75) +
          facet_wrap(~ UrineScore, scales = "free_y", ncol = 3) +
          scale_fill_manual(values = cluster_pal) +
          theme_minimal() +
          theme(legend.position = "none") +
          labs(title = "Urine steroid pathway scores by proteomic cluster", x = "Cluster", y = "z-scored urine state")
      )
    }
  }
}

# ----------------------------------------------------------
# ---- 10.14 Primary hypothesis tests: rewiring score -> urine state ----
# ----------------------------------------------------------
message("
---- 10.14 Primary matched hypothesis tests ----")
if (!STEROID_READY) {
  message("  Skip 10.14.")
} else {
  if (!exists("urine_score_df") || !exists("proteome_matched")) {
    message("  Need matched urine_score_df and proteome_matched from 10.13.")
  } else {
    matched_scores <- proteome_matched %>%
      dplyr::left_join(urine_score_df, by = c("Sample", "Dx3", "Cluster_CCP"))
    proteome_scores_matched <- proteome_matched

    write.csv(matched_scores,
              file.path(SEC10_DIR, "10.14_matched_score_table.csv"),
              row.names = FALSE)

    # A) prespecified score-vs-score correlations
    hyp_res <- purrr::pmap_dfr(PRIMARY_HYPOTHESES, function(ProteomeScore, UrineScore, ExpectedDirection, Priority) {
      if (!(ProteomeScore %in% colnames(matched_scores)) || !(UrineScore %in% colnames(matched_scores))) {
        return(tibble::tibble(
          ProteomeScore = ProteomeScore, UrineScore = UrineScore,
          N = 0L, rho = NA_real_, p = NA_real_, ExpectedDirection = ExpectedDirection,
          DirectionObserved = NA_character_, Priority = Priority
        ))
      }
      d <- matched_scores[, c(ProteomeScore, UrineScore), drop = FALSE]
      cc <- complete.cases(d)
      d <- d[cc, , drop = FALSE]
      if (nrow(d) < 6) {
        return(tibble::tibble(
          ProteomeScore = ProteomeScore, UrineScore = UrineScore,
          N = nrow(d), rho = NA_real_, p = NA_real_, ExpectedDirection = ExpectedDirection,
          DirectionObserved = NA_character_, Priority = Priority
        ))
      }
      ct <- suppressWarnings(cor.test(d[[ProteomeScore]], d[[UrineScore]], method = "spearman"))
      tibble::tibble(
        ProteomeScore = ProteomeScore,
        UrineScore = UrineScore,
        N = nrow(d),
        rho = unname(ct$estimate),
        p = ct$p.value,
        ExpectedDirection = ExpectedDirection,
        DirectionObserved = ifelse(unname(ct$estimate) >= 0, "positive", "negative"),
        Priority = Priority
      )
    }) %>%
      mutate(padj = p.adjust(p, method = "BH"))

    primary_hypotheses_tbl <- hyp_res
    write.csv(primary_hypotheses_tbl,
              file.path(SEC10_DIR, "10.14_primary_hypothesis_tests.csv"),
              row.names = FALSE)

    # correlation heatmap table
    proteome_score_cols <- c("Cholesterol_Supply","Steroidogenic_Entry","Downstream_Completion",
                             "Androgenic_Routing","Conjugation_PhaseII","Steroidogenic_Imbalance")
    urine_score_cols <- setdiff(colnames(urine_score_df), c("Sample", "Dx3", "Cluster_CCP"))
    score_cor_tbl <- expand.grid(ProteomeScore = proteome_score_cols,
                                 UrineScore = urine_score_cols,
                                 stringsAsFactors = FALSE) %>%
      rowwise() %>%
      mutate(
        rho = {
          d <- matched_scores[, c(ProteomeScore, UrineScore), drop = FALSE]
          cc <- complete.cases(d)
          if (sum(cc) < 6) NA_real_ else suppressWarnings(cor(d[[ProteomeScore]][cc], d[[UrineScore]][cc], method = "spearman"))
        },
        p = {
          d <- matched_scores[, c(ProteomeScore, UrineScore), drop = FALSE]
          cc <- complete.cases(d)
          if (sum(cc) < 6) NA_real_ else suppressWarnings(cor.test(d[[ProteomeScore]][cc], d[[UrineScore]][cc], method = "spearman")$p.value)
        }
      ) %>%
      ungroup() %>%
      mutate(padj = p.adjust(p, method = "BH"))

    pairwise_corr_10 <- score_cor_tbl
    write.csv(pairwise_corr_10,
              file.path(SEC10_DIR, "10.14_score_correlation_table.csv"),
              row.names = FALSE)

    cor_mat <- score_cor_tbl %>%
      select(ProteomeScore, UrineScore, rho) %>%
      tidyr::pivot_wider(names_from = UrineScore, values_from = rho) %>%
      tibble::column_to_rownames("ProteomeScore") %>%
      as.matrix()

    pheatmap::pheatmap(
      cor_mat,
      color = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
      breaks = seq(-1, 1, length.out = 101),
      clustering_method = "ward.D2",
      main = "Proteome rewiring scores vs urine steroid states",
      fontsize_row = 9,
      fontsize_col = 9
    )

    # B) cluster-wise urine phenotype tests
    cluster_urine_tbl <- purrr::map_dfr(urine_score_cols, function(us) {
      d <- matched_scores[, c("Cluster_CCP", us), drop = FALSE]
      d <- d[complete.cases(d), , drop = FALSE]
      if (nrow(d) < 6 || length(unique(d$Cluster_CCP)) < 2) {
        return(tibble::tibble(UrineScore = us, KW_p = NA_real_))
      }
      tibble::tibble(
        UrineScore = us,
        KW_p = tryCatch(kruskal.test(d[[us]] ~ d$Cluster_CCP)$p.value, error = function(e) NA_real_)
      )
    }) %>%
      mutate(KW_padj = p.adjust(KW_p, method = "BH"))

    write.csv(cluster_urine_tbl,
              file.path(SEC10_DIR, "10.14_cluster_urine_tests.csv"),
              row.names = FALSE)

    # C) manuscript-ready scatterplots for primary hypotheses
    for (i in seq_len(nrow(PRIMARY_HYPOTHESES))) {
      ps <- PRIMARY_HYPOTHESES$ProteomeScore[i]
      us <- PRIMARY_HYPOTHESES$UrineScore[i]
      if (!(ps %in% colnames(matched_scores)) || !(us %in% colnames(matched_scores))) next
      d <- matched_scores[, c("Sample", "Cluster_CCP", ps, us), drop = FALSE]
      d <- d[complete.cases(d), , drop = FALSE]
      if (nrow(d) < 6) next
      ct <- suppressWarnings(cor.test(d[[ps]], d[[us]], method = "spearman"))
      gp <- ggplot(d, aes_string(x = ps, y = us, color = "Cluster_CCP")) +
        geom_point(size = 2.5, alpha = 0.9) +
        geom_smooth(method = "lm", se = FALSE, color = "grey30") +
        scale_color_manual(values = cluster_pal) +
        theme_minimal() +
        labs(
          title = paste0(ps, " vs ", us),
          subtitle = paste0("Spearman rho = ", round(unname(ct$estimate), 2), "; p = ", signif(ct$p.value, 3)),
          x = ps, y = us, color = "Cluster"
        )
      print(gp)
      ggsave(filename = file.path(SEC10_DIR, paste0("10.14_scatter_", ps, "__", us, ".pdf")), plot = gp,
             width = 6.5, height = 4.8)
    }
  }
}

# ----------------------------------------------------------
# ---- 10.15 Secondary predictive models ----
# ----------------------------------------------------------
message("
---- 10.15 Secondary predictive models ----")
if (!STEROID_READY) {
  message("  Skip 10.15.")
} else {
  if (!exists("matched_scores")) {
    message("  Need matched_scores from 10.14.")
  } else {
    pred_spec <- list(
      Precursor_Bias     = c("Steroidogenic_Imbalance"),
      GC_Completion      = c("Downstream_Completion", "Steroidogenic_Imbalance"),
      Androgen_Output    = c("Androgenic_Routing", "Steroidogenic_Imbalance"),
      Conjugation_Output = c("Conjugation_PhaseII")
    )

    pred_spec <- pred_spec[names(pred_spec) %in% colnames(matched_scores)]

    cv_sum_list <- list()
    cv_pred_list <- list()
    coef_list <- list()

    for (outcome in names(pred_spec)) {
      preds <- pred_spec[[outcome]]
      preds <- preds[preds %in% colnames(matched_scores)]
      if (length(preds) < 1) next

      loocv_res <- .fit_loocv_lm(matched_scores, outcome = outcome, predictors = preds)
      cv_sum_list[[outcome]] <- loocv_res$summary
      cv_pred_list[[outcome]] <- loocv_res$pred

      frm <- as.formula(paste(outcome, "~", paste(preds, collapse = " + ")))
      cc <- complete.cases(matched_scores[, c(outcome, preds), drop = FALSE])
      fit_df <- matched_scores[cc, c(outcome, preds), drop = FALSE]
      if (nrow(fit_df) >= CV_MIN_N) {
        fit <- tryCatch(lm(frm, data = fit_df), error = function(e) NULL)
        if (!is.null(fit)) {
          coef_list[[outcome]] <- broom::tidy(fit) %>% mutate(Outcome = outcome)
        }
      }
    }

    cv_summary_tbl <- bind_rows(cv_sum_list)
    cv_pred_tbl <- bind_rows(cv_pred_list)
    coef_tbl <- bind_rows(coef_list)
    cv_prediction_results <- cv_summary_tbl

    write.csv(cv_summary_tbl,
              file.path(SEC10_DIR, "10.15_loocv_prediction_summary.csv"),
              row.names = FALSE)
    write.csv(cv_pred_tbl,
              file.path(SEC10_DIR, "10.15_loocv_predictions.csv"),
              row.names = FALSE)
    write.csv(coef_tbl,
              file.path(SEC10_DIR, "10.15_model_coefficients.csv"),
              row.names = FALSE)

    if (nrow(cv_summary_tbl) > 0) {
      print(
        ggplot(cv_summary_tbl, aes(x = Outcome, y = Spearman)) +
          geom_col(alpha = 0.8) +
          theme_minimal() +
          labs(title = "LOOCV prediction performance", x = "Urine outcome", y = "Observed vs predicted Spearman rho")
      )
    }

    if (nrow(cv_pred_tbl) > 0) {
      print(
        ggplot(cv_pred_tbl, aes(x = Observed, y = Predicted)) +
          geom_point(size = 2.2, alpha = 0.85) +
          geom_smooth(method = "lm", se = FALSE, color = "grey30") +
          facet_wrap(~ Outcome, scales = "free") +
          theme_minimal() +
          labs(title = "Observed vs predicted urine steroid states", x = "Observed", y = "Predicted")
      )
    }
  }
}

# ----------------------------------------------------------
# ---- 10.16 Exploratory protein-metabolite wiring map ----
# ----------------------------------------------------------
message("
---- 10.16 Exploratory protein-metabolite wiring map ----")
if (!STEROID_READY) {
  message("  Skip 10.16.")
} else {
  if (!exists("metab_proc") || !exists("matched_scores")) {
    message("  Need processed metabolomics table from 10.13 and matched_scores from 10.14.")
  } else {

    # Small protein set only: manuscript-facing proteins
    focus_proteins_10_16 <- intersect(
      c("STAR","CYP11A1","CYP17A1","CYP21A2","CYP11B1","CYP11B2",
        "HSD3B1","HSD3B2","AKR1C3","SULT2A1","PAPSS2","POR","CYB5A",
        "FDX1","FDXR","HMGCR","SQLE","LDLR","SCARB1"),
      rownames(hm_steroid)
    )

    matched_samples_10_16 <- intersect(colnames(hm_steroid), metab_proc$Sample)
    prot_mat_10_16 <- t(hm_steroid[focus_proteins_10_16, matched_samples_10_16, drop = FALSE]) %>% as.data.frame()
    prot_mat_10_16$Sample <- rownames(prot_mat_10_16)

    metab_feat_cols_10_16 <- setdiff(colnames(metab_proc), "Sample")
    metab_mat_10_16 <- metab_proc %>% dplyr::select(Sample, all_of(metab_feat_cols_10_16))

    pm_join <- prot_mat_10_16 %>% dplyr::inner_join(metab_mat_10_16, by = "Sample")

    assoc_tbl <- expand.grid(Protein = focus_proteins_10_16,
                             Metabolite = metab_feat_cols_10_16,
                             stringsAsFactors = FALSE) %>%
      rowwise() %>%
      mutate(
        rho = {
          d <- pm_join[, c(Protein, Metabolite), drop = FALSE]
          cc <- complete.cases(d)
          if (sum(cc) < 6) NA_real_ else suppressWarnings(cor(d[[Protein]][cc], d[[Metabolite]][cc], method = "spearman"))
        },
        p = {
          d <- pm_join[, c(Protein, Metabolite), drop = FALSE]
          cc <- complete.cases(d)
          if (sum(cc) < 6) NA_real_ else suppressWarnings(cor.test(d[[Protein]][cc], d[[Metabolite]][cc], method = "spearman")$p.value)
        }
      ) %>%
      ungroup() %>%
      mutate(padj = p.adjust(p, method = "BH"), abs_rho = abs(rho)) %>%
      arrange(desc(abs_rho), padj)

    protein_metabolite_assoc_tbl <- assoc_tbl
    write.csv(protein_metabolite_assoc_tbl,
              file.path(SEC10_DIR, "10.16_protein_metabolite_associations.csv"),
              row.names = FALSE)

    top_assoc_tbl <- assoc_tbl %>%
      dplyr::filter(is.finite(abs_rho)) %>%
      dplyr::slice_head(n = TOP_FEATURE_CORR_N)

    top_feature_assoc_tbl <- top_assoc_tbl
    write.csv(top_feature_assoc_tbl,
              file.path(SEC10_DIR, "10.16_top_protein_metabolite_associations.csv"),
              row.names = FALSE)

    if (nrow(top_assoc_tbl) > 1) {
      top_proteins <- unique(top_assoc_tbl$Protein)
      top_metabs <- unique(top_assoc_tbl$Metabolite)
      top_mat <- assoc_tbl %>%
        dplyr::filter(Protein %in% top_proteins, Metabolite %in% top_metabs) %>%
        dplyr::select(Protein, Metabolite, rho) %>%
        tidyr::pivot_wider(names_from = Metabolite, values_from = rho) %>%
        tibble::column_to_rownames("Protein") %>%
        as.matrix()

      pheatmap::pheatmap(
        top_mat,
        color = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
        breaks = seq(-1, 1, length.out = 101),
        clustering_method = "ward.D2",
        main = "Top protein–metabolite associations",
        fontsize_row = 8,
        fontsize_col = 7
      )
    }


    # Optional topology support: differential correlation in tumor vs normal
    nN_10_16 <- length(normal_cols_10)
    nT_10_16 <- length(tumor_cols_10)
    if (nN_10_16 >= 5 && nT_10_16 >= 5) {
      corN_10_16 <- cor(t(hm_steroid[, normal_cols_10, drop = FALSE]),
                        method = "spearman", use = "pairwise.complete.obs")
      corT_10_16 <- cor(t(hm_steroid[, tumor_cols_10, drop = FALSE]),
                        method = "spearman", use = "pairwise.complete.obs")
      en_10_16 <- rownames(hm_steroid)
      rwl_10_16 <- list(); idx_10_16 <- 0L
      for (i in seq_len(length(en_10_16) - 1)) {
        for (j in (i + 1):length(en_10_16)) {
          idx_10_16 <- idx_10_16 + 1L
          rn <- corN_10_16[en_10_16[i], en_10_16[j]]
          rt <- corT_10_16[en_10_16[i], en_10_16[j]]
          pf <- fisher_z_test(rn, rt, nN_10_16, nT_10_16)
          rwl_10_16[[idx_10_16]] <- tibble::tibble(
            Gene1 = en_10_16[i], Gene2 = en_10_16[j],
            rho_N = round(rn, 3), rho_T = round(rt, 3),
            Delta_rho = round(rt - rn, 3),
            P_fisher = pf
          )
        }
      }
      rwdf <- dplyr::bind_rows(rwl_10_16) %>%
        dplyr::mutate(
          P_adj = p.adjust(P_fisher, "BH"),
          Rewire = dplyr::case_when(
            P_adj >= 0.1 ~ "Maintained",
            P_adj < 0.1 & abs(rho_N) < 0.3 & abs(rho_T) >= 0.3 ~ "Gained",
            P_adj < 0.1 & abs(rho_N) >= 0.3 & abs(rho_T) < 0.3 ~ "Lost",
            P_adj < 0.1 & sign(rho_N) != sign(rho_T) ~ "Reversed",
            P_adj < 0.1 ~ "Changed",
            TRUE ~ "Maintained"
          )
        ) %>%
        dplyr::arrange(P_adj)
      rewiring_topology_tbl <- rwdf
      write.csv(rewiring_topology_tbl,
                file.path(SEC10_DIR, "10.16_topology_rewiring_TvN.csv"),
                row.names = FALSE)
    }

    # integrated rewiring summary table for manuscript text
    rewiring_summary_tbl <- tibble::tribble(
      ~EvidenceLayer, ~Interpretation,
      "Abundance remodeling", "Tumors show altered upstream vs downstream steroidogenic protein balance",
      "Topology remodeling", "Tumor steroidogenic networks show altered coordination / differential correlation when tumor and normal correlation structure are compared",
      "Functional coupling", "Matched urine steroid states track proteome-derived rewiring scores"
    )
    write.csv(rewiring_summary_tbl,
              file.path(SEC10_DIR, "10.16_rewiring_summary_framework.csv"),
              row.names = FALSE)
  }
}

# End of matched multi-omics block


# ==========================================================
# ---- 10.17  Broader enrichment (steroid-active vs -poor) ----
# ==========================================================
message("\n---- 10.17 Broader enrichment ----")
if(!STEROID_READY){ message("  Skip 10.17.") } else {
sc<-colMeans(hm_steroid[,pheno_t$.sample_id,drop=FALSE],na.rm=TRUE); msc<-median(sc)
pheno_t$Steroid_act<-factor(ifelse(sc[pheno_t$.sample_id]>msc,"Active","Poor"),c("Poor","Active"))
dsa<-model.matrix(~0+Steroid_act,data=pheno_t); colnames(dsa)<-levels(pheno_t$Steroid_act)
fsa<-eBayes(contrasts.fit(lmFit(expr_log2_t,dsa),makeContrasts(Active-Poor,levels=dsa)),robust=ROBUST_EBAYES)
ttsa<-topTable(fsa,number=Inf,adjust="BH") %>% tibble::rownames_to_column("ProteinID") %>%
  dplyr::left_join(protein_annot_filt,by="ProteinID")
write.csv(ttsa,file.path(SEC10_DIR,"10.17_active_vs_poor_DE.csv"),row.names=FALSE)
glsa<-ttsa$t; names(glsa)<-ttsa$SYMBOL; glsa<-glsa[!is.na(names(glsa))&names(glsa)!=""]
glsa<-glsa[order(abs(glsa),decreasing=TRUE)]; glsa<-glsa[!duplicated(names(glsa))]; glsa<-sort(glsa,decreasing=TRUE)
ht<-msigdbr(species="Homo sapiens",category="H") %>% dplyr::select(gs_name,gene_symbol)
gsea_sa<-tryCatch(clusterProfiler::GSEA(glsa,TERM2GENE=ht,pAdjustMethod="BH",
  minGSSize=10,maxGSSize=500,verbose=FALSE),error=function(e)NULL)
if(!is.null(gsea_sa)&&nrow(as.data.frame(gsea_sa))>0){
  write.csv(as.data.frame(gsea_sa),file.path(SEC10_DIR,"10.17_GSEA_Hallmark.csv"),row.names=FALSE)
  print(dotplot(gsea_sa,showCategory=20,split=".sign")+facet_grid(~.sign)+
    ggtitle("Hallmark: steroid-active vs steroid-poor"))}
ct_sa<-table(pheno_t$Steroid_act,pheno_t$Cluster_CCP); print(ct_sa)
print(mosaicplot(ct_sa,color=TRUE,main="Steroid activity vs proteome clusters"))
} # end 10.17

# ==========================================================
# ---- 10.18  Clinical & survival correlations ----
# ==========================================================
message("\n---- 10.18 Clinical ----")
if(!STEROID_READY){ message("  Skip 10.18.") } else {
KP<-c("STAR","CYP17A1","CYP11B1","SULT2A1","AKR1C3","CYB5A","FDX1","POR","HSD3B1","HSD3B2")
cdf<-data.frame(Sample=tumor_cols_10,stringsAsFactors=FALSE) %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
if(exists("pheno_t")&&"Cluster_CCP" %in% colnames(pheno_t))
  cdf$Cluster<-as.character(pheno_t$Cluster_CCP[match(cdf$Sample,pheno_t$.sample_id)])
if(exists("msl")&&length(msl)>=1) for(mod in names(msl)) cdf[[mod]]<-as.numeric(msl[[mod]][cdf$Sample])
for(g in intersect(KP,rownames(hm_steroid))) cdf[[g]]<-as.numeric(hm_steroid[g,cdf$Sample])
for(cv in intersect(c("Ki67_index","Tumor_volume","COG_stadium","OS_days","Death",
  "Vascular_invasion","Necroses","Age_at_diagnosis"),colnames(pheno_t)))
  cdf[[cv]]<-pheno_t[[cv]][match(cdf$Sample,pheno_t$.sample_id)]
cdf$OS_mo<-as.numeric(as.character(cdf$OS_days))/30.44; cdf$Death_n<-as.numeric(as.character(cdf$Death))
write.csv(cdf,file.path(SEC10_DIR,"10.18_clinical_steroid.csv"),row.names=FALSE)
sf<-intersect(KP,colnames(cdf)); if(exists("msl")) sf<-c(names(msl),sf)
sv<-cdf %>% dplyr::filter(is.finite(OS_mo),OS_mo>0,is.finite(Death_n))
if(nrow(sv)>=10){
  sres<-list()
  for(ft in sf){if(!ft %in% colnames(sv)) next; vals<-as.numeric(sv[[ft]])
    if(sum(is.finite(vals))<10) next
    sv$risk<-ifelse(vals>median(vals,na.rm=TRUE),"High","Low")
    so<-Surv(sv$OS_mo,sv$Death_n)
    lr<-tryCatch(survdiff(so~risk,data=sv),error=function(e)NULL)
    if(!is.null(lr)){lp<-1-pchisq(lr$chisq,1); sres[[ft]]<-tibble::tibble(Feature=ft,LogRank_p=lp)
      if(lp<0.2){km<-survfit(so~risk,data=sv)
        print(ggsurvplot(km,data=sv,pval=TRUE,risk.table=TRUE,palette=c("firebrick","steelblue"),
          title=paste0("OS by ",ft),xlab="Months",ggtheme=theme_minimal()))}}}
  srdf<-dplyr::bind_rows(sres) %>% dplyr::arrange(LogRank_p)
  write.csv(srdf,file.path(SEC10_DIR,"10.18_survival.csv"),row.names=FALSE)
  message("Survival p<0.05: ",sum(srdf$LogRank_p<0.05,na.rm=TRUE))}
} # end 10.18

# ==========================================================
# ---- 10.19  Differentiation state ----
# ==========================================================
# NOTE: This uses the SAME zona signatures as 10.9 but focuses
# on per-cluster characterisation rather than the ACC/ACA hypothesis.
message("\n---- 10.19 Differentiation state scoring ----")
if(!STEROID_READY){ message("  Skip 10.19.") } else {
if(exists("zona_scores")&&length(zona_scores)>=2){
  zl<-zdf %>% tidyr::pivot_longer(cols=all_of(names(zona_scores)),names_to="Sig",values_to="Score")
  zt<-zl %>% dplyr::filter(Group=="tumor",!is.na(Cluster))
  if(nrow(zt)>0) print(ggplot(zt,aes(x=Cluster,y=Score,fill=Cluster))+geom_violin(alpha=0.4)+
    geom_jitter(width=0.15,size=1.3,alpha=0.6)+facet_wrap(~Sig,scales="free_y",ncol=3)+
    scale_fill_manual(values=cluster_pal)+theme_minimal()+
    labs(title="Differentiation signatures per cluster",y="Score")+theme(legend.position="none"))
} else message("  Run 10.9 first for zona scores.")
} # end 10.19

# ==========================================================
# ---- 10.20  Outlier analysis ----
# ==========================================================
message("\n---- 10.20 Outliers ----")
if(!STEROID_READY){ message("  Skip 10.20.") } else {
of<-intersect(c("SULT2A1","STAR","CYP17A1","CYP11B1","CYP11B2","HSD3B2","HSD3B1","FDX1","CYB5A","POR"),rownames(hm_steroid))
tio<-tumor_cols_10; ol<-list()
for(gene in of){vals<-as.numeric(hm_steroid[gene,tio])
  q1<-quantile(vals,0.25,na.rm=TRUE); q3<-quantile(vals,0.75,na.rm=TRUE); iq<-q3-q1
  hi<-vals>q3+1.5*iq; lo<-vals<q1-1.5*iq
  if(any(hi)|any(lo)) ol[[gene]]<-tibble::tibble(Gene=gene,Sample=tio[hi|lo],
    Z=vals[hi|lo],Dir=ifelse(vals[hi|lo]>median(vals,na.rm=TRUE),"High","Low"),
    Cluster=as.character(pheno_t$Cluster_CCP[match(tio[hi|lo],pheno_t$.sample_id)]))}
odf<-dplyr::bind_rows(ol)
write.csv(odf,file.path(SEC10_DIR,"10.20_outliers.csv"),row.names=FALSE)
if(nrow(odf)>0){
  ofr<-odf %>% dplyr::count(Sample,Cluster,sort=TRUE)
  print(ggplot(ofr,aes(x=reorder(Sample,n),y=n,fill=Cluster))+geom_col(alpha=0.8)+coord_flip()+
    scale_fill_manual(values=cluster_pal)+theme_minimal()+
    labs(title="Outlier frequency per tumor",x="",y="# outlier genes"))}
} # end 10.20


###########################################################
##                                                       ##
##   PART E — SYNTHESIS                                  ##
##                                                       ##
###########################################################

# ==========================================================
# ---- 10.21  Integrated rewiring summary ----
# ==========================================================
message("
---- 10.21 Integrated rewiring summary ----")
if(!STEROID_READY){ message("  Skip 10.21.") } else {
  summary_rows10 <- list()

  if(exists("mtn") && is.data.frame(mtn) && nrow(mtn) > 0) {
    top_mtn10 <- mtn %>%
      dplyr::arrange(dplyr::desc(abs(delta))) %>%
      dplyr::slice_head(n = 6) %>%
      dplyr::transmute(
        Layer = "Abundance/module remodeling",
        Feature = Module,
        Evidence = paste0("delta(T-N)=", round(delta, 2), ", p=", signif(wp, 3)),
        Interpretation = dplyr::case_when(
          delta > 0 ~ "Relative enrichment in tumors",
          delta < 0 ~ "Relative depletion in tumors",
          TRUE ~ "No direction"
        )
      )
    summary_rows10[[length(summary_rows10) + 1]] <- top_mtn10
  }

  if(exists("primary_hypotheses_tbl") && is.data.frame(primary_hypotheses_tbl) && nrow(primary_hypotheses_tbl) > 0) {
    top_primary10 <- primary_hypotheses_tbl %>%
      dplyr::filter(is.finite(rho)) %>%
      dplyr::arrange(Priority, padj, dplyr::desc(abs(rho))) %>%
      dplyr::slice_head(n = 6) %>%
      dplyr::transmute(
        Layer = "Primary matched hypotheses",
        Feature = paste0(ProteomeScore, " -> ", UrineScore),
        Evidence = paste0("rho=", round(rho, 2), ", p=", signif(p, 3), ", FDR=", signif(padj, 3), ", n=", N),
        Interpretation = paste0("Expected ", ExpectedDirection, "; observed ", DirectionObserved)
      )
    summary_rows10[[length(summary_rows10) + 1]] <- top_primary10
  }

  if(exists("pairwise_corr_10") && is.data.frame(pairwise_corr_10) && nrow(pairwise_corr_10) > 0) {
    top_corr10 <- pairwise_corr_10 %>%
      dplyr::filter(is.finite(rho)) %>%
      dplyr::arrange(padj, dplyr::desc(abs(rho))) %>%
      dplyr::slice_head(n = 8) %>%
      dplyr::transmute(
        Layer = "Global score coupling",
        Feature = paste0(ProteomeScore, " vs ", UrineScore),
        Evidence = paste0("rho=", round(rho, 2), ", p=", signif(p, 3), ", FDR=", signif(padj, 3)),
        Interpretation = dplyr::case_when(
          rho > 0 ~ "Higher tissue score associates with higher urine score",
          rho < 0 ~ "Higher tissue score associates with lower urine score",
          TRUE ~ "No direction"
        )
      )
    summary_rows10[[length(summary_rows10) + 1]] <- top_corr10
  }

  if(exists("cv_prediction_results") && is.data.frame(cv_prediction_results) && nrow(cv_prediction_results) > 0) {
    pred10 <- cv_prediction_results %>%
      dplyr::transmute(
        Layer = "Predictive support",
        Feature = Outcome,
        Evidence = paste0("LOOCV rho=", round(Spearman, 2), ", RMSE=", round(RMSE, 2), ", n=", N),
        Interpretation = "Proteome-derived rewiring scores predict urine steroid states in cross-validation"
      )
    summary_rows10[[length(summary_rows10) + 1]] <- pred10
  }

  if(exists("rewiring_topology_tbl") && is.data.frame(rewiring_topology_tbl) && nrow(rewiring_topology_tbl) > 0) {
    topo10 <- rewiring_topology_tbl %>%
      dplyr::count(Rewire, name = "N_pairs") %>%
      dplyr::transmute(
        Layer = "Topology support",
        Feature = Rewire,
        Evidence = paste0("n=", N_pairs),
        Interpretation = dplyr::case_when(
          Rewire == "Lost" ~ "Normal steroidogenic co-regulation is lost in tumors",
          Rewire == "Gained" ~ "Tumors gain new steroidogenic couplings",
          Rewire == "Reversed" ~ "Direction of coordination changes between tumor and normal",
          Rewire == "Changed" ~ "Magnitude of co-regulation changes",
          TRUE ~ "Stable"
        )
      )
    summary_rows10[[length(summary_rows10) + 1]] <- topo10
  }

  if(exists("top_feature_assoc_tbl") && is.data.frame(top_feature_assoc_tbl) && nrow(top_feature_assoc_tbl) > 0) {
    feat10 <- top_feature_assoc_tbl %>%
      dplyr::slice_head(n = 8) %>%
      dplyr::transmute(
        Layer = "Feature-level coupling",
        Feature = paste0(Protein, " vs ", Metabolite),
        Evidence = paste0("rho=", round(rho, 2), ", p=", signif(p, 3), ", FDR=", signif(padj, 3)),
        Interpretation = "Exploratory protein–metabolite association"
      )
    summary_rows10[[length(summary_rows10) + 1]] <- feat10
  }

  if(length(summary_rows10) == 0) {
    integrated10 <- tibble::tibble(
      Layer = "Status",
      Feature = "No integrated summary generated",
      Evidence = "Required upstream objects not available",
      Interpretation = "Run the full section, including matched metabolomics once available."
    )
  } else {
    integrated10 <- dplyr::bind_rows(summary_rows10)
  }

  write.csv(integrated10, file.path(SEC10_DIR, "10.21_integrated_rewiring_summary.csv"), row.names = FALSE)
  print(as.data.frame(integrated10))

  message("
Working interpretation:")
  message("  1. Proteome-derived pathway scores define steroidogenic imbalance states in tumors.")
  if(exists("primary_hypotheses_tbl") && is.data.frame(primary_hypotheses_tbl) && nrow(primary_hypotheses_tbl) > 0) {
    message("  2. Matched urine steroid states test whether those tissue imbalance states have the expected functional output.")
  } else {
    message("  2. Matched urine integration is scaffolded and ready once the external urine table is available.")
  }
  if(exists("cv_prediction_results") && is.data.frame(cv_prediction_results) && nrow(cv_prediction_results) > 0) {
    message("  3. Cross-validated models provide secondary predictive support, but should be presented as exploratory at n=24.")
  }
  if(exists("rewiring_topology_tbl") && is.data.frame(rewiring_topology_tbl) && nrow(rewiring_topology_tbl) > 0) {
    message("  4. Differential correlation adds a topology layer that supports the rewiring interpretation.")
  }
  message("  5. In the manuscript, describe this as convergent evidence for rewiring rather than absolute proof.")
} # end 10.21


# ==========================================================
# ---- 10.22  Summary ----
# ==========================================================
message("
",strrep("=",60))
message("Section 10 complete -- Steroid metabolizing enzyme profiling")
message(strrep("=",60))
message("Output: ",SEC10_DIR)
message("
PART A -- UNSUPERVISED DISCOVERY:")
message("  10.1   Detection table & coverage")
message("  10.2   Tumor vs Normal: differential abundance")
message("  10.3   Steroid-only PCA")
message("  10.4   Steroid-only consensus clustering")
message("  10.5   Cluster-centric profiles (KW + limma one-vs-rest)")
message("  10.6   Pairwise post-hoc (Dunn)")
message("
PART B -- PATHWAY BIOLOGY:")
message("  10.7   Functional pathway modules")
message("  10.8   Protein ratios (enzyme activity surrogates)")
message("  10.9   Zona-of-origin hypothesis (ZR/ZF/ZG)")
message("  10.10  3bHSD isoform paradox & Delta5 block")
message("  10.11  CYP11B1 block / THS pathway (ACC-defining)")
message("
PART C -- MATCHED MULTI-OMIC INTEGRATION:")
message("  10.12  Proteome-derived rewiring scores")
message("  10.13  Matched urine metabolomics states")
message("  10.14  Primary matched hypothesis tests")
message("  10.15  Secondary predictive models")
message("  10.16  Exploratory protein-metabolite wiring map")
message("
PART D -- ADDITIONAL DOWNSTREAM INTERPRETATION:")
message("  10.17  Broader enrichment (steroid-active vs -poor)")
message("  10.18  Clinical & survival correlations")
message("  10.19  Differentiation state scoring")
message("  10.20  Outlier analysis")
message("
PART E -- SYNTHESIS:")
message("  10.21  Integrated rewiring summary")
message("  10.22  Summary")
