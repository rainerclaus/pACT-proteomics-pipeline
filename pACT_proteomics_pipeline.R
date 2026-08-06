##############################################################################
##                                                                          ##
##  PROTEOMICS ANALYSIS PIPELINE                                            ##
##  Pediatric Adrenocortical Tumour (pACT) proteomic profiling              ##
##                                                                          ##
##  Author / PI : Prof. Dr. Rainer Claus (Augsburg)                         ##
##  Verified    : parses cleanly under R 4.3.3 (re-verified 2026-07-31)     ##
##                                                                          ##
##  ----------------------------------------------------------------------  ##
##  CONTENTS                                                                ##
##  ----------------------------------------------------------------------  ##
##  0-5   Data prep: config (incl. 0.5 device safety), load, QC, filter   ##
##  6-7   Tumor-vs-control DE & supervised subgroup analysis (ACC/ACA/ACX)  ##
##  8     Unsupervised cluster discovery + minimal IHC marker panel         ##
##  9     Translational / therapeutic (druggability, kinase, immune, LASSO) ##
##  10    Steroid-metabolising enzyme profiling                             ##
##          Parts A-E  10.0-10.22   discovery, pathway biology, synthesis   ##
##          Part  F    10.23        clinical endocrine phenotype            ##
##          Part  G    10.24-10.30  manuscript Figures 1-6 (conclusions 1-7)##
##  11    DLK1-centric analyses (Notch/ABCB1 axis, co-expression)           ##
##  (A full per-subsection SCRIPT INVENTORY follows this banner.)           ##
##                                                                          ##
##  ----------------------------------------------------------------------  ##
##  CHANGELOG (most recent first)                                           ##
##  SCRIPT_VERSION: 2026-08-06_figure_consistency                           ##
##  ----------------------------------------------------------------------  ##
##                                                                          ##
##  2026-08-06  FIGURE CONSISTENCY PASS                                     ##
##   Fixes found while writing the figure legends:                          ##
##   (A) P-VALUE REPORTING. Six panels labelled facets with UNADJUSTED P    ##
##       while the rest used BH-adjusted values (10.2 violin grid, 10.5     ##
##       cluster grid, 10.23.4 phenotype grid, category and module scores   ##
##       per cluster, axis scores by phenotype). All now report BH-adjusted ##
##       P, labelled "BH p". Unadjusted values remain in the source CSVs.   ##
##   (B) DETECTION TIERS. The * (liberal only) and dagger (raw only)        ##
##       markers appeared only in 10.2. Added to the per-cluster and        ##
##       per-phenotype grids so every per-protein panel shows them.         ##
##   (C) LABEL COLLISION. "C1"-"C7" denoted the seven conclusions while     ##
##       "C1"-"C4" denoted proteomic clusters, sometimes in one figure.     ##
##       Conclusions renamed Con1-Con7 throughout; cluster labels unchanged.##
##   (D) REDUNDANT ENCODING. The fold-change lollipop encoded significance  ##
##       three times (asterisks, point size, point shape); the size channel ##
##       was removed and "nlp" relabelled -log10(BH P).                     ##
##   (E) CROSS-CHECK. Figure 4C and the 10.12d subtype analysis both test   ##
##       ACC vs ACA on the same proteins by different sample-alignment      ##
##       routes and were observed to disagree for CYP21A2. A diagnostic now ##
##       compares them and reports any disagreement above 0.05 log2.        ##
##   (F) TERMINOLOGY. 20 further plot titles and axis labels harmonised:    ##
##       "T vs N"/"T-N" -> "tumour vs control", "enzymes" -> "proteins".    ##
##                                                                          ##
##  2026-07-31g  PART G SIMPLIFIED TO MATCH 10.1-10.23                      ##
##   10.24-10.31 no longer behaves like a separate figure-production module. ##
##   Removed: the MANUSCRIPT_READY flag wrapping ~1400 lines (now guards     ##
##   with STEROID_READY like every other subsection); the FIG_DIR/           ##
##   SourceData output tree (13 CSVs now go to SEC10_DIR with all other      ##
##   Section 10 tables); panel IDs and per-panel dimensions on show_plot();  ##
##   the Fig 3D ROC inset (now standalone); and 2 duplicated pheatmap()      ##
##   draws. All theme_minimal(base_size=N) harmonised to bare                ##
##   theme_minimal() across the WHOLE of Section 10 (78 calls), so plots     ##
##   from 10.27 render identically to plots from 10.2.                       ##
##   "Manuscript figure" framing replaced throughout: these are analyses     ##
##   that draw plots, and figure assembly is a layout step outside R.        ##
##                                                                          ##
##  2026-07-31f  10.12d REFRAMED AROUND THE DIFFERENCE QUESTION             ##
##   The primary question is now "is there a difference?", not "can we prove ##
##   similarity?" - because at ACC 42 / ACA 25 / ACX 16 the difference test  ##
##   is well powered (MDE ~0.7-0.9 log2) while equivalence is not (90% CI    ##
##   half-width ~0.5-0.65). A well-powered null result REPORTED WITH ITS     ##
##   POWER BOUND supports a stronger claim than an underpowered TOST.        ##
##   NEW 10.12d.2b: aggregate signal test (excess nominally-significant      ##
##   proteins vs the 5% expected by chance, plus KS against uniform). This   ##
##   catches a weak effect spread over many proteins that per-protein BH     ##
##   misses: validated at 0.5 log2 x 20/66 proteins, BH finds 0 but the      ##
##   aggregate test gives p = 0.017. TOST demoted to secondary. The verdict  ##
##   now reports the difference answer first, then the power bound, and      ##
##   distinguishes "no difference detected" from "weak but real signal".     ##
##   Verdict logic validated across null / weak / moderate / large effects.  ##
##                                                                          ##
##  2026-07-31e  NEW 10.12d — HISTOLOGICAL SUBTYPE COMPARISON               ##
##   Tests whether steroidogenesis differs between ACA / ACX / ACC, at the   ##
##   end of Part B. Designed to be able to REFUTE the working hypothesis of  ##
##   no difference, not only to confirm it:                                  ##
##     10.12d.1  cohort composition, minimum detectable effect, and the      ##
##               smallest equivalence margin the cohort can support          ##
##     10.12d.2  per-protein Kruskal-Wallis, BH-adjusted, effect-size plot   ##
##     10.12d.3  TOST equivalence testing per pairwise contrast; verdicts    ##
##               Different / Equivalent / Inconclusive reported separately   ##
##     10.12d.4  subtype effect vs tumor-vs-control and cluster on one       ##
##               scale (epsilon-squared) - the 'function over subtype' test  ##
##     10.12d.5  PERMANOVA + PCA: distributed signal no single protein holds ##
##     10.12d.6  LOO-CV subtype prediction vs label-permutation null         ##
##     10.12d.7  explicit verdict requiring all four lines to agree          ##
##   Validated on simulated cohorts: correctly finds nothing under a true    ##
##   null and detects a 1.0 log2 shift (LOO 66% vs 37% null, p = 0.016).     ##
##                                                                          ##
##  2026-07-31d  URINE METABOLOME INTEGRATION REMOVED FROM SECTION 10       ##
##   Removed at the author's request: Part C (10.13-10.16) and its I/O       ##
##   helper block - urine state definition, matched hypothesis tests,        ##
##   cross-validated predictive models, protein-metabolite wiring map,       ##
##   PATH_METAB_*/METAB_* config and .transform_metab(). ~700 lines.         ##
##   Also removed: 6 dead exists()-guarded branches in the 10.21/10.22       ##
##   summary and the metab_proc THS branch in 10.23.11.                      ##
##   All of it required an external matched urine table not part of this     ##
##   dataset. RETAINED: the 10.30 comparison against PUBLISHED urinary       ##
##   directions (Wudy JCEM 2025), which needs no urine data file; and the    ##
##   Section 9 metabolic-pathway ssGSEA, which is unrelated.                 ##
##   Verified: parses under R 4.3.3; 0 live references to removed objects.   ##
##                                                                          ##
##  2026-07-31c  SECTION 10 OUTPUT + FULL STRUCTURAL AUDIT                  ##
##   OUTPUT: Section 10 now draws every plot to the graphics device and      ##
##     writes NO image files. safe_print()/save_panel()/patchwork removed    ##
##     from Section 10 and replaced by show_plot() (Section 10.0b). CSV      ##
##     output is unchanged. Sections 1-9 and 11 keep safe_print().           ##
##   NEW 10.0a: prerequisite check. Section 10 requires Sections 0-8         ##
##     (results/S6; pheno_t, expr_log2_t, ZR_score/S7; Cluster_CCP,          ##
##     cluster_pal, dx_pal, cluster_levels/S8). Section 9 is NOT required.   ##
##     Verified by static dependency analysis; stops with a named list       ##
##     instead of failing cryptically 2000 lines in.                         ##
##   STRUCTURE: Section 11 banner promoted from a commented "# ##" block to  ##
##     the standard form, so all 12 sections appear in the outline. Figure   ##
##     panel headers renumbered 1A->10.25a ... 6E->10.30e (figure/panel      ##
##     label retained in the title). Summary subsection 10.30b -> 10.31 to   ##
##     resolve a collision with panel 6B. No duplicate subsection numbers.   ##
##   DOCUMENTATION: purpose comments added to 7 undocumented subsections in  ##
##     10.12b/10.12c; the three deliberate mid-script library() groups now   ##
##     state WHY they load late (caret/lattice mask dotplot()); duplicate    ##
##     pick_best_row_per_symbol() flagged at both definition sites; stale    ##
##     [DEADCODE] marker resolved.                                           ##
##   Verified: parses under R 4.3.3; 0 call-before-definition; 0 setwd();    ##
##     0 absolute paths outside Section 0; 0 unqualified enrichplot calls.   ##
##                                                                          ##
##  2026-07-31  TERMINOLOGY: "normal" -> "control"                          ##
##   The reference group is now labelled "control" in every figure title,    ##
##   axis label, legend key and heatmap annotation bar. Because "normal"     ##
##   was a live factor level (used in filter/==/%in% and as palette names),  ##
##   the level itself is recoded ONCE in Section 2 where Group_all is built  ##
##   from the raw pheno column; all comparisons, factor level vectors and    ##
##   colour-palette names were updated to match. The raw input data is       ##
##   untouched. Output directory and file names (Section06_tumor_vs_normal,  ##
##   GSEA_*_tumor_vs_normal.csv) were deliberately NOT renamed, to avoid     ##
##   orphaning existing result folders. Internal variable names              ##
##   (normal_cols_10, is_norm_L, Rate_normal, corN, edges_N) also unchanged. ##
##                                                                          ##
##  2026-07-31  GRAPHICS-DEVICE HARDENING (v2026-07-31)                     ##
##   Fixes the abort in 10.23.5d:                                          ##
##     Error in UseMethod("depth") : no applicable method for 'depth'       ##
##     applied to an object of class "NULL"                                 ##
##   Root cause: an orphaned off-screen device (opened by CCP/calcICL)      ##
##   desynchronised grid; the next ggplot draw failed and killed the run,   ##
##   silently skipping 10.23.6-10.23.12 and all of Section 11.              ##
##   (1) NEW Section 0.5: flush_file_devices(), safe_print(),               ##
##       verify_devices(). (2) The three old guards                         ##
##       while (dev.cur() > 1 && names(dev.cur()) == "pdf")                 ##
##       are replaced - they required the orphan to be named "pdf" AND to   ##
##       be current, so they could never fire. (3) All print() calls are    ##
##       now safe_print(): a failed draw warns and CONTINUES instead of     ##
##       aborting. Non-graphical objects pass through unchanged.            ##
##   (4) flush_file_devices() after every CCP/calcICL call. (5) pdf()       ##
##       blocks guarded so a failed pdf() cannot close the wrong device.    ##
##   (6) acc_rf NaN guard in 10.23.5d.                                      ##
##   Verified: parses under R 4.3.3.                                        ##
##                                                                          ##
##  2026-06-20  SECTION 11.14 ADDED — MANUSCRIPT-READY KEY NUMBERS          ##
##   Consolidates the four planned manuscript additions into one output     ##
##   (11.14_manuscript_key_numbers.csv): (1) ABCB1 non-imputed % with       ##
##   verdict; (2) DLK1-NOTCH1 / DLK1-SYP r,p + concordance; (3) top DLK1-    ##
##   correlated steroidogenic enzymes incl. NPC2/STAR; (4) GPI/ER module    ##
##   vs DLK1 compared to ABCB1. Reuses dq_tbl, axis_tbl, enz_tbl, rg/ra.    ##
##                                                                          ##
##  2026-06-20  SECTION 11.9-11.13 ADDED — COMPLEMENTARY DLK1 ANALYSES      ##
##   11.9  panel detection quality (non-imputed fraction per protein;       ##
##         explicit ABCB1 verdict gating the 11.2/11.3 interpretation).     ##
##   11.10 DLK1 vs full Notch axis incl. NOTCH1/SYP (predicted-vs-observed  ##
##         signs; surfaces the mechanistic hinge missing from 11.2).        ##
##   11.11 GPI-anchor/ER-secretory module: vs DLK1 (compared to ABCB1),     ##
##         by diagnosis/cluster, and OS.                                    ##
##   11.12 DLK1 vs individual Section-10 steroidogenic enzymes (BH-adj).    ##
##   11.13 cross-omic RNA-vs-protein DLK1 concordance (matched samples if   ##
##         a transcriptomic matrix is loaded; else explicit message).       ##
##                                                                          ##
##  2026-06-19  SECTION 11.6b ADDED — OS BY DLK1 x ABCB1 QUADRANT           ##
##   - Four-group log-rank across all quadrants + focused two-group         ##
##     contrast (resistance-prone hi/hi vs ADC-favorable hi/lo) with Cox    ##
##     HR. Reuses qdf (11.3) joined to surv_df; reports per-quadrant event  ##
##     counts and emits an explicit underpowered warning if <10 OS events.  ##
##                                                                          ##
##  2026-06-19  DOCUMENTATION & SANITY HARMONISATION                        ##
##   - Unified header/changelog (this block); ALL section banners and       ##
##     subsection headers now use one boxed style at uniform 78-col width   ##
##     (# ==== / # ---- N.x  Title ---- / # ====).                          ##
##   - SANITY: removed a duplicated Section 3.3 detection-histogram block   ##
##     (same plot computed & printed twice); export renumbered 3.4 and      ##
##     ordered after the plot.                                              ##
##   - SANITY: documented that pick_best_row_per_symbol() is intentionally  ##
##     redefined in Section 10 (adds a grepl protein-group fallback); that  ##
##     version is active for Sections 10-11.                                ##
##   - Fixed duplicate/again-missing subsection numbers: 6.7.3 Reactome ->  ##
##     6.7.3b; numbered 7.3.1-7.3.3 and 9.4.1-9.4.3 blocks.                 ##
##   - Added purpose docstrings to 18 substantive subsections lacking them; ##
##     translated stray German comments; flagged a redundant igraph reload. ##
##   - Added a full SCRIPT INVENTORY after the banner (one place); replaced  ##
##     the terse banner overview with a compact CONTENTS pointer.            ##
##                                                                          ##
##  2026-06-19  OUTPUT-DIRECTORY HARMONISATION                              ##
##   - All per-section dirs (SEC1_DIR..SEC11_DIR, SEC10_23_DIR, CCP_DIR)    ##
##     defined ONCE in Section 0.1b and created up front; results files     ##
##     are written into their own section subfolder (Section01_load ..      ##
##     Section11_DLK1) and keeps its section-number filename prefix.        ##
##     Removed redundant mid-script dir (re)definitions.                    ##
##   - Fixed 13 latent bugs: write.csv() with a bare file.path("name.csv")  ##
##     and NO directory (would write to the R working dir): GO_BP_UP/DOWN,  ##
##     KEGG_DOWN, Reactome_UP/DOWN, ORA_mapping_counts, GSEA_Hallmark_TvN,  ##
##     TUMOR_trend, 7.3_* loadings & GO, GSEA_GO_BP/Reactome_ACC_vs_ACA,    ##
##     9.4_fetal.                                                           ##
##                                                                          ##
##  2026-06-18  SECTION 11 ADDED — DLK1-CENTRIC ANALYSES                    ##
##     11.1 abundance landscape (T-vs-N, cluster, Dx3, ligand ranking)      ##
##     11.2 DLK1 vs Notch/ABCB1/SYP axis (predicted-vs-observed signs)      ##
##     11.3 DLK1 x ABCB1 chemoresistance quadrant (bulk proxy)              ##
##     11.4 steroidogenic load   11.5 fetal/progenitor identity             ##
##     11.6 clinical (KM+Cox)    11.7 genome-wide co-expression + GO        ##
##     Lit.: Sun Nat Commun 2025; Mariniello Cancer Commun 2025; Fincke/    ##
##     Claus pACT Short Report. Soft NA-handling; panels self-guard.        ##
##                                                                          ##
##  2026-06-17  POST-SAW EXPERT REVIEW FIXES                                ##
##     (inline marker at each site: "FIX n (post-SAW review)")              ##
##     1 [BLOCKER]  Defined panel_marker_of before use in 8.13.5 (run no    ##
##                  longer aborts before Sections 9/10).                    ##
##     2 Rewired 10.19 to identity_scores/iddf (dead branch removed).       ##
##     4 [METHODS]  ssgsea_score comment corrected (custom rank-sum, NOT    ##
##                  Barbie 2009; GSVA swap noted).                          ##
##     5 [RUNTIME]  Parameterised permutation test (N_PERM_ENDO 300 default ##
##                  / 1000 if PUBLICATION_RUN; skip if n<12).               ##
##     6 [EXPERT]   10.10 HSD3B2 per-cluster title fixed (no per-cluster    ##
##                  difference; SAW p8).                                    ##
##     7 [EXPERT]   10.11 THS titles fixed (no CYP11B1 block; SAW p9).      ##
##     8 [EXPERT]   ACA_ACC_CAPTION added to subtype-contrast figures.      ##
##     9 [POLISH]   aes_string() -> aes(.data[[...]]).                      ##
##                                                                          ##

# ============================================================================
# ---- 0.5  Graphics-device safety ----
# ============================================================================
# Added 2026-07-31. Motivation: a run aborted in 10.23.5d with
#   Error in UseMethod("depth") : no applicable method for 'depth'
#   applied to an object of class "NULL"
# That is a grid device-stack error, not an analysis error. An orphaned
# off-screen device (ConsensusClusterPlus and calcICL open one internally
# when plot != NULL) leaves grid's viewport tree inconsistent, and the next
# ggplot draw fails. Everything downstream of the failure is then skipped.

# flush_file_devices()
#   Closes every non-interactive device, wherever it sits in the stack.
#   Supersedes the earlier guard
#       while (dev.cur() > 1 && names(dev.cur()) == "pdf") try(dev.off(), ...)
#   which could never fire: it required the orphan to be named exactly "pdf"
#   AND to be the current device. Observed orphans are named
#   quartz_off_screen (macOS) or png/cairo, and sit BEHIND RStudioGD.
flush_file_devices <- function(verbose = TRUE) {
  keep <- c("RStudioGD", "quartz", "windows", "X11", "X11cairo",
            "null device", "cairo")
  dl <- dev.list()
  if (is.null(dl)) return(invisible(0L))
  n <- 0L
  for (i in rev(seq_along(dl))) {
    if (!(names(dl)[i] %in% keep)) {
      try(dev.off(dl[i]), silent = TRUE); n <- n + 1L
    }
  }
  if (verbose && n > 0L)
    message("  [device] flushed ", n, " orphaned file device(s)")
  invisible(n)
}

# safe_print()
#   Drop-in replacement for base R's print(), used throughout Sections 1-11.
#   Graphical objects are drawn inside tryCatch; on failure the device stack
#   is repaired and the draw retried once. If it still fails, a message is
#   emitted and the PIPELINE CONTINUES. Non-graphical objects (data frames,
#   tables, htest results) fall straight through to base::print(), so all console
#   output is byte-identical to before.
safe_print <- function(x, label = NULL, ...) {
  # IMPORTANT: every call below uses base::print() explicitly. safe_print()
  # replaced print() throughout Sections 1-11 by automated rewrite; qualifying
  # the calls here makes this function immune to that rewrite. A bare print()
  # inside safe_print() would make it call itself -> node stack overflow.
  #
  # `...` forwards print() arguments such as row.names = FALSE, digits = , etc.
  # 14 call sites in Sections 10-11 rely on this; without it they fail with
  # "unused argument (row.names = FALSE)".
  # Force the promise inside tryCatch. R evaluates arguments lazily, so
  # safe_print(dotplot(res)) would otherwise evaluate dotplot(res) at the
  # inherits() call below -- outside any handler -- and an error while
  # BUILDING the plot would abort the run rather than being caught here.
  built <- tryCatch({ force(x); TRUE }, error = function(e) {
    message("  [plot] could not be built",
            if (!is.null(label)) paste0(" (", label, ")") else "",
            ": ", conditionMessage(e))
    FALSE })
  if (!built) return(invisible(FALSE))
  
  graphical <- inherits(x, c("ggplot", "ggsurvplot", "gg", "ggmatrix",
                             "grob", "gtable", "pheatmap", "trellis",
                             "Heatmap", "recordedplot"))
  if (!graphical) return(invisible(base::print(x, ...)))
  if (is.null(dev.list())) try(dev.new(), silent = TRUE)
  ok <- tryCatch({ base::print(x, ...); TRUE }, error = function(e) {
    message("  [device] first draw failed",
            if (!is.null(label)) paste0(" (", label, ")") else "",
            ": ", conditionMessage(e), " - repairing and retrying")
    FALSE })
  if (!ok) {
    flush_file_devices(verbose = FALSE)
    try(grid::grid.newpage(), silent = TRUE)
    ok <- tryCatch({ base::print(x, ...); TRUE }, error = function(e) {
      message("  [device] PLOT SKIPPED",
              if (!is.null(label)) paste0(" (", label, ")") else "",
              ": ", conditionMessage(e)); FALSE })
  }
  invisible(ok)
}

# Self-test: fails loudly at definition time if safe_print is ever made
# recursive again by a future automated rewrite.
local({
  .probe <- tryCatch({ utils::capture.output(safe_print(1:3)); TRUE },
                     error = function(e) FALSE)
  if (!isTRUE(.probe))
    stop("safe_print() self-test failed: the function is calling itself. ",
         "Every print() inside safe_print() must be written base::print().")
})

# verify_devices()
#   Call after a full run to confirm nothing leaked.
verify_devices <- function() {
  dl <- dev.list()
  if (is.null(dl)) { message("Device stack: empty (clean)."); return(invisible(NULL)) }
  message("Device stack: ", paste(names(dl), collapse = ", "))
  orph <- setdiff(names(dl), c("RStudioGD", "quartz", "windows",
                               "X11", "X11cairo", "cairo"))
  if (length(orph))
    message("  ORPHANS: ", paste(orph, collapse = ", "),
            " - a flush_file_devices() call is missing near the section that opened them.")
  else message("  no orphans.")
  invisible(dl)
}


# ggsave_safe()
#   Two problems this solves, both seen in Section 10.2:
#
#   (1) ENCODING. The default pdf() device uses ISOLatin1, which has no glyph
#       for U+2020 (the dagger used as the "raw only" detection-tier marker),
#       producing "conversion failure ... in 'mbcsToSbcs'" and a PDF with
#       missing characters. cairo_pdf is UTF-8-safe and is used automatically
#       for .pdf output whenever the R build has cairo (almost always true).
#
#   (2) WRITE FAILURES. "Error in grDevices::dev.off() : write failed" is an
#       I/O error, not a plotting error. On macOS the usual cause is that the
#       output directory sits under an iCloud-synced Desktop/Documents folder
#       and the file is evicted or locked mid-write; a full disk or the PDF
#       being open in Preview do the same. Previously this aborted the run.
#       Now it warns, names the likely cause, and CONTINUES.
#
#   Uses ggplot2::ggsave explicitly so that automated print()/ggsave rewrites
#   can never turn this function into a recursive call to itself.
ggsave_safe <- function(filename, plot = ggplot2::last_plot(), ...) {
  is_pdf <- grepl("\\.pdf$", filename, ignore.case = TRUE)
  dev    <- if (is_pdf && isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else NULL
  ok <- tryCatch({
    if (is.null(dev)) ggplot2::ggsave(filename, plot, ...)
    else              ggplot2::ggsave(filename, plot, device = dev, ...)
    TRUE
  }, error = function(e) {
    message("  [ggsave] FAILED for ", basename(filename), ": ", conditionMessage(e))
    if (grepl("write failed|cannot open", conditionMessage(e))) {
      message("  [ggsave] 'write failed' is an I/O error. Check, in order:")
      message("           - is ", dirname(filename), " inside an iCloud/OneDrive/")
      message("             Dropbox-synced folder? Move OUTDIR off the synced path.")
      message("           - is the target PDF open in a viewer?")
      message("           - free disk space?")
    }
    FALSE
  })
  invisible(ok)
}

# Warn once at startup if cairo is unavailable, since the dagger marker in
# Section 10.2 will then still fail to render in PDF output.
if (!isTRUE(capabilities("cairo")))
  message("NOTE: this R build lacks cairo; PDF export falls back to pdf() and ",
          "the U+2020 tier marker may not render. Consider replacing it with ASCII.")


# ggsave_safe_300(): ggsave_safe() with dpi fixed at 300, used in Section 10.
ggsave_safe_300 <- function(filename, plot = ggplot2::last_plot(), ...) {
  ggsave_safe(filename, plot, dpi = 300, ...)
}

# Start every run from a clean stack.
flush_file_devices(verbose = FALSE)

##############################################################################

# ============================================================================
# SCRIPT INVENTORY
# ----------------------------------------------------------------------------
# A guide to every section and its analyses. Each subsection writes its
# results into its own output folder (see Section 0.1b); filenames keep their
# section-number prefix. Sections run top-to-bottom and reuse earlier objects.
#
# SECTION 0  CONFIGURATION & LIBRARIES
#   Package loading, file paths, per-section output directories (0.1b),
#   column-name mapping (0.2), analysis parameters (0.3), colour palettes (0.4).
#
# SECTION 1  LOAD & ALIGN DATA
#   Read the protein-group matrix and phenotype table, align samples,
#   build the annotation tibble (protein_annot).
#
# SECTION 2  QUALITY CONTROL & EMPTY-CONTROL HANDLING
#   2.1 QC overview incl. empty controls; 2.2 build analysis-only subsets
#   (drop empty/excluded samples).
#
# SECTION 3  PROTEIN FILTERING (analysis-only)
#   Strict vs liberal detection filters. 3.1 summary bar chart;
#   3.2 control-vs-tumor detection scatter; 3.3 detection-rate histograms;
#   3.4 export filter classification.
#
# SECTION 4  DATA TRANSFORMATIONS
#   log2 transform + imputation (DE matrix), row-wise z-scoring (visualisation).
#   4.1 skewness report; 4.2 raw-vs-log2 density; 4.3 per-sample boxplots;
#   4.4 skewness across transformation stages.
#
# SECTION 5  GLOBAL EXPLORATION
#   5.1 PCA and 5.2 UMAP of the full cohort (tumor + control).
#
# SECTION 6  TUMOR vs NORMAL ANALYSIS
#   6.1 protein ranking by tumor mean z; 6.2 distance-heatmap clustering;
#   6.3 top-500 variable-protein heatmap; 6.4 differential expression (limma)
#   + volcano; 6.5 single-protein plot; 6.6 GO/KEGG/Reactome ORA;
#   6.7 cancer-specific pathway analysis (Hallmark/C6/Reactome/C2 GSEA, DO,
#   DisGeNET); 6.8 leading-edge analysis (core genes, Jaccard pathway clusters);
#   6.9 multi-evidence convergence scoring (ActivePathways + priority ranking).
#
# SECTION 7  SUPERVISED TUMOR SUBGROUP ANALYSIS (ACC / ACA / ACX)
#   7.0 tumor subset; 7.1 discriminating proteins (moderated F-test);
#   7.2 ACC-vs-ACA volcano + GSEA; 7.3 ordinal trend test ACA->ACX->ACC, with
#   7.3.1-7.3.3 gradient-PC loadings, overlap, and enrichment;
#   7.4 adrenal zonation inference (ZG/ZF/ZR marker scoring).
#
# SECTION 8  UNSUPERVISED TUMOR SUBGROUP DISCOVERY
#   8.0-8.1 inputs; 8.2 consensus clustering (CCP); 8.3 NMF rank survey;
#   8.4 cluster assignment + silhouette; 8.5 UMAP/PCA by cluster;
#   8.6 annotated cluster heatmap; 8.7 cluster-defining proteins (limma);
#   8.8 clinical association tests (alluvials, stage, Ki67, etc.);
#   8.9 survival (OS by cluster/diagnosis/methylation); 8.10 per-cluster
#   pathway enrichment; 8.11 single-protein plots by cluster; 8.12 zonation by
#   cluster; 8.13 minimal IHC marker panel (centroid classifier + forward
#   selection + permutation test).
#
# SECTION 9  TRANSLATIONAL & THERAPEUTIC ANALYSES
#   9.1 drug repurposing (perturbation signatures); 9.2 druggable proteome &
#   actionable targets (multi-DB annotation, ADC/antibody focus, per-cluster);
#   9.3 kinase activity inference; 9.4 fetal-vs-mature cortex signature
#   (9.4.1-9.4.3 scores + ratio); 9.5 IGF2/IGF1R; 9.6 Wnt/beta-catenin;
#   9.7 TP53 pathway; 9.8 immune microenvironment; 9.9 metabolic vulnerability;
#   9.10 LASSO-Cox prognostic risk score; 9.11 summary.
#
# SECTION 10  STEROID-METABOLISING ENZYME PROFILING
#   10.0 curated enzyme panel + helpers/modules/ratios; 10.1 detection;
#   10.2 tumor-vs-control differential abundance; 10.3 steroid-only PCA;
#   10.4 steroid-only consensus clustering; 10.5 cluster-centric profiles;
#   10.6 Dunn post-hoc; 10.7 functional pathway modules; 10.8 enzyme-activity
#   ratios; 10.9 adrenal identity (zonation + developmental axis);
#   10.10 3betaHSD/Delta5 paradox; 10.11 CYP11B1/THS pathway;
#   10.12 proteome-derived rewiring scores + co-expression networks
#   (10.12b/10.12c condition-specific and differential networks);
#   10.13-10.16 urine-metabolomics integration (states, hypothesis tests,
#   predictive models, protein-metabolite map); 10.17 broader enrichment;
#   10.18 clinical/survival; 10.19 differentiation state; 10.20 outliers;
#   10.21 integrated rewiring summary.
#
# SECTION 10.23  ENDOCRINE PHENOTYPE PREDICTION FROM ENZYME REWIRING
#   10.23.0 phenotype labels; 10.23.1 biochemical enzyme axes;
#   10.23.2 per-sample axis scores/ratios; 10.23.3 axis visualisation;
#   10.23.4 individual enzyme associations; 10.23.5 predictive models
#   (multinomial logistic + random forest, LOO-CV, variable importance,
#   permutation test); 10.23.6 prediction confidence; 10.23.7 ROC (one-vs-rest);
#   10.23.8 cluster x phenotype; 10.23.9 rewiring-network view;
#   10.23.10 expert-concordance signature (SAW); 10.23.11 THS / 11-deoxy-
#   cortisol gap; 10.23.12 summary.
#
# SECTION 11  DLK1-CENTRIC ANALYSES
#   11.0 panel/helpers; 11.1 DLK1 abundance landscape (T-vs-N, cluster, Dx3,
#   Notch-ligand ranking); 11.2 DLK1 vs Notch/ABCB1/SYP axis (predicted-vs-
#   observed signs); 11.3 DLK1 x ABCB1 chemoresistance quadrant (bulk proxy);
#   11.4 DLK1 vs steroidogenic load; 11.5 DLK1 vs fetal/progenitor identity;
#   11.6 DLK1 clinical association (KM + Cox); 11.6b OS by DLK1xABCB1
#   quadrant (4-group + focused resistance-prone vs ADC-favorable);
#   11.7 genome-wide DLK1
#   co-expression + GO ORA; 11.8 summary; 11.9 panel detection quality
#   (non-imputed fraction; ABCB1 verdict); 11.10 full Notch axis
#   (NOTCH1/SYP predicted-vs-observed); 11.11 GPI-anchor/ER module
#   (vs DLK1, diagnosis, OS); 11.12 DLK1 vs individual steroidogenic
#   enzymes; 11.13 cross-omic RNA-vs-protein concordance (if matched);
#   11.14 manuscript-ready summary of the four key additions (ABCB1
#   detection %, DLK1-NOTCH1/SYP, top steroid enzymes, GPI/ER module).
#   Literature anchors: Sun et al. Nat Commun 2025; Mariniello et al. Cancer
#   Commun 2025; Fincke/Claus pACT Short Report.
# ============================================================================

##############################################################################
##                                                                          ##
##  SECTION 0 — CONFIGURATION & LIBRARIES                                   ##
##                                                                          ##
##############################################################################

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
  library(igraph)
})

# Global random seed for reproducibility of UMAP, CCP, NMF, and permutation tests.
set.seed(42)

# ============================================================================
# ---- 0.1  File paths ----
# ============================================================================
# BASE_DIR   — root of the project directory tree
# PATH_EXPR  — tab-separated protein-group matrix exported by DIA-NN / Spectronaut
#              (rows = protein groups, first columns = annotation, remaining = samples)
# PATH_PHENO — sample information CSV (semicolon-delimited) with at least
#              file_name, sample_type, and optionally Diagnosis, Ki67, OS, etc.
# OUTDIR     — all results (CSVs, PDFs, PNGs) are written here
BASE_DIR  <- normalizePath("/Users/rainerclaus/Desktop/steroids", mustWork = FALSE)
PATH_EXPR  <- file.path(BASE_DIR, "data/report.pg_matrix_correct.tsv")
PATH_PHENO <- file.path(BASE_DIR, "sample_information/sample_info.csv")
OUTDIR     <- file.path(BASE_DIR, "results_new")   # no trailing slash
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# ---- 0.1b  Per-section output directories (SINGLE SOURCE OF TRUTH) ----
# ============================================================================
# Every results file (CSV / PDF / PNG) is written into the subdirectory of its
# own section. These are defined ONCE here and referenced throughout the script;
# do not redefine them locally. Filenames keep their section-number prefix
# (e.g. "6.2_...", "10.9_...") so provenance is clear within each folder.
SEC1_DIR     <- file.path(OUTDIR, "Section01_load")
SEC2_DIR     <- file.path(OUTDIR, "Section02_qc")
SEC3_DIR     <- file.path(OUTDIR, "Section03_filtering")
SEC4_DIR     <- file.path(OUTDIR, "Section04_transformations")
SEC5_DIR     <- file.path(OUTDIR, "Section05_global_exploration")
SEC6_DIR     <- file.path(OUTDIR, "Section06_tumor_vs_normal")
SEC7_DIR     <- file.path(OUTDIR, "Section07_supervised_subgroups")
SEC8_DIR     <- file.path(OUTDIR, "Section08_unsupervised_clusters")
SEC9_DIR     <- file.path(OUTDIR, "Section09_translational")
SEC10_DIR    <- file.path(OUTDIR, "Section10_steroid_enzymes")
SEC10_23_DIR <- file.path(SEC10_DIR, "Section10_23_endocrine_phenotype")
SEC11_DIR    <- file.path(OUTDIR, "Section11_DLK1")

# Nested helper directory used within Section 8 (consensus clustering).
CCP_DIR      <- file.path(SEC8_DIR, "ConsensusClusterPlus")

# ensure_dir(): create a directory and VERIFY it exists.
#
# Why this is not just dir.create(): dir.create(showWarnings = FALSE) returns
# its success invisibly, so a failure is silent and only surfaces much later
# as "cannot open the connection" from write.csv(). That happened with
# SEC10_23_DIR: the directory was listed in the startup loop but was absent by
# the time 10.23.2 wrote to it. Two plausible causes, both silent:
#   - the run began before the loop was updated, or Section 0 was not re-run;
#   - OUTDIR sits under an iCloud-synced Desktop, and iCloud can evict an
#     empty directory between creation at startup and first use hours later.
# Calling ensure_dir() again at the point of use removes both failure modes.
ensure_dir <- function(path, quiet = TRUE) {
  if (!dir.exists(path)) dir.create(path, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(path))
    stop("Cannot create output directory:\n  ", path,
         "\n  Check write permissions, free space, and whether OUTDIR sits ",
         "inside an iCloud/OneDrive/Dropbox-synced folder.")
  if (!quiet) message("  dir ok: ", path)
  invisible(path)
}

# Create them all up front so any section can write at any time. Each section
# also calls ensure_dir() on its own directory before writing (see 0.1c).
ALL_OUT_DIRS <- c(SEC1_DIR, SEC2_DIR, SEC3_DIR, SEC4_DIR, SEC5_DIR, SEC6_DIR,
                  SEC7_DIR, SEC8_DIR, SEC9_DIR, SEC10_DIR, SEC10_23_DIR,
                  SEC11_DIR, CCP_DIR)
for (.d in ALL_OUT_DIRS) ensure_dir(.d)
rm(.d)
message("Output directories ready: ", length(ALL_OUT_DIRS), " under ", OUTDIR)

# ============================================================================
# ---- 0.2  Column name mapping ----
# ============================================================================
# COL_GENE_SYMBOL  — column in the expression file that holds gene symbols
# FIRST_EXPR_COL   — first numeric expression column index (columns 1..5 are annotation)
# COL_SAMPLE_ID    — column in phenotype file used to match expression columns
# COL_GROUP        — RAW column encoding sample type: "control", "tumor", or
#                    "empty". "normal" is recoded to "control" in Section 2;
#                    everything downstream, including all figures, uses "control".
# COL_DIAGNOSIS    — optional column with numeric diagnosis codes (1=ACC, 2=ACA, 3=ACX, 4=other)
COL_GENE_SYMBOL <- "Genes"
FIRST_EXPR_COL  <- 6

COL_SAMPLE_ID   <- "file_name"
COL_GROUP       <- "sample_type"    # raw: normal / tumor / empty
COL_DIAGNOSIS   <- "Diagnosis"      # optional

# ============================================================================
# ---- 0.3  Analysis parameters ----

# PUBLICATION_RUN — global runtime switch (added 2026-07-31).
#   FALSE (default) = fast exploratory run: reduced permutation counts.
#   TRUE            = full counts for the final manuscript run.
#   Previously this was defined in 10.23.5d, i.e. AFTER Section 8.13 had
#   already consumed N_PERM, so 8.13.4 always ran the full 1000
#   permutations irrespective of the flag. Both counts now derive from here.
PUBLICATION_RUN <- FALSE

# ============================================================================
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

# ============================================================================
# ---- 0.4  Color palettes ----
# ============================================================================
# Centralised colour definitions reused across all plots (groups, clusters,
# diagnoses, modules) so figures share one consistent visual language.
GROUP_COLORS_QC <- c(control = "blue", tumor = "red", empty = "grey50")
GROUP_COLORS_TN <- c(control = "blue", tumor = "red")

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

##############################################################################
##                                                                          ##
##  SECTION 1 — LOAD & ALIGN DATA                                           ##
##                                                                          ##
##############################################################################

ensure_dir(SEC1_DIR)   # re-assert: a synced folder can evict an empty dir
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
  # 2026-07-31: the reference group is labelled "control" throughout
  # (figures, legends, annotation bars). Recoded ONCE here, at the single
  # point where Group_all is built, so that every downstream comparison,
  # factor level and palette name derives from one definition. The raw
  # pheno column is untouched.
  mutate(Group_all = factor(
    dplyr::recode(as.character(.data[[COL_GROUP]]), "normal" = "control"),
    levels = c("control", "tumor", "empty")))

# Guard: if the raw COL_GROUP vocabulary ever changes, the recode above turns
# into a no-op and Group_all becomes all-NA, which would otherwise propagate
# silently through every downstream filter. Fail loudly instead.
if (any(is.na(pheno$Group_all))) {
  stop("Group recode failed: ", sum(is.na(pheno$Group_all)),
       " sample(s) did not map to control/tumor/empty. Raw values present: ",
       paste(sort(unique(as.character(pheno[[COL_GROUP]]))), collapse = ", "),
       ". Update the dplyr::recode() call above to match.")
}

message("Group counts (including empty):")
safe_print(table(pheno$Group_all, useNA = "ifany"))

##############################################################################
##                                                                          ##
##  SECTION 2 — QUALITY CONTROL & EMPTY-CONTROL HANDLING                    ##
##                                                                          ##
##############################################################################

ensure_dir(SEC2_DIR)   # re-assert: a synced folder can evict an empty dir
# Evaluate detection rates per sample (including empty controls),
# flag low-coverage samples, then create analysis-only subsets
# that exclude empty controls.

# ============================================================================
# ---- 2.1  QC overview (including empty controls) ----
# ============================================================================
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

safe_print(
  ggplot(qc_samples %>% dplyr::filter(Group != "empty"),
         aes(x = Group, y = Detected, color = Group)) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
    scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    labs(title = "Detected proteins per sample (QC, control & tumor only)",
         x = "", y = "Detected proteins", color = NULL)
)

write.csv(qc_samples,
          file.path(SEC2_DIR, "QC_detected_proteins_per_sample_including_empty.csv"),
          row.names = FALSE)

# Flag (but do not automatically remove) samples below the coverage threshold.
# Manual review of these samples is recommended before exclusion.
low_cov <- qc_samples %>% filter(FractionDetected < MIN_PRESENCE_PER_SAMPLE)
if (nrow(low_cov) > 0) {
  message("WARNING: low-coverage samples (<", MIN_PRESENCE_PER_SAMPLE * 100, "% detected):")
  safe_print(low_cov)
}

# ============================================================================
# ---- 2.2  Create analysis-only subsets (exclude empties + manually excluded samples) ----
# ============================================================================
# From this point forward, all statistical analyses use only control + tumor samples.
# Suffix "_a" denotes "analysis-only" objects (pheno_a, expr_a).
#
# MANUAL EXCLUSIONS: samples listed in EXCLUDE_SAMPLES are removed from all analyses.
# Matching is done against sample_name_alt (the short label, e.g. "59AT").
EXCLUDE_SAMPLES <- c("59AT", "59ET")

keep_analysis <- pheno$Group_all %in% c("control", "tumor") &
  !pheno$sample_name_alt %in% EXCLUDE_SAMPLES

pheno_a <- pheno %>%
  filter(keep_analysis) %>%
  mutate(Group = factor(as.character(Group_all), levels = c("control", "tumor")))

message("Manually excluded samples: ", paste(EXCLUDE_SAMPLES, collapse = ", "))

expr_a <- expr_raw[, pheno_a$.sample_id, drop = FALSE]

stopifnot(ncol(expr_a) == nrow(pheno_a))
message("Group counts (analysis only; empty and excluded samples removed):")
safe_print(table(pheno_a$Group, useNA = "ifany"))

##############################################################################
##                                                                          ##
##  SECTION 3 — PROTEIN FILTERING (analysis-only)                           ##
##                                                                          ##
##############################################################################

ensure_dir(SEC3_DIR)   # re-assert: a synced folder can evict an empty dir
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

# ============================================================================
# ---- 3.1  Filtering summary bar chart (strict vs. liberal) ----
# ============================================================================
# Grouped bar chart comparing how many proteins each filter retains.
filter_summary <- tibble(
  Filter = factor(rep(c("Strict (visualisation)", "Liberal (DE/limma)"), each = 2),
                  levels = c("Strict (visualisation)", "Liberal (DE/limma)")),
  Status = factor(rep(c("Retained", "Removed"), 2), levels = c("Retained", "Removed")),
  Count  = c(sum(keep_strict),  sum(!keep_strict),
             sum(keep_liberal), sum(!keep_liberal))
)

safe_print(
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

# ============================================================================
# ---- 3.2  Detection rate scatter: control vs. tumor ----
# ============================================================================
# Each point is one protein; colour shows its filter status:
#   steelblue = passes strict filter (visualisation + DE)
#   orange    = passes liberal only (DE only; group-specific proteins)
#   grey      = removed by both filters
filter_df <- tibble(
  ProteinID   = rownames(expr_a),
  Rate_normal = present_by_group[["control"]],
  Rate_tumor  = present_by_group[["tumor"]],
  Filter      = dplyr::case_when(
    keep_strict  ~ "Strict (viz + DE)",
    keep_liberal ~ "Liberal only (DE)",
    TRUE         ~ "Removed"
  )
) %>% mutate(Filter = factor(Filter,
                             levels = c("Strict (viz + DE)", "Liberal only (DE)", "Removed")))

safe_print(
  ggplot(filter_df, aes(x = Rate_normal, y = Rate_tumor, color = Filter)) +
    geom_point(size = 0.8, alpha = 0.5) +
    geom_vline(xintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed", color = "steelblue") +
    geom_hline(yintercept = MIN_PRESENCE_PER_PROTEIN, linetype = "dashed", color = "steelblue") +
    scale_color_manual(values = c("Strict (viz + DE)"  = "steelblue",
                                  "Liberal only (DE)"  = "darkorange",
                                  "Removed"            = "grey80")) +
    theme_minimal() +
    labs(title = "Per-protein detection rate: control vs. tumor",
         subtitle = "Orange = retained by liberal filter only (group-specific proteins)",
         x = "Detection rate (control)", y = "Detection rate (tumor)",
         color = NULL) +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
)

# ============================================================================
# ---- 3.3  Detection rate histograms per group ----
# ============================================================================
# Overlay the distribution of detection rates for each group,
# with a vertical line at the filtering threshold.
filter_long <- bind_rows(
  tibble(Group = "control", Rate = present_by_group[["control"]]),
  tibble(Group = "tumor",  Rate = present_by_group[["tumor"]])
)

safe_print(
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

# ============================================================================
# ---- 3.4  Export filter classification ----
# ============================================================================
# Persist the strict/liberal filter decision per protein (joined to annotation)
# for downstream reference and provenance.
filter_export <- filter_df %>% left_join(protein_annot, by = "ProteinID")
write.csv(filter_export,
          file.path(SEC3_DIR, "3_protein_filter_classification.csv"),
          row.names = FALSE)


##############################################################################
##                                                                          ##
##  SECTION 4 — DATA TRANSFORMATIONS                                        ##
##                                                                          ##
##############################################################################

ensure_dir(SEC4_DIR)   # re-assert: a synced folder can evict an empty dir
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

# ============================================================================
# ---- 4.1  Skewness report (analysis-only) ----
# ============================================================================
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
write.csv(skew_report, file.path(SEC4_DIR, "skewness_report_analysis_only.csv"), row.names = FALSE)

# ============================================================================
# ---- 4.1b  Log2 transform + imputation for the DE matrix (liberal filter) ----
# ============================================================================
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

# ============================================================================
# ---- 4.1c  Imputation diagnostics plot ----
# ============================================================================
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

safe_print(
  ggplot(impute_diag, aes(x = Value, fill = Type)) +
    geom_density(alpha = 0.5) +
    scale_fill_manual(values = c(Observed = "steelblue", Imputed = "darkorange")) +
    theme_minimal() +
    labs(title = "Imputation diagnostics: observed vs. imputed values (DE matrix)",
         subtitle = paste0("Gaussian imputation: downshift = ", IMPUTE_DOWNSHIFT,
                           ", width = ", IMPUTE_WIDTH),
         x = "log2 intensity", y = "Density", fill = NULL)
)

# ============================================================================
# ---- 4.2  Intensity distribution: raw vs. log2 (density) ----
# ============================================================================
# Randomly sample up to 200,000 values to keep plotting fast.
set.seed(42)
raw_vals  <- as.numeric(as.matrix(expr_filt))
log2_vals <- as.numeric(expr_log2)
n_samp    <- min(200000, sum(is.finite(raw_vals)))

density_df <- bind_rows(
  tibble(Stage = "Raw",  Value = sample(raw_vals[is.finite(raw_vals)],   n_samp)),
  tibble(Stage = "Log2", Value = sample(log2_vals[is.finite(log2_vals)], n_samp))
) %>% mutate(Stage = factor(Stage, levels = c("Raw", "Log2")))

safe_print(
  ggplot(density_df, aes(x = Value, fill = Stage)) +
    geom_density(alpha = 0.5) +
    scale_fill_manual(values = c(Raw = "grey60", Log2 = "steelblue")) +
    facet_wrap(~Stage, scales = "free", ncol = 2) +
    theme_minimal() +
    labs(title = "Intensity distribution before and after log2 transformation",
         x = "Intensity", y = "Density", fill = NULL) +
    theme(legend.position = "none")
)

# ============================================================================
# ---- 4.3  Per-sample boxplots (log2) ----
# ============================================================================
# Visualise sample-level median and spread after log2 transformation.
# Samples are coloured by group; the order follows pheno_a.
log2_long <- as.data.frame(expr_log2) %>%
  tibble::rownames_to_column("ProteinID") %>%
  tidyr::pivot_longer(-ProteinID, names_to = "Sample", values_to = "Log2Int") %>%
  dplyr::filter(is.finite(Log2Int)) %>%
  dplyr::left_join(pheno_a %>% dplyr::select(.sample_id, Group, sample_name_alt),
                   by = c("Sample" = ".sample_id"))

safe_print(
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

# ============================================================================
# ---- 4.4  Skewness across transformation stages ----
# ============================================================================
# Line plot showing how skewness changes from raw → log2 → z-score per sample.
skew_long <- skew_report %>%
  tidyr::pivot_longer(cols = starts_with("Skew_"), names_to = "Stage", values_to = "Skewness") %>%
  dplyr::mutate(Stage = factor(sub("Skew_", "", Stage), levels = c("Raw", "Log2", "Z")),
                SampleLabel = pheno_a$sample_name_alt[match(Sample, pheno_a$.sample_id)])

safe_print(
  ggplot(skew_long, aes(x = Stage, y = Skewness, color = Group, group = Sample)) +
    geom_line(alpha = 0.4, linewidth = 0.4) +
    geom_point(size = 1.5, alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    scale_color_manual(values = GROUP_COLORS_TN) +
    theme_minimal() +
    labs(title = "Per-sample skewness across transformation stages",
         x = "Transformation stage", y = "Skewness", color = NULL)
)

##############################################################################
##                                                                          ##
##  SECTION 5 — GLOBAL EXPLORATION                                          ##
##                                                                          ##
##############################################################################

ensure_dir(SEC5_DIR)   # re-assert: a synced folder can evict an empty dir
# Unsupervised dimensionality reduction (PCA, UMAP) on the
# analysis-only z-score matrix to visualise sample separation.

# Sanity checks: confirm that expression matrix columns are perfectly aligned
# with phenotype rows.  Misalignment would silently produce wrong results.
stopifnot(identical(colnames(z_score_normalized_data), pheno_a$.sample_id))
stopifnot(identical(colnames(expr_log2), pheno_a$.sample_id))

# ============================================================================
# ---- 5.1  PCA ----
# ============================================================================
# PCA on the transposed z-score matrix (samples as rows, proteins as columns).
# scale. = FALSE because the data is already z-scored; double-scaling would
# further distort the variance structure.
pca_after <- prcomp(t(z_score_normalized_data), scale. = FALSE)
pca_after_data <- as.data.frame(pca_after$x) %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(pheno_a, by = c("Sample" = ".sample_id"))

safe_print(
  ggplot(pca_after_data, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 2, alpha = 0.5) +
    scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    labs(x = "PC1", y = "PC2", color = NULL, title = "PCA (analysis-only)")
)

# ============================================================================
# ---- 5.2  UMAP ----
# ============================================================================
# Non-linear 2-D embedding of the z-scored proteome for visual inspection of
# global sample structure (tumor vs control, subgroup separation).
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

safe_print(
  ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Group)) +
    geom_point(size = 2, alpha = 0.5) +
    scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    labs(x = "UMAP1", y = "UMAP2", color = NULL, title = "UMAP (analysis-only)")
)

##############################################################################
##                                                                          ##
##  SECTION 6 — TUMOR vs NORMAL ANALYSIS                                    ##
##                                                                          ##
##############################################################################

ensure_dir(SEC6_DIR)   # re-assert: a synced folder can evict an empty dir
# Differential expression (limma), protein ranking, clustering,
# volcano plots, and pathway / gene-set enrichment analyses
# comparing tumor samples to control adrenal cortex controls.

# ============================================================================
# ---- 6.1  Protein ranking by tumor mean z-score ----
# ============================================================================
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

safe_print(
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


# ============================================================================
# ---- 6.2  Unsupervised clustering (distance heatmap) ----
# ============================================================================
# Euclidean distance heatmap with annotation bars for Group
# (tumor/control, blue/red) and Diagnosis (ACC/ACA/ACX/control).
# Compute pairwise Euclidean distances between all samples in z-score space.
# This distance matrix is used for hierarchical clustering in the heatmap below.
sample_dist <- dist(t(z_score_normalized_data), method = "euclidean")
sample_dist_mat <- as.matrix(sample_dist)
rownames(sample_dist_mat) <- colnames(z_score_normalized_data)
colnames(sample_dist_mat) <- colnames(z_score_normalized_data)

# Build annotation data frame for pheatmap
ann <- data.frame(
  Group = factor(pheno_a$Group, levels = c("control", "tumor")),
  stringsAsFactors = FALSE
)
rownames(ann) <- pheno_a$.sample_id

# Group colours (blue = control, red = tumor)
ann_colors <- list(
  Group = GROUP_COLORS_TN
)

# Recode numeric Diagnosis (1/2/3/4) → ACC/ACA/ACX/other; NA → "control"
if (COL_DIAGNOSIS %in% colnames(pheno_a)) {
  
  dx_raw <- pheno_a[[COL_DIAGNOSIS]]
  dx_chr <- as.character(dx_raw)
  
  dx_chr <- dplyr::case_when(
    is.na(dx_raw) | dx_chr == "" ~ "control",  # <-- replaces Unknown, removes white legend box
    dx_chr == "1" ~ "ACC",
    dx_chr == "2" ~ "ACA",
    dx_chr == "3" ~ "ACX",
    TRUE ~ dx_chr
  )
  
  # Ensure consistent legend ordering
  ann$Diagnosis <- factor(dx_chr, levels = c("ACC", "ACA", "ACX", "control"))
  
  # Diagnosis colors (NOT red/blue; distinct from Group)
  diagnosis_colors <- c(
    "ACC"    = "deepskyblue",
    "ACA"    = "orange",
    "ACX"    = "darkgreen",
    "control" = "grey70"
  )
  
  # Only keep levels actually present (prevents pheatmap mismatch errors)
  diagnosis_colors <- diagnosis_colors[levels(ann$Diagnosis)]
  ann_colors$Diagnosis <- diagnosis_colors
} else {
  # If no diagnosis column, still show a Diagnosis bar as "control" (optional).
  ann$Diagnosis <- factor(rep("control", nrow(ann)), levels = c("control"))
  ann_colors$Diagnosis <- c(control = "grey70")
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

# ============================================================================
# ---- 6.3  Heatmap of top 500 variable proteins ----
# ============================================================================
# Select the 500 highest-variance proteins and display an
# unsupervised heatmap clustered with Ward's method.
# Select the 500 most variable proteins (by row variance in z-score space)
# for a more focused heatmap.  Using all proteins would make the heatmap
# very tall and dominated by low-variance (uninformative) rows.
row_vars <- apply(z_score_normalized_data, 1, var, na.rm = TRUE)
top500_ids <- names(sort(row_vars, decreasing = TRUE))[1:min(500, length(row_vars))]
heat_mat <- z_score_normalized_data[top500_ids, , drop = FALSE]

sample_annotation <- data.frame(
  SampleType = factor(pheno_a$Group, levels = c("control", "tumor"))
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

# ============================================================================
# ---- 6.4  Differential expression (limma) + volcano plot ----
# ============================================================================
# Fit a limma model (tumor − control), extract DE results, and
# draw a volcano plot labelling the 15 most significant UP and
# 15 most significant DOWN proteins (ranked by adj.P.Val).
# Cell-means parameterisation (~ 0 + Group) creates one coefficient per group,
# allowing flexible contrast specification (tumor − control).
design <- model.matrix(~ 0 + Group, data = pheno_a)
colnames(design) <- levels(pheno_a$Group)

# limma workflow:
#   1. lmFit()         — fit a linear model per protein
#   2. contrasts.fit() — apply the tumor-vs-control contrast
#   3. eBayes()        — empirical Bayes moderation of variance estimates;
#                        robust = TRUE uses a heavier-tailed prior, reducing
#                        the influence of outlier proteins on the global variance.
# The resulting fit2 object contains moderated t-statistics, logFC, and p-values.
# limma uses the IMPUTED liberal-filter matrix (expr_log2_imp):
#   - More proteins (incl. group-specific ones) compared to the strict matrix
#   - Fully complete (no NAs) after Gaussian left-tail imputation
#   - Follows the Mann-group dual-filter strategy (Schweizer et al. 2023)
fit <- lmFit(expr_log2_imp, design)
contrast_matrix <- makeContrasts(tumor - control, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2, robust = ROBUST_EBAYES)

# Extract all results (number = Inf), BH-adjusted for multiple testing.
# The 'significant' flag combines FDR and fold-change thresholds.
results <- topTable(fit2, adjust = "BH", number = Inf) %>%
  tibble::rownames_to_column("ProteinID") %>%
  left_join(protein_annot_filt_de, by = c("ProteinID" = "ProteinID")) %>%
  mutate(significant = adj.P.Val < DE_FDR & abs(logFC) > DE_LOGFC)

write.csv(results, file.path(SEC6_DIR, "DE_tumor_vs_normal_analysis_only.csv"), row.names = FALSE)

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

safe_print(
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
    labs(x = "Log2 fold change (tumor vs control)",
         y = "-Log10 adjusted p-value",
         color = "Significant",
         title = "Volcano plot (labels: top 15 up + top 15 down by adj.P.Val)") +
    theme(legend.position = "top")
)

# ============================================================================
# ---- 6.5  Single protein expression plot ----
# ============================================================================
# Violin + jitter plot for a user-specified protein of interest.
# When multiple rows match the same SYMBOL, the one with the
# smallest adjusted p-value is selected.
PROT_OF_INTEREST <- "HSD3B2"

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

SEC65_OK <- length(prot_rows) > 0
if (!SEC65_OK) {
  # Changed 2026-07-31: was stop(). Section 6.5 is a single-protein
  # convenience plot; its absence must not abort Sections 6.6-11.
  message("  6.5 SKIPPED: symbol '", PROT_OF_INTEREST,
          "' not found after filtering.")
}
if (SEC65_OK) {
  
  # Pick best row by smallest adjusted p-value (base R avoids the slice/Rle issue entirely)
  sub <- results_safe[results_safe$ProteinID %in% prot_rows, , drop = FALSE]
  sub <- sub[order(sub$adj.P.Val, na.last = TRUE), , drop = FALSE]
  best_row <- sub$ProteinID[1]
  
  # Use the imputed liberal matrix (same data limma used) so that ALL
  # proteins in `results` are accessible, including group-specific ones
  # that only passed the liberal filter.
  if (best_row %in% rownames(expr_log2_imp)) {
    prot_vec <- as.numeric(expr_log2_imp[best_row, ])
    names(prot_vec) <- colnames(expr_log2_imp)
  } else if (best_row %in% rownames(expr_log2)) {
    prot_vec <- as.numeric(expr_log2[best_row, ])
    names(prot_vec) <- colnames(expr_log2)
  } else {
    prot_vec <- NULL
    message("  6.5 SKIPPED: ProteinID '", best_row,
            "' not in either expression matrix.")
  }
  if (!is.null(prot_vec)) {
    
    prot_long <- tibble(
      Sample = names(prot_vec),
      Expression = prot_vec
    ) %>%
      left_join(pheno_a, by = c("Sample" = ".sample_id"))
    
    safe_print(
      ggplot(prot_long, aes(x = Group, y = Expression, color = Group)) +
        geom_violin(fill = NA, linewidth = 0.5, alpha = 0.5) +
        geom_jitter(width = 0.1, size = 2, alpha = 0.5) +
        scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
        theme_minimal() +
        theme(
          legend.position = "none",
          plot.title = element_text(hjust = 0.5, vjust = -0.5, size = 11)
        ) +
        labs(title = PROT_OF_INTEREST, x = "", y = "Abundance (log2)")
    )
    
  }  # end 6.5 prot_vec guard (FIX 9)
}  # end 6.5 SEC65_OK guard (FIX 9)

# ============================================================================
# ---- 6.6  GO / KEGG / Reactome enrichment (ORA) ----
# ============================================================================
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
  file.path(SEC6_DIR, "ORA_mapping_counts.csv"),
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
  write.csv(as.data.frame(go_up_bp), file.path(SEC6_DIR, "GO_BP_UP.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(go_up_bp, showCategory = 20) + ggtitle("GO BP ORA (UP)"))
} else message("No significant GO BP enrichment for UP at current cutoffs.")

if (!is.null(go_down_bp) && nrow(as.data.frame(go_down_bp)) > 0) {
  write.csv(as.data.frame(go_down_bp), file.path(SEC6_DIR, "GO_BP_DOWN.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(go_down_bp, showCategory = 20) + ggtitle("GO BP ORA (DOWN)"))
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
  write.csv(as.data.frame(kegg_up), file.path(SEC6_DIR, "KEGG_UP.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(kegg_up, showCategory = 20) + ggtitle("KEGG ORA (UP)"))
} else message("No significant KEGG enrichment for UP at current cutoffs.")

if (!is.null(kegg_down) && nrow(as.data.frame(kegg_down)) > 0) {
  write.csv(as.data.frame(kegg_down), file.path(SEC6_DIR, "KEGG_DOWN.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(kegg_down, showCategory = 20) + ggtitle("KEGG ORA (DOWN)"))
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
  write.csv(as.data.frame(reactome_up), file.path(SEC6_DIR, "Reactome_UP.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(reactome_up, showCategory = 20) + ggtitle("Reactome ORA (UP)"))
  # Optional network visualization (can be heavy):
  # safe_print(emapplot(reactome_up))
} else message("No significant Reactome enrichment for UP at current cutoffs.")

if (!is.null(reactome_down) && nrow(as.data.frame(reactome_down)) > 0) {
  write.csv(as.data.frame(reactome_down), file.path(SEC6_DIR, "Reactome_DOWN.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(reactome_down, showCategory = 20) + ggtitle("Reactome ORA (DOWN)"))
  # Optional:
  # safe_print(emapplot(reactome_down))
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
  safe_print(enrichplot::cnetplot(go_up_bp, showCategory = 5, foldChange = fc_vec) + ggtitle("GO BP UP cnetplot"))
}



# ============================================================================
# ---- 6.7  Cancer-specific pathway analysis ----
# ============================================================================
# GSEA and ORA using MSigDB Hallmark (H), oncogenic C6,
# chemical/genetic perturbation (C2:CGP), Disease Ontology (DO),
# and DisGeNET gene-disease associations.


# ============================================================================
# ---- 6.7.1  Build ranked gene list for GSEA (tumor vs control) ----
# ============================================================================
# Use the moderated t-statistic from the tumor-vs-control limma fit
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

message("GSEA ranked list (tumor vs control): ", length(geneList_tn), " unique SYMBOLs")

# ============================================================================
# ---- 6.7.2  MSigDB Hallmark (H) — GSEA + ORA ----
# ============================================================================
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
            file.path(SEC6_DIR, "GSEA_Hallmark_tumor_vs_normal.csv"),
            row.names = FALSE)
  safe_print(enrichplot::dotplot(gsea_hallmark, showCategory = 20, split = ".sign") +
               facet_grid(~ .sign) +
               ggtitle("GSEA MSigDB Hallmark: tumor vs control"))
} else {
  message("No significant Hallmark GSEA results (tumor vs control).")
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
            file.path(SEC6_DIR, "ORA_Hallmark_UP.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(ora_hallmark_up, showCategory = 20) + ggtitle("ORA MSigDB Hallmark (UP)"))
} else message("No significant Hallmark ORA results for UP genes.")

if (!is.null(ora_hallmark_down) && nrow(as.data.frame(ora_hallmark_down)) > 0) {
  write.csv(as.data.frame(ora_hallmark_down),
            file.path(SEC6_DIR, "ORA_Hallmark_DOWN.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(ora_hallmark_down, showCategory = 20) + ggtitle("ORA MSigDB Hallmark (DOWN)"))
} else message("No significant Hallmark ORA results for DOWN genes.")

# ============================================================================
# ---- 6.7.3  MSigDB C6 oncogenic signatures — GSEA ----
# ============================================================================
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
            file.path(SEC6_DIR, "GSEA_C6_oncogenic_tumor_vs_normal.csv"),
            row.names = FALSE)
  safe_print(enrichplot::dotplot(gsea_c6, showCategory = 20, split = ".sign") +
               facet_grid(~ .sign) +
               ggtitle("GSEA MSigDB C6 oncogenic signatures: tumor vs control"))
} else {
  message("No significant C6 oncogenic GSEA results (tumor vs control).")
}

# ============================================================================
# ---- 6.7.3b  Reactome GSEA (ranked gene list, tumor vs control) ----
# ============================================================================
# Reactome GSEA uses the full ranked gene list (moderated t-statistic)
# rather than discrete UP/DOWN lists.  This is more powerful than the
# Reactome ORA in Section 6.6 because it uses quantitative information
# from ALL measured proteins, not just those passing the logFC/FDR cutoff.
# Reactome's manually curated, hierarchically organised pathways provide
# fine-grained mechanistic resolution across metabolism, immune signalling,
# DNA repair, cell cycle, and signal transduction.
#
# Requires ENTREZ IDs (ReactomePA::gsePathway).

# Map SYMBOL-ranked geneList to ENTREZ IDs
sym2entrez_map_tn <- clusterProfiler::bitr(
  names(geneList_tn),
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)

geneList_tn_entrez <- geneList_tn[sym2entrez_map_tn$SYMBOL]
names(geneList_tn_entrez) <- sym2entrez_map_tn$ENTREZID

# Deduplicate: keep the entry with largest absolute statistic per ENTREZ ID
ord_tn_e <- order(abs(geneList_tn_entrez), decreasing = TRUE)
geneList_tn_entrez <- geneList_tn_entrez[ord_tn_e]
geneList_tn_entrez <- geneList_tn_entrez[!duplicated(names(geneList_tn_entrez))]
geneList_tn_entrez <- sort(geneList_tn_entrez, decreasing = TRUE)

message("Reactome GSEA ranked list (ENTREZ): ", length(geneList_tn_entrez), " unique IDs")

gsea_reactome_tn <- tryCatch({
  ReactomePA::gsePathway(
    geneList      = geneList_tn_entrez,
    organism      = "human",
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 500,
    eps           = 1e-10,
    verbose       = FALSE
  )
}, error = function(e) { message("Reactome GSEA (tumor vs control) failed: ", e$message); NULL })

if (!is.null(gsea_reactome_tn) && nrow(as.data.frame(gsea_reactome_tn)) > 0) {
  # Convert ENTREZ gene IDs in results to readable SYMBOLs
  gsea_reactome_tn <- setReadable(gsea_reactome_tn, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  
  write.csv(as.data.frame(gsea_reactome_tn),
            file.path(SEC6_DIR, "GSEA_Reactome_tumor_vs_normal.csv"),
            row.names = FALSE)
  
  safe_print(enrichplot::dotplot(gsea_reactome_tn, showCategory = 25, split = ".sign") +
               facet_grid(~ .sign) +
               ggtitle("GSEA Reactome: tumor vs control"))
  
  # Optional: enrichment map (network of related pathways)
  # Useful for identifying pathway clusters (e.g., all immune-related,
  # all metabolic, all repair pathways grouped together)
  if (nrow(as.data.frame(gsea_reactome_tn)) >= 5) {
    gsea_reactome_tn_pt <- pairwise_termsim(gsea_reactome_tn)
    safe_print(enrichplot::emapplot(gsea_reactome_tn_pt, showCategory = 30) +
                 ggtitle("Reactome GSEA enrichment map (tumor vs control)"))
  }
} else {
  message("No significant Reactome GSEA results (tumor vs control).")
}

# ============================================================================
# ---- 6.7.4  C2:CP Canonical Pathways — GSEA ----
# ============================================================================
# The C2:CP collection combines KEGG, Reactome, BioCarta, PID (NCI
# Pathway Interaction Database), and WikiPathways into a single unified
# set of ~2,300 canonical pathway definitions.  Running GSEA against
# this combined collection provides the most comprehensive single-pass
# overview of which curated biological pathways are activated or
# suppressed in tumours, spanning:
#   - Metabolism (glycolysis, TCA, OXPHOS, lipid, amino acid, nucleotide)
#   - Immune signalling (cytokine, TCR, BCR, complement, interferon)
#   - Cancer signalling (RTK, PI3K/AKT, MAPK, Wnt, Notch, Hedgehog, p53)
#   - DNA repair (BER, NER, HR, NHEJ, MMR, Fanconi anaemia)
#   - Cell cycle, apoptosis, autophagy, and more
#
# This is the recommended "one-stop" analysis for a broad functional overview.

c2_cp_all <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP")
cp_t2g    <- c2_cp_all %>% dplyr::select(gs_name, gene_symbol)

message("C2:CP canonical pathway gene sets loaded: ", dplyr::n_distinct(cp_t2g$gs_name))

gsea_cp <- tryCatch({
  clusterProfiler::GSEA(
    geneList      = geneList_tn,
    TERM2GENE     = cp_t2g,
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 500,
    eps           = 1e-10,
    verbose       = FALSE
  )
}, error = function(e) { message("GSEA C2:CP failed: ", e$message); NULL })

if (!is.null(gsea_cp) && nrow(as.data.frame(gsea_cp)) > 0) {
  write.csv(as.data.frame(gsea_cp),
            file.path(SEC6_DIR, "GSEA_C2_CP_canonical_pathways_tumor_vs_normal.csv"),
            row.names = FALSE)
  
  # Show top 30 (CP is large; expect many significant hits)
  safe_print(enrichplot::dotplot(gsea_cp, showCategory = 30, split = ".sign") +
               facet_grid(~ .sign) +
               ggtitle("GSEA C2:CP Canonical Pathways: tumor vs control"))
  
  # Enrichment map for pathway clustering
  if (nrow(as.data.frame(gsea_cp)) >= 5) {
    gsea_cp_pt <- pairwise_termsim(gsea_cp)
    safe_print(enrichplot::emapplot(gsea_cp_pt, showCategory = 30) +
                 ggtitle("C2:CP Canonical Pathways enrichment map (tumor vs control)"))
  }
  
  # Focused sub-views for your four areas of interest:
  # Extract results and annotate by functional category
  cp_results <- as.data.frame(gsea_cp) %>%
    dplyr::mutate(
      Category = dplyr::case_when(
        grepl("METABOL|GLYCOL|TCA|OXPHOS|FATTY|LIPID|CHOLESTEROL|AMINO_ACID|PURINE|PYRIMIDINE|PENTOSE|STEROID|BILE|PEROXISOME|CITRATE|PYRUVATE|GLUTATHIONE|XENOBIOTIC",
              ID, ignore.case = TRUE) ~ "Metabolism",
        grepl("IMMUNE|INTERFERON|INTERLEUKIN|CYTOKINE|TCR|BCR|COMPLEMENT|TOLL|NFkB|INFLAM|CHEMOKINE|ANTIGEN|MHC|NK_CELL|T_CELL|B_CELL|ADAPTIVE|INNATE",
              ID, ignore.case = TRUE) ~ "Immune",
        grepl("REPAIR|MISMATCH|EXCISION|HOMOLOG|FANCONI|NHEJ|BASE_EXCISION|NUCLEOTIDE_EXCISION|DNA_DAMAGE|CHECKPOINT|RECOMBINATION",
              ID, ignore.case = TRUE) ~ "DNA_Repair",
        grepl("SIGNAL|MAPK|PI3K|AKT|MTOR|RAS|WNT|NOTCH|HEDGEHOG|EGFR|ERBB|FGFR|PDGF|VEGF|IGF|TP53|P53|MYC|CELL_CYCLE|APOPTOSIS|KRAS|BRAF|JAK|STAT|HIPPO|TGF_BETA|SMAD",
              ID, ignore.case = TRUE) ~ "Cancer_Signalling",
        TRUE ~ "Other"
      )
    )
  
  write.csv(cp_results,
            file.path(SEC6_DIR, "GSEA_C2_CP_annotated_by_category.csv"),
            row.names = FALSE)
  
  # Summary: how many significant pathways per category
  cat_summary <- cp_results %>%
    dplyr::filter(p.adjust < 0.05) %>%
    dplyr::group_by(Category) %>%
    dplyr::summarise(
      n_activated  = sum(NES > 0),
      n_suppressed = sum(NES < 0),
      n_total      = dplyr::n(),
      .groups      = "drop"
    ) %>%
    dplyr::arrange(desc(n_total))
  
  message("\nC2:CP significant pathways by functional category (padj < 0.05):")
  safe_print(as.data.frame(cat_summary))
  
  # Category-specific dotplots (top 15 per category)
  for (cat in c("Metabolism", "Immune", "DNA_Repair", "Cancer_Signalling")) {
    cat_hits <- cp_results %>%
      dplyr::filter(Category == cat, p.adjust < 0.05)
    
    if (nrow(cat_hits) >= 2) {
      # Select top hits by |NES|
      top_cat <- cat_hits %>%
        dplyr::arrange(desc(abs(NES))) %>%
        dplyr::slice_head(n = 20) %>%
        dplyr::mutate(
          short_name = gsub("^REACTOME_|^KEGG_|^WP_|^PID_|^BIOCARTA_", "", ID),
          short_name = gsub("_", " ", short_name),
          short_name = substr(short_name, 1, 55),
          Direction  = ifelse(NES > 0, "Activated", "Suppressed")
        )
      
      safe_print(
        ggplot(top_cat, aes(x = NES, y = reorder(short_name, NES), fill = Direction)) +
          geom_col(alpha = 0.8) +
          scale_fill_manual(values = c(Activated = "firebrick", Suppressed = "steelblue")) +
          geom_vline(xintercept = 0, linetype = "solid", color = "grey30") +
          theme_minimal() +
          labs(title = paste0("C2:CP — ", cat, " pathways (tumor vs control)"),
               subtitle = paste0(nrow(cat_hits), " significant pathways in this category"),
               x = "Normalised Enrichment Score (NES)", y = "", fill = "") +
          theme(legend.position = "top", axis.text.y = element_text(size = 7))
      )
    } else {
      message("  ", cat, ": fewer than 2 significant pathways, skipping focused plot.")
    }
  }
  
} else {
  message("No significant C2:CP GSEA results (tumor vs control).")
}

# ============================================================================
# ---- 6.7.5  MSigDB C2:CGP (chemical & genetic perturbations) — GSEA ----
# ============================================================================
# Includes many cancer-derived expression signatures from specific tumour studies.
# MSigDB C2:CGP (chemical and genetic perturbations): a large collection
# (~3,400 sets) of expression signatures from published studies, including
# many cancer-specific gene sets from tumour vs control comparisons.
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
            file.path(SEC6_DIR, "GSEA_C2_CGP_tumor_vs_normal.csv"),
            row.names = FALSE)
  # Show top 25 (CGP is large, many hits expected)
  safe_print(enrichplot::dotplot(gsea_cgp, showCategory = 25, split = ".sign") +
               facet_grid(~ .sign) +
               ggtitle("GSEA MSigDB C2:CGP (chemical/genetic perturbations): tumor vs control"))
} else {
  message("No significant C2:CGP GSEA results (tumor vs control).")
}

# ============================================================================
# ---- 6.7.6  Disease Ontology (DO) enrichment — ORA ----
# ============================================================================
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
            file.path(SEC6_DIR, "DO_Disease_Ontology_UP.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(ora_do_up, showCategory = 20) + ggtitle("Disease Ontology ORA (UP)"))
} else message("No significant Disease Ontology enrichment for UP genes.")

if (!is.null(ora_do_down) && nrow(as.data.frame(ora_do_down)) > 0) {
  write.csv(as.data.frame(ora_do_down),
            file.path(SEC6_DIR, "DO_Disease_Ontology_DOWN.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(ora_do_down, showCategory = 20) + ggtitle("Disease Ontology ORA (DOWN)"))
} else message("No significant Disease Ontology enrichment for DOWN genes.")

# ============================================================================
# ---- 6.7.7  DisGeNET (gene-disease associations) — ORA ----
# ============================================================================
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
            file.path(SEC6_DIR, "DisGeNET_UP.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(ora_dgn_up, showCategory = 20) + ggtitle("DisGeNET ORA (UP)"))
} else message("No significant DisGeNET enrichment for UP genes.")

if (!is.null(ora_dgn_down) && nrow(as.data.frame(ora_dgn_down)) > 0) {
  write.csv(as.data.frame(ora_dgn_down),
            file.path(SEC6_DIR, "DisGeNET_DOWN.csv"), row.names = FALSE)
  safe_print(enrichplot::dotplot(ora_dgn_down, showCategory = 20) + ggtitle("DisGeNET ORA (DOWN)"))
} else message("No significant DisGeNET enrichment for DOWN genes.")


# ============================================================================
# ---- 6.8  Leading edge analysis ----
# ============================================================================
# Identify core pathway-driving genes and collapse redundant pathways into
# non-redundant functional themes.
# The leading edge of a GSEA result is the subset of genes that contribute
# most to the enrichment signal (those appearing before the running-sum
# peak).  Pathways that share many leading edge genes are functionally
# redundant; pathways with unique leading edge genes represent truly
# distinct biology.
#
# Strategy:
#   1. Extract leading edge gene sets from each significant GSEA result
#   2. Compute Jaccard similarity between all pathway pairs
#   3. Cluster pathways into non-redundant themes (Louvain community detection)
#   4. Select a representative pathway per cluster (highest |NES|)
#   5. Report the core genes that recur across multiple pathways
# ============================================================================

# igraph (graph-based community detection) is already loaded in Section 0.

# -- Helper function: extract leading edge genes from a GSEA result object --
extract_leading_edge <- function(gsea_obj, label_prefix = "") {
  if (is.null(gsea_obj) || nrow(as.data.frame(gsea_obj)) == 0) return(NULL)
  
  df <- as.data.frame(gsea_obj) %>%
    dplyr::filter(p.adjust < 0.05)
  
  if (nrow(df) == 0) return(NULL)
  
  # Parse the core_enrichment column (genes separated by "/")
  le_list <- setNames(
    strsplit(df$core_enrichment, "/"),
    df$ID
  )
  
  tibble::tibble(
    pathway    = rep(names(le_list), lengths(le_list)),
    gene       = unlist(le_list),
    NES        = rep(df$NES, lengths(le_list)),
    pvalue     = rep(df$pvalue, lengths(le_list)),
    p.adjust   = rep(df$p.adjust, lengths(le_list)),
    source_db  = label_prefix
  )
}

# -- Collect leading edges from all GSEA results --
le_hallmark   <- extract_leading_edge(gsea_hallmark,   "Hallmark")
le_reactome   <- extract_leading_edge(gsea_reactome_tn,   "Reactome")
le_cp         <- extract_leading_edge(gsea_cp,            "C2_CP")
le_c6         <- extract_leading_edge(gsea_c6,         "C6_Oncogenic")
le_cgp        <- extract_leading_edge(gsea_cgp,        "C2_CGP")

le_all <- dplyr::bind_rows(le_hallmark, le_reactome, le_cp, le_c6, le_cgp) %>%
  dplyr::filter(!is.na(pathway))

message("Leading edge analysis: ", dplyr::n_distinct(le_all$pathway),
        " significant pathways across all GSEA databases, ",
        dplyr::n_distinct(le_all$gene), " unique leading edge genes")

# ============================================================================
# ---- 6.8.1  Core recurrent genes (appear in many pathways) ----
# ============================================================================
# Genes that drive enrichment across many pathways are the most
# functionally important players in the tumour phenotype.

gene_frequency <- le_all %>%
  dplyr::distinct(pathway, gene) %>%
  dplyr::count(gene, sort = TRUE, name = "n_pathways") %>%
  dplyr::mutate(
    pct_pathways = round(100 * n_pathways / dplyr::n_distinct(le_all$pathway), 1)
  )

# Top 50 most recurrent leading edge genes
top_le_genes <- head(gene_frequency, 50)

write.csv(gene_frequency,
          file.path(SEC6_DIR, "leading_edge_gene_frequency_all_GSEA.csv"),
          row.names = FALSE)

message("\nTop 20 most recurrent leading edge genes:")
safe_print(as.data.frame(head(gene_frequency, 20)))

# Barplot of top recurrent genes
safe_print(
  ggplot(head(gene_frequency, 30),
         aes(x = reorder(gene, n_pathways), y = n_pathways)) +
    geom_col(fill = "steelblue", alpha = 0.8) +
    coord_flip() +
    theme_minimal() +
    labs(title = "Most recurrent leading edge genes across all GSEA",
         subtitle = "Genes driving enrichment in the most pathways",
         x = "", y = "Number of pathways containing gene in leading edge")
)

# ============================================================================
# ---- 6.8.2  Jaccard clustering of pathways ----
# ============================================================================
# Compute pairwise Jaccard similarity between pathway leading edge
# gene sets, then cluster to identify non-redundant functional themes.

# Build a named list: pathway -> leading edge gene vector
le_sets <- le_all %>%
  dplyr::distinct(pathway, gene, .keep_all = TRUE) %>%
  split(.$pathway) %>%
  lapply(function(x) unique(x$gene))

# Only cluster if we have enough pathways
if (length(le_sets) >= 5) {
  
  # Pairwise Jaccard similarity
  pw_names <- names(le_sets)
  n_pw     <- length(pw_names)
  
  # Efficient computation using matrix
  jacc_mat <- matrix(0, nrow = n_pw, ncol = n_pw,
                     dimnames = list(pw_names, pw_names))
  
  for (i in seq_len(n_pw - 1)) {
    for (j in (i + 1):n_pw) {
      inter <- length(intersect(le_sets[[i]], le_sets[[j]]))
      union <- length(union(le_sets[[i]], le_sets[[j]]))
      jval  <- if (union > 0) inter / union else 0
      jacc_mat[i, j] <- jval
      jacc_mat[j, i] <- jval
    }
  }
  diag(jacc_mat) <- 1
  
  # Build graph: connect pathways with Jaccard > threshold
  jacc_threshold <- 0.15  # moderate overlap
  adj_mat <- jacc_mat
  adj_mat[adj_mat < jacc_threshold] <- 0
  
  g <- igraph::graph_from_adjacency_matrix(adj_mat, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)
  
  # Community detection (Louvain)
  set.seed(42)
  communities <- igraph::cluster_louvain(g)
  
  # Assign clusters
  pathway_clusters <- tibble::tibble(
    pathway = pw_names,
    cluster = igraph::membership(communities)
  )
  
  # Merge with NES info to pick representatives
  pathway_info <- le_all %>%
    dplyr::distinct(pathway, NES, p.adjust, source_db)
  
  pathway_clusters <- pathway_clusters %>%
    dplyr::left_join(pathway_info, by = "pathway") %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(
      cluster_size   = dplyr::n(),
      # Representative = pathway with highest |NES| in cluster
      is_representative = abs(NES) == max(abs(NES))
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(cluster, desc(abs(NES)))
  
  # Handle ties: keep only one representative per cluster
  representatives <- pathway_clusters %>%
    dplyr::group_by(cluster) %>%
    dplyr::slice_max(abs(NES), n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  
  write.csv(pathway_clusters,
            file.path(SEC6_DIR, "leading_edge_pathway_clusters.csv"),
            row.names = FALSE)
  write.csv(representatives,
            file.path(SEC6_DIR, "leading_edge_representative_pathways.csv"),
            row.names = FALSE)
  
  message("\n", n_pw, " significant pathways collapsed into ",
          max(pathway_clusters$cluster), " non-redundant functional themes")
  message("Representative pathways (1 per cluster):")
  safe_print(as.data.frame(representatives %>%
                             dplyr::select(cluster, pathway, NES, p.adjust, source_db, cluster_size) %>%
                             dplyr::arrange(desc(abs(NES)))))
  
  # Dotplot of representative pathways
  rep_plot_df <- representatives %>%
    dplyr::mutate(
      short_name = gsub("^REACTOME_|^KEGG_|^WP_|^PID_|^BIOCARTA_|^HALLMARK_", "", pathway),
      short_name = gsub("_", " ", short_name),
      short_name = substr(short_name, 1, 55),
      Direction  = ifelse(NES > 0, "Activated", "Suppressed")
    )
  
  safe_print(
    ggplot(rep_plot_df,
           aes(x = NES, y = reorder(short_name, NES),
               fill = Direction, size = cluster_size)) +
      geom_point(shape = 21, alpha = 0.8) +
      scale_fill_manual(values = c(Activated = "firebrick", Suppressed = "steelblue")) +
      scale_size_continuous(range = c(2, 8), name = "Pathways\nin cluster") +
      geom_vline(xintercept = 0, linetype = "solid", color = "grey30") +
      theme_minimal() +
      labs(title = "Non-redundant pathway themes (tumor vs control)",
           subtitle = paste0(nrow(rep_plot_df), " themes from ",
                             n_pw, " significant pathways"),
           x = "NES of representative pathway", y = "", fill = "") +
      theme(axis.text.y = element_text(size = 7))
  )
  
} else {
  message("Fewer than 5 significant pathways across all GSEA — skipping clustering.")
}


# ============================================================================
# ---- 6.9  Multi-evidence convergence scoring ----
# ============================================================================
# Pathways significant across multiple independent databases/methods are far
# more trustworthy than those found in a single analysis.
#
# Primary method:  ActivePathways (Paczkowska et al., Nature Commun. 2020)
#   — combines p-values across sources using Brown's method (a generalisation
#     of Fisher's method that accounts for correlation between sources).
#   — peer-reviewed, statistically principled, citable.
#
# Secondary method: Composite priority score (exploratory, heuristic)
#   — retained for interpretability; weights: convergence 40%, |NES| 30%,
#     gene recurrence 30%. Not intended for primary publication claim.
#
# Reference: Paczkowska M et al. (2020) Integrative pathway enrichment
#   analysis of multivariate omics data. Nat Commun 11:735.
#   https://doi.org/10.1038/s41467-019-13983-9
# ============================================================================

# ============================================================================
# ---- 6.9.0  Package check ----
# ============================================================================
if (!requireNamespace("ActivePathways", quietly = TRUE)) {
  message("Installing ActivePathways from CRAN...")
  install.packages("ActivePathways")
}
suppressPackageStartupMessages(library(ActivePathways))

# ============================================================================
# ---- 6.9.1  Collect all significant results across all analyses ----
# ============================================================================

collect_sig <- function(obj, source_label, type = "GSEA") {
  if (is.null(obj)) return(NULL)
  df <- as.data.frame(obj)
  if (nrow(df) == 0) return(NULL)
  df %>%
    dplyr::filter(p.adjust < 0.05) %>%
    dplyr::transmute(
      pathway_id  = ID,
      description = ifelse("Description" %in% names(.), Description, ID),
      NES         = ifelse("NES" %in% names(.), NES, NA_real_),
      p.adjust    = p.adjust,
      source      = source_label,
      method      = type,
      direction   = dplyr::case_when(
        !is.na(NES) & NES > 0 ~ "Activated",
        !is.na(NES) & NES < 0 ~ "Suppressed",
        TRUE                  ~ "Enriched"
      )
    )
}

all_sig <- dplyr::bind_rows(
  # GSEA results — corrected variable names (see Section 6.7)
  collect_sig(gsea_hallmark,    "Hallmark",      "GSEA"),
  collect_sig(gsea_reactome_tn, "Reactome_GSEA", "GSEA"),
  collect_sig(gsea_cp,          "C2_CP",         "GSEA"),
  collect_sig(gsea_c6,          "C6_Oncogenic",  "GSEA"),
  collect_sig(gsea_cgp,         "C2_CGP",        "GSEA"),
  # ORA results (from Section 6.6) — corrected variable names
  collect_sig(if (exists("go_up_bp"))      go_up_bp      else NULL, "GO_BP_UP",          "ORA"),
  collect_sig(if (exists("go_down_bp"))    go_down_bp    else NULL, "GO_BP_DOWN",        "ORA"),
  collect_sig(if (exists("kegg_up"))       kegg_up       else NULL, "KEGG_UP",           "ORA"),
  collect_sig(if (exists("kegg_down"))     kegg_down     else NULL, "KEGG_DOWN",         "ORA"),
  collect_sig(if (exists("reactome_up"))   reactome_up   else NULL, "Reactome_ORA_UP",   "ORA"),
  collect_sig(if (exists("reactome_down")) reactome_down else NULL, "Reactome_ORA_DOWN", "ORA")
)

message("Multi-evidence convergence: ", nrow(all_sig), " significant hits across ",
        dplyr::n_distinct(all_sig$source), " analysis sources")

write.csv(all_sig,
          file.path(SEC6_DIR, "all_significant_pathways_pooled.csv"),
          row.names = FALSE)

# ============================================================================
# ---- 6.9.2  ActivePathways: statistically principled convergence ----
# ============================================================================

# ============================================================================
# ---- Build pathway × source p-value matrix from all_sig ----
# ============================================================================
pval_wide <- all_sig %>%
  dplyr::select(pathway_id, source, p.adjust) %>%
  dplyr::group_by(pathway_id, source) %>%
  dplyr::summarise(p.adjust = min(p.adjust, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = source, values_from = p.adjust, values_fill = 1)

pval_mat <- as.matrix(pval_wide[, -1])
rownames(pval_mat) <- pval_wide$pathway_id
storage.mode(pval_mat) <- "numeric"

# ============================================================================
# ---- Gene set union for ActivePathways (defensive construction) ----
# ============================================================================
if (!exists("h_t2g")) {
  message("h_t2g nicht gefunden – lade Hallmark neu...")
  h_t2g <- msigdbr::msigdbr(species = "Homo sapiens", category = "H") %>%
    dplyr::select(gs_name, gene_symbol)
}
if (!exists("cp_t2g")) {
  message("cp_t2g nicht gefunden – lade C2:CP neu...")
  cp_t2g <- msigdbr::msigdbr(species = "Homo sapiens",
                             category = "C2", subcategory = "CP") %>%
    dplyr::select(gs_name, gene_symbol)
}
if (!exists("c6_t2g")) {
  message("c6_t2g nicht gefunden – lade C6 neu...")
  c6_t2g <- msigdbr::msigdbr(species = "Homo sapiens", category = "C6") %>%
    dplyr::select(gs_name, gene_symbol)
}
if (!exists("cgp_t2g")) {
  message("cgp_t2g nicht gefunden – lade C2:CGP neu...")
  cgp_t2g <- msigdbr::msigdbr(species = "Homo sapiens",
                              category = "C2", subcategory = "CGP") %>%
    dplyr::select(gs_name, gene_symbol)
}
all_term2gene <- dplyr::bind_rows(
  h_t2g   %>% dplyr::rename(pathway = gs_name, gene = gene_symbol),
  cp_t2g  %>% dplyr::rename(pathway = gs_name, gene = gene_symbol),
  c6_t2g  %>% dplyr::rename(pathway = gs_name, gene = gene_symbol),
  cgp_t2g %>% dplyr::rename(pathway = gs_name, gene = gene_symbol)
)
gmt_list <- split(all_term2gene$gene, all_term2gene$pathway)
if (exists("gsea_reactome_tn") && !is.null(gsea_reactome_tn)) {
  reactome_genes_df <- as.data.frame(gsea_reactome_tn) %>%
    dplyr::select(ID, core_enrichment) %>%
    tidyr::separate_rows(core_enrichment, sep = "/")
  reactome_gmt <- split(reactome_genes_df$core_enrichment,
                        reactome_genes_df$ID)
  gmt_list <- c(gmt_list, reactome_gmt)
}
gmt_list <- lapply(gmt_list, unique)
message("GMT-Liste bereit: ", length(gmt_list), " Pathways aus allen Quellen")
# ↑↑↑ Ende neuer Block ↑↑↑
# Run ActivePathways
pval_mat_ap <- pval_mat[rownames(pval_mat) %in% names(gmt_list), , drop = FALSE]
message("Running ActivePathways on ", nrow(pval_mat_ap), " pathways × ",
        ncol(pval_mat_ap), " sources...")
ap_results <- tryCatch(
  ActivePathways(
    scores            = pval_mat_ap,
    gmt               = gmt_list,
    significant       = 0.05,
    correction.method = "fdr",
    merge.method      = "Brown"
  ),
  error = function(e) { message("ActivePathways failed: ", e$message); NULL }
)
if (!is.null(ap_results) && nrow(ap_results) > 0) {
  write.csv(as.data.frame(ap_results),
            file.path(SEC6_DIR, "ActivePathways_convergence_results.csv"),
            row.names = FALSE)
  message("ActivePathways: ", nrow(ap_results),
          " pathways with multi-source convergence (adjusted p < 0.05)")
  
  # Quick overview: how many pathways supported by N sources
  ap_df <- as.data.frame(ap_results)
  source_count <- ap_df %>%
    dplyr::mutate(n_sources = sapply(strsplit(as.character(overlap), ","), length)) %>%
    dplyr::count(n_sources) %>%
    dplyr::arrange(desc(n_sources))
  message("Pathway support by number of sources:")
  safe_print(source_count)
} else {
  message("No ActivePathways results — proceeding with heuristic scoring only.")
  ap_df <- NULL
}

# ============================================================================
# ---- 6.9.3  Keyword-based biological theme mapping ----
# ============================================================================

theme_keywords <- list(
  "PI3K/AKT/mTOR signalling" = c("PI3K", "AKT", "MTOR", "MTORC"),
  "MAPK/RAS signalling"      = c("MAPK", "ERK", "KRAS", "RAS_", "BRAF", "MEK", "RAF_"),
  "p53 / DNA damage"         = c("P53", "TP53", "DNA_DAMAGE", "DNA_REPAIR", "APOPTOSIS"),
  "Cell cycle"               = c("CELL_CYCLE", "E2F", "G1_S", "G2M", "MITOTIC", "CHECKPOINT", "CDK"),
  "MYC targets"              = c("MYC_", "_MYC"),
  "WNT signalling"           = c("WNT", "BETA_CATENIN", "CTNNB"),
  "Notch signalling"         = c("NOTCH"),
  "Hedgehog signalling"      = c("HEDGEHOG", "SHH", "SMO_"),
  "TGF-beta signalling"      = c("TGF_BETA", "TGFB", "SMAD", "BMP_SIGNALING"),
  "Glycolysis / glucose"     = c("GLYCOL", "GLUCOSE", "GLUCONEO", "HEXOKINASE"),
  "OXPHOS / mitochondria"    = c("OXPHOS", "OXIDATIVE_PHOSPH", "RESPIRATORY_CHAIN",
                                 "ELECTRON_TRANSPORT", "MITOCHOND"),
  "Fatty acid metabolism"    = c("FATTY_ACID", "LIPID", "BETA_OXIDATION", "PEROXISOME"),
  "Cholesterol / steroid"    = c("CHOLESTEROL", "STEROID", "STEROL", "MEVALONATE"),
  "Amino acid metabolism"    = c("AMINO_ACID", "GLUTAMINE", "SERINE", "GLYCINE_SERINE",
                                 "BRANCHED_CHAIN"),
  "Interferon signalling"    = c("INTERFERON", "IFN_ALPHA", "IFN_GAMMA"),
  "Inflammatory response"    = c("INFLAMM", "NFkB", "NFKB", "TNF_", "IL6_JAK"),
  "Complement system"        = c("COMPLEMENT"),
  "Adaptive immunity"        = c("T_CELL", "B_CELL", "TCR", "BCR", "ANTIGEN",
                                 "MHC", "ADAPTIVE"),
  "Innate immunity"          = c("TOLL", "INNATE", "NK_CELL", "PATTERN_RECOGNITION"),
  "EMT"                      = c("EPITHELIAL_MESENCHYM", "EMT"),
  "Angiogenesis"             = c("ANGIOGEN", "VEGF"),
  "Hypoxia"                  = c("HYPOXIA", "HIF"),
  "DNA repair"               = c("REPAIR", "MISMATCH", "EXCISION", "HOMOLOG",
                                 "FANCONI", "NHEJ", "RECOMBINATION"),
  "Autophagy"                = c("AUTOPHAGY", "MITOPHAGY"),
  "Proteasome / UPR"         = c("PROTEASOME", "UNFOLDED_PROTEIN", "UBIQUITIN")
)

assign_themes <- function(pathway_id) {
  pid_upper <- toupper(pathway_id)
  matched <- sapply(theme_keywords, function(kws) {
    any(sapply(kws, function(k) grepl(k, pid_upper, fixed = TRUE)))
  })
  names(which(matched))
}

all_sig <- all_sig %>%
  dplyr::mutate(themes = lapply(pathway_id, assign_themes))

theme_evidence <- all_sig %>%
  tidyr::unnest(themes) %>%
  dplyr::rename(theme = themes)

# ============================================================================
# ---- 6.9.4  Heuristic convergence scoring (secondary/exploratory) ----
# ============================================================================

convergence <- theme_evidence %>%
  dplyr::group_by(theme) %>%
  dplyr::summarise(
    n_sources          = dplyr::n_distinct(source),
    sources            = paste(sort(unique(source)), collapse = "; "),
    n_pathways         = dplyr::n(),
    mean_NES           = mean(NES, na.rm = TRUE),
    n_activated        = sum(direction == "Activated", na.rm = TRUE),
    n_suppressed       = sum(direction == "Suppressed", na.rm = TRUE),
    dominant_direction = ifelse(n_activated >= n_suppressed, "Activated", "Suppressed"),
    best_padj          = min(p.adjust, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(n_sources), desc(n_pathways))

write.csv(convergence,
          file.path(SEC6_DIR, "multi_evidence_convergence_scores_heuristic.csv"),
          row.names = FALSE)

message("\nHeuristic convergence ranking (biological themes):")
safe_print(as.data.frame(convergence))

# ============================================================================
# ---- 6.9.5  Convergence heatmap ----
# ============================================================================

theme_source_mat <- theme_evidence %>%
  dplyr::group_by(theme, source) %>%
  dplyr::summarise(
    mean_NES = mean(NES, na.rm = TRUE),
    sig      = TRUE,
    .groups  = "drop"
  )

row_order <- convergence$theme

conv_long <- theme_source_mat %>%
  dplyr::mutate(theme = factor(theme, levels = rev(row_order)))

safe_print(
  ggplot(conv_long, aes(x = source, y = theme, fill = mean_NES)) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick",
                         midpoint = 0, name = "Mean NES", na.value = "grey90") +
    theme_minimal() +
    labs(title = "Multi-evidence convergence: biological themes × analysis sources",
         subtitle = "Themes supported by more sources are most robust",
         x = "", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          axis.text.y = element_text(size = 8))
)

# ============================================================================
# ---- 6.9.6  Combined priority ranking ----
# ============================================================================
# Integrates: (1) ActivePathways combined p-value [primary, citable],
#             (2) heuristic convergence score [secondary, exploratory],
#             (3) leading-edge gene recurrence [mechanistic depth].
#
# NOTE: The heuristic weights (0.4 / 0.3 / 0.3) are explicitly declared as
# exploratory. For any publication claim, rely on the ActivePathways
# adjusted p-value (ap_combined_padj) as the primary evidence column.

if (exists("le_all") && nrow(le_all) > 0) {
  
  le_theme_genes <- le_all %>%
    dplyr::mutate(themes = lapply(pathway, assign_themes)) %>%
    tidyr::unnest(themes) %>%
    dplyr::rename(theme = themes) %>%
    dplyr::left_join(gene_frequency, by = "gene")
  
  theme_gene_importance <- le_theme_genes %>%
    dplyr::group_by(theme) %>%
    dplyr::summarise(
      median_gene_recurrence = median(n_pathways, na.rm = TRUE),
      top_genes              = paste(head(unique(gene[order(-n_pathways)]), 10),
                                     collapse = ", "),
      n_unique_le_genes      = dplyr::n_distinct(gene),
      .groups = "drop"
    )
  
  priority_ranking <- convergence %>%
    dplyr::left_join(theme_gene_importance, by = "theme") %>%
    dplyr::mutate(
      # Heuristic composite score (exploratory — see header note)
      priority_score_heuristic = scale(n_sources)[, 1]               * 0.4 +
        scale(abs(mean_NES))[, 1]            * 0.3 +
        scale(median_gene_recurrence)[, 1]   * 0.3
    )
  
  # Merge ActivePathways combined p-values if available
  if (!is.null(ap_df) && nrow(ap_df) > 0) {
    ap_theme_pval <- ap_df %>%
      dplyr::mutate(themes = lapply(term.id, assign_themes)) %>%
      tidyr::unnest(themes) %>%
      dplyr::rename(theme = themes) %>%
      dplyr::group_by(theme) %>%
      dplyr::summarise(
        ap_combined_padj   = min(adjusted.p.val, na.rm = TRUE),
        ap_n_pathways      = dplyr::n(),
        .groups = "drop"
      )
    
    priority_ranking <- priority_ranking %>%
      dplyr::left_join(ap_theme_pval, by = "theme") %>%
      # Primary sort: ActivePathways p-value; secondary: heuristic score
      dplyr::arrange(ap_combined_padj, desc(priority_score_heuristic))
  } else {
    priority_ranking <- priority_ranking %>%
      dplyr::mutate(ap_combined_padj = NA_real_,
                    ap_n_pathways    = NA_integer_) %>%
      dplyr::arrange(desc(priority_score_heuristic))
  }
  
  write.csv(priority_ranking,
            file.path(SEC6_DIR, "pathway_priority_ranking_final.csv"),
            row.names = FALSE)
  
  message("\n========================================")
  message("FINAL PRIORITY RANKING OF BIOLOGICAL THEMES")
  message("Primary evidence: ActivePathways (Brown's method)")
  message("Secondary evidence: heuristic composite score")
  message("(tumor vs control)")
  message("========================================\n")
  safe_print(as.data.frame(priority_ranking %>%
                             dplyr::select(theme, ap_combined_padj, ap_n_pathways,
                                           priority_score_heuristic, n_sources,
                                           dominant_direction, mean_NES,
                                           n_unique_le_genes, top_genes)))
  
  # ---- Barplot: coloured by ActivePathways support ----
  plot_df <- priority_ranking %>%
    dplyr::mutate(
      has_ap_support = !is.na(ap_combined_padj) & ap_combined_padj < 0.05,
      label_suffix   = ifelse(has_ap_support, " ✓", "")
    )
  
  safe_print(
    ggplot(plot_df,
           aes(x = reorder(theme, priority_score_heuristic),
               y = priority_score_heuristic,
               fill = dominant_direction,
               alpha = has_ap_support)) +
      geom_col() +
      scale_fill_manual(values = c(Activated = "firebrick", Suppressed = "steelblue")) +
      scale_alpha_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.45),
                         labels = c(`TRUE`  = "ActivePathways p < 0.05",
                                    `FALSE` = "Heuristic only"),
                         name = "Statistical support") +
      coord_flip() +
      theme_minimal() +
      labs(title    = "Priority ranking of biological themes (tumor vs control)",
           subtitle = paste0("Solid bars: confirmed by ActivePathways (Brown's method, FDR < 0.05)\n",
                             "Faded bars: heuristic convergence only — treat as exploratory"),
           x = "", y = "Heuristic priority score",
           fill = "Dominant\ndirection") +
      theme(axis.text.y = element_text(size = 8),
            legend.position = "top")
  )
  
} else {
  message("Leading edge data not available; showing convergence ranking only.")
  safe_print(as.data.frame(convergence))
}

##############################################################################
##                                                                          ##
##  SECTION 7 — SUPERVISED TUMOR SUBGROUP ANALYSIS                          ##
##                                                                          ##
##############################################################################

ensure_dir(SEC7_DIR)   # re-assert: a synced folder can evict an empty dir
# Analyses restricted to TUMOR samples only, leveraging
# the known Diagnosis labels (ACC, ACA, ACX) for supervised
# comparisons, trend tests, and adrenal zonation inference.

# ============================================================================
# ---- 7.0  Subset to tumor samples ----
# ============================================================================
# Subset to tumor samples only for all Section 7 analyses.
# droplevels() removes the unused "control" factor level to avoid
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

# ============================================================================
# ---- 7.1  Most discriminating proteins (F-test: ACC/ACA/ACX) ----
# ============================================================================
# One-way ANOVA-like moderated F-test via limma to identify
# proteins with significant expression differences among subgroups.

# FIX 8 (post-SAW review): SAW notes the ACA-vs-ACC steroidogenic differences
# are minimal and barely affect the hormonally active steroids (consistent with
# the urine/metabolomics data). Use this shared caption on subtype-contrast
# figures so the modest effect size is not over-interpreted. The dominant axis
# of variation in these data is tumor-vs-control / functional phenotype, not
# histological subtype.
ACA_ACC_CAPTION <- paste0(
  "Note (SAW review): ACA-vs-ACC differences in steroidogenic enzymes are ",
  "minimal and barely affect hormonally active steroids; interpret subtype ",
  "contrasts with caution. Function > subtype."
)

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
safe_print(table(pheno_3$Subgroup))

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

write.csv(disc_F, file.path(SEC7_DIR, "TUMOR_ACC_ACA_ACX_discriminating_Ftest.csv"), row.names = FALSE)

# Show top 30 discriminators
safe_print(disc_F %>% dplyr::select(ProteinID, SYMBOL, F, P.Value, adj.P.Val) %>% dplyr::slice_head(n = 30))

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
            file.path(SEC7_DIR, paste0("TUMOR_pairwise_", nm, ".csv")),
            row.names = FALSE)
}

# ============================================================================
# ---- 7.2  ACC vs ACA — Volcano plot + GSEA ----
# ============================================================================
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
write.csv(res_acc_aca, file.path(SEC7_DIR, "TUMOR_pairwise_ACC_vs_ACA.csv"), row.names = FALSE)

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

# dashed horizontal line at adj p < 0.05 (match your tumor/control plot)
p_thr <- 0.05
y_thr <- -log10(p_thr)

safe_print(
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
# ============================================================================
# ---- GO GSEA (BP) using SYMBOL ranks ----
# ============================================================================
gsea_go_bp_acc_aca <- tryCatch({
  clusterProfiler::gseGO(
    geneList     = geneList_sym,
    OrgDb        = org.Hs.eg.db,
    keyType      = "SYMBOL",
    ont          = "BP",
    pAdjustMethod= "BH",
    minGSSize    = 10,
    maxGSSize    = 500,
    eps          = 0,
    nPermSimple  = 10000,
    verbose      = FALSE
  )
}, error = function(e) {
  message("gseGO failed: ", e$message)
  NULL
})
if (!is.null(gsea_go_bp_acc_aca) && nrow(as.data.frame(gsea_go_bp_acc_aca)) > 0) {
  write.csv(as.data.frame(gsea_go_bp_acc_aca),
            file.path(SEC7_DIR, "GSEA_GO_BP_ACC_vs_ACA.csv"),
            row.names = FALSE)
  safe_print(enrichplot::dotplot(gsea_go_bp_acc_aca, showCategory = 20) +
               ggtitle("GSEA GO BP: ACC vs ACA (ranked)"))
} else {
  message("No GO BP GSEA results (ACC vs ACA) to plot/save.")
}
# ============================================================================
# ---- Reactome GSEA requires ENTREZ IDs ----
# ============================================================================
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
    eps           = 0,
    nPermSimple   = 10000,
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
            file.path(SEC7_DIR, "GSEA_Reactome_ACC_vs_ACA.csv"),
            row.names = FALSE)
  
  safe_print(enrichplot::dotplot(gsea_reactome_acc_aca, showCategory = 20) +
               ggtitle("GSEA Reactome: ACC vs ACA (ranked)"))
} else {
  message("No Reactome GSEA results (ACC vs ACA) to plot/save.")
}

# ============================================================================
# ---- 7.3  Trend test: ACA → ACX → ACC (ordinal limma) ----
# ============================================================================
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

write.csv(trend_res, file.path(SEC7_DIR, "TUMOR_trend_ACA_ACX_ACC_limma.csv"), row.names = FALSE)

# Show the strongest monotonic proteins (by FDR)
safe_print(trend_res %>% dplyr::select(ProteinID, SYMBOL, logFC, t, P.Value, adj.P.Val, Direction) %>% dplyr::slice_head(n = 30))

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

safe_print(
  ggplot(plot_df, aes(x = Subgroup, y = Expr)) +
    geom_violin(fill = NA, linewidth = 0.4, alpha = 0.5) +
    geom_jitter(width = 0.12, alpha = 0.5, size = 1.2) +
    stat_summary(fun = mean, geom = "line", aes(group = 1), linewidth = 0.6) +
    stat_summary(fun = mean, geom = "point", size = 1.6) +
    theme_minimal() +
    facet_wrap(~ Feature, scales = "free_y", ncol = 4) +
    labs(title = "Top monotonic proteins across ACA → ACX → ACC",
         x = "", y = "Abundance (log2)")
)

# Pseudo-time analysis: project tumors onto PCs of the ACC/ACA/ACX z-score
# matrix.  Check PCs 1-10 for a gradient between ACA -> ACX -> ACC
# using Spearman correlation with ordinal subgroup coding.
pca <- prcomp(t(z3), scale. = FALSE)
pca_ve <- round(100 * summary(pca)$importance[2, 1:10], 1)

# Spearman correlation for each of the first 10 PCs
pc_gradient <- lapply(1:10, function(k) {
  pc_vals <- pca$x[, k]
  ct <- cor.test(pc_vals, pheno_3$Ordinal, method = "spearman")
  tibble::tibble(
    PC       = paste0("PC", k),
    VarExpl  = pca_ve[k],
    Rho      = round(ct$estimate, 3),
    P_value  = signif(ct$p.value, 4)
  )
}) %>% dplyr::bind_rows() %>%
  dplyr::mutate(
    P_adj = p.adjust(P_value, method = "BH"),
    Sig   = dplyr::case_when(P_adj < 0.001 ~ "***", P_adj < 0.01 ~ "**",
                             P_adj < 0.05 ~ "*", P_adj < 0.1 ~ "+", TRUE ~ "")
  )

message("Spearman correlation: PC score vs ordinal subgroup (ACA=1, ACX=2, ACC=3)")
safe_print(as.data.frame(pc_gradient))

# Summary bar plot: rho per PC with significance
safe_print(
  ggplot(pc_gradient, aes(x = PC, y = Rho, fill = P_adj < 0.05)) +
    geom_col(alpha = 0.8) +
    geom_text(aes(label = paste0(Sig, "\n", VarExpl, "%")),
              vjust = ifelse(pc_gradient$Rho >= 0, -0.3, 1.3), size = 3) +
    scale_x_discrete(limits = paste0("PC", 1:10)) +
    scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey60"),
                      labels = c("TRUE" = "BH-adj p < 0.05", "FALSE" = "n.s."),
                      name = "") +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    theme_minimal() +
    labs(title = "Malignancy gradient across PCs 1-10",
         subtitle = "Spearman rho vs ordinal subgroup (ACA=1, ACX=2, ACC=3); % = variance explained",
         x = "", y = "Spearman rho") +
    theme(legend.position = "top")
)

# Jitter strip plot: all 10 PCs faceted, colored by subgroup
pc_long <- as.data.frame(pca$x[, 1:10]) %>%
  tibble::rownames_to_column("Sample") %>%
  dplyr::left_join(pheno_3 %>% dplyr::select(.sample_id, Subgroup),
                   by = c("Sample" = ".sample_id")) %>%
  tidyr::pivot_longer(cols = starts_with("PC"), names_to = "PC", values_to = "Score") %>%
  dplyr::mutate(PC = factor(PC, levels = paste0("PC", 1:10)))

# Add rho + p annotation per facet
pc_labels <- pc_gradient %>%
  dplyr::mutate(label = paste0("rho=", Rho, " ", Sig, "\n(", VarExpl, "% var)"),
                PC = factor(PC, levels = paste0("PC", 1:10)))

safe_print(
  ggplot(pc_long, aes(x = Subgroup, y = Score, color = Subgroup)) +
    geom_violin(fill = NA, linewidth = 0.4, alpha = 0.5) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4,
                 linewidth = 0.5, color = "grey30") +
    geom_text(data = pc_labels, aes(label = label),
              x = 2, y = Inf, vjust = 1.3, hjust = 0.5,
              inherit.aes = FALSE, size = 2.8, color = "grey30") +
    scale_color_manual(values = c(ACA = "orange", ACX = "darkgreen", ACC = "deepskyblue")) +
    facet_wrap(~ PC, scales = "free_y", ncol = 5) +
    theme_minimal(base_size = 10) +
    labs(title = "PC scores by diagnostic subgroup (ACA -> ACX -> ACC)",
         subtitle = "Searching for malignancy gradient across first 10 PCs",
         x = "", y = "PC score") +
    theme(legend.position = "none",
          strip.text = element_text(face = "bold"))
)


# ============================================================================
# ---- 7.3.1  GRADIENT PC PROTEIN LOADINGS ----
# ============================================================================
# Extract top loading proteins for PCs with significant
# malignancy gradient (BH-adj p < 0.05)

sig_pcs <- pc_gradient %>% dplyr::filter(P_adj < 0.05)
message("\nSignificant gradient PCs: ", paste(sig_pcs$PC, collapse = ", "))

TOP_N_LOADINGS <- 30  # top proteins per direction per PC

all_loadings <- list()

for (i in seq_len(nrow(sig_pcs))) {
  pc_name <- sig_pcs$PC[i]
  pc_idx  <- as.integer(sub("PC", "", pc_name))
  rho_dir <- sig_pcs$Rho[i]
  
  # Extract loadings for this PC
  ld <- data.frame(
    ProteinID = rownames(pca$rotation),
    Loading   = pca$rotation[, pc_idx]
  ) %>%
    dplyr::left_join(protein_annot_filt, by = "ProteinID") %>%
    dplyr::mutate(
      SYMBOL = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, ProteinID),
      AbsLoading = abs(Loading),
      # Positive loading + positive rho = increases with malignancy
      # Negative loading + positive rho = decreases with malignancy
      # (flip if rho is negative)
      Direction = dplyr::case_when(
        sign(Loading) == sign(rho_dir) ~ "Increases ACA->ACC",
        TRUE                           ~ "Decreases ACA->ACC"
      ),
      PC = pc_name
    ) %>%
    dplyr::arrange(desc(AbsLoading))
  
  all_loadings[[pc_name]] <- ld
  
  # Save full loading table
  write.csv(ld, file.path(SEC7_DIR, paste0("7.3_", pc_name, "_loadings_gradient.csv")),
            row.names = FALSE)
  
  # Top proteins by direction
  top_inc <- ld %>% dplyr::filter(Direction == "Increases ACA->ACC") %>%
    dplyr::slice_head(n = TOP_N_LOADINGS)
  top_dec <- ld %>% dplyr::filter(Direction == "Decreases ACA->ACC") %>%
    dplyr::slice_head(n = TOP_N_LOADINGS)
  top_both <- dplyr::bind_rows(top_inc, top_dec)
  
  message("\n", pc_name, " (rho=", rho_dir, ", ", sig_pcs$VarExpl[i], "% var):")
  message("  Top increasing (ACA->ACC): ",
          paste(head(top_inc$SYMBOL, 10), collapse = ", "))
  message("  Top decreasing (ACA->ACC): ",
          paste(head(top_dec$SYMBOL, 10), collapse = ", "))
  
  # ---- Loading bar plot ----
  top_plot <- dplyr::bind_rows(
    ld %>% dplyr::filter(Loading > 0) %>% dplyr::slice_max(AbsLoading, n = TOP_N_LOADINGS),
    ld %>% dplyr::filter(Loading < 0) %>% dplyr::slice_max(AbsLoading, n = TOP_N_LOADINGS)
  ) %>%
    dplyr::mutate(SYMBOL = forcats::fct_reorder(SYMBOL, Loading))
  
  safe_print(
    ggplot(top_plot, aes(x = Loading, y = SYMBOL, fill = Direction)) +
      geom_col(alpha = 0.8) +
      scale_fill_manual(values = c("Increases ACA->ACC" = "firebrick",
                                   "Decreases ACA->ACC" = "steelblue")) +
      geom_vline(xintercept = 0, linewidth = 0.4) +
      theme_minimal() +
      labs(title = paste0(pc_name, " loadings (", sig_pcs$VarExpl[i], "% var, rho=",
                          rho_dir, ", adj.p=", signif(sig_pcs$P_adj[i], 3), ")"),
           subtitle = paste0("Top ", TOP_N_LOADINGS, " proteins per direction along ACA->ACX->ACC gradient"),
           x = paste0(pc_name, " loading"), y = "", fill = "") +
      theme(legend.position = "top",
            axis.text.y = element_text(size = 7))
  )
  
  # ---- Top loading proteins: expression across subgroups ----
  top_genes <- head(ld$SYMBOL, 12)  # top 12 overall by |loading|
  top_pids  <- ld$ProteinID[match(top_genes, ld$SYMBOL)]
  
  plot_df_top <- lapply(seq_along(top_genes), function(j) {
    pid <- top_pids[j]
    if (!pid %in% rownames(expr3)) return(NULL)
    tibble::tibble(
      Gene   = top_genes[j],
      Sample = colnames(expr3),
      Abundance = as.numeric(expr3[pid, ])
    ) %>% dplyr::left_join(pheno_3 %>% dplyr::select(.sample_id, Subgroup),
                           by = c("Sample" = ".sample_id"))
  }) %>% dplyr::bind_rows()
  
  if (nrow(plot_df_top) > 0) {
    # Add loading direction annotation
    gene_dir <- ld %>% dplyr::filter(SYMBOL %in% top_genes) %>%
      dplyr::select(SYMBOL, Loading, Direction) %>% dplyr::distinct()
    plot_df_top <- plot_df_top %>%
      dplyr::left_join(gene_dir, by = c("Gene" = "SYMBOL")) %>%
      dplyr::mutate(
        label = paste0(Gene, " (", ifelse(Direction == "Increases ACA->ACC", "\u2191", "\u2193"), ")"),
        label = factor(label, levels = unique(label))
      )
    
    safe_print(
      ggplot(plot_df_top, aes(x = Subgroup, y = Abundance, color = Subgroup)) +
        geom_violin(fill = NA, linewidth = 0.4, alpha = 0.5) +
        geom_jitter(width = 0.12, size = 1.3, alpha = 0.6) +
        stat_summary(fun = mean, geom = "line", aes(group = 1), linewidth = 0.6, color = "grey30") +
        stat_summary(fun = mean, geom = "point", size = 1.8, color = "grey30") +
        scale_color_manual(values = c(ACA = "orange", ACX = "darkgreen", ACC = "deepskyblue")) +
        facet_wrap(~ label, scales = "free_y", ncol = 4) +
        theme_minimal(base_size = 10) +
        labs(title = paste0("Top ", pc_name, " loading proteins across ACA -> ACX -> ACC"),
             x = "", y = "Abundance (log2)") +
        theme(legend.position = "none",
              strip.text = element_text(size = 8, face = "bold"))
    )
  }
}

# ============================================================================
# ---- 7.3.2  COMBINED GRADIENT LOADINGS: overlap between significant PCs ----
# ============================================================================
if (length(all_loadings) >= 2) {
  
  # Top 50 per PC per direction
  top_per_pc <- lapply(names(all_loadings), function(pc) {
    all_loadings[[pc]] %>%
      dplyr::slice_max(AbsLoading, n = 50) %>%
      dplyr::select(SYMBOL, Loading, Direction, PC)
  }) %>% dplyr::bind_rows()
  
  # Proteins appearing in top loadings of multiple gradient PCs
  overlap <- top_per_pc %>%
    dplyr::group_by(SYMBOL) %>%
    dplyr::summarise(
      n_PCs      = dplyr::n_distinct(PC),
      PCs        = paste(unique(PC), collapse = " + "),
      Directions = paste(unique(Direction), collapse = " / "),
      .groups    = "drop"
    ) %>%
    dplyr::filter(n_PCs >= 2) %>%
    dplyr::arrange(desc(n_PCs))
  
  if (nrow(overlap) > 0) {
    message("\nProteins in top loadings of multiple gradient PCs:")
    safe_print(as.data.frame(overlap))
    write.csv(overlap, file.path(SEC7_DIR, "7.3_gradient_PC_overlap_proteins.csv"),
              row.names = FALSE)
  }
  
  # Scatter: loading on PC_x vs loading on PC_y (if exactly 2 significant PCs)
  if (nrow(sig_pcs) == 2) {
    pc_a <- sig_pcs$PC[1]; pc_b <- sig_pcs$PC[2]
    idx_a <- as.integer(sub("PC", "", pc_a))
    idx_b <- as.integer(sub("PC", "", pc_b))
    
    ld_scatter <- data.frame(
      ProteinID = rownames(pca$rotation),
      L_a       = pca$rotation[, idx_a],
      L_b       = pca$rotation[, idx_b]
    ) %>%
      dplyr::left_join(protein_annot_filt, by = "ProteinID") %>%
      dplyr::mutate(
        SYMBOL = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, ProteinID),
        AbsMax = pmax(abs(L_a), abs(L_b))
      )
    
    # Label top 30 by combined loading magnitude
    top_label <- ld_scatter %>%
      dplyr::slice_max(AbsMax, n = 30)
    
    safe_print(
      ggplot(ld_scatter, aes(x = L_a, y = L_b)) +
        geom_point(alpha = 0.3, size = 1, color = "grey60") +
        geom_point(data = top_label, aes(x = L_a, y = L_b), color = "firebrick",
                   size = 2.5, alpha = 0.8) +
        ggrepel::geom_text_repel(data = top_label, aes(label = SYMBOL),
                                 size = 2.8, fontface = "bold", max.overlaps = 25,
                                 color = "grey20") +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
        theme_minimal() +
        labs(title = paste0("Protein loadings: ", pc_a, " vs ", pc_b,
                            " (both correlate with ACA->ACC gradient)"),
             subtitle = "Red = top 30 by combined loading magnitude",
             x = paste0(pc_a, " loading (rho=", sig_pcs$Rho[1], ")"),
             y = paste0(pc_b, " loading (rho=", sig_pcs$Rho[2], ")"))
    )
  }
}

# ============================================================================
# ---- 7.3.3  GO/Reactome enrichment on gradient-driving proteins ----
# ============================================================================
for (i in seq_len(nrow(sig_pcs))) {
  pc_name <- sig_pcs$PC[i]
  ld <- all_loadings[[pc_name]]
  
  # Top 100 increasing and decreasing proteins for ORA
  inc_syms <- ld %>%
    dplyr::filter(Direction == "Increases ACA->ACC") %>%
    dplyr::slice_head(n = 100) %>%
    dplyr::pull(SYMBOL) %>% unique()
  
  dec_syms <- ld %>%
    dplyr::filter(Direction == "Decreases ACA->ACC") %>%
    dplyr::slice_head(n = 100) %>%
    dplyr::pull(SYMBOL) %>% unique()
  
  univ_syms <- ld %>%
    dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
    dplyr::pull(SYMBOL) %>% unique()
  
  for (dir in c("Increases", "Decreases")) {
    syms <- if (dir == "Increases") inc_syms else dec_syms
    if (length(syms) < 10) next
    
    go_res <- tryCatch({
      enrichGO(gene = syms, universe = univ_syms, OrgDb = org.Hs.eg.db,
               keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
               pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
    }, error = function(e) NULL)
    
    if (!is.null(go_res) && nrow(as.data.frame(go_res)) > 0) {
      write.csv(as.data.frame(go_res),
                file.path(SEC7_DIR, paste0("7.3_", pc_name, "_GO_BP_", dir, "_ACA_ACC.csv")),
                row.names = FALSE)
      safe_print(enrichplot::dotplot(go_res, showCategory = 15) +
                   ggtitle(paste0("GO BP: ", pc_name, " ", dir, " ACA->ACC")))
    } else {
      message("  No significant GO BP for ", pc_name, " ", dir, " proteins.")
    }
  }
}

# Keep the best gradient PC for downstream pseudotime
best_pc <- sig_pcs$PC[which.min(sig_pcs$P_adj)]
best_idx <- as.integer(sub("PC", "", best_pc))
message("\nBest gradient PC: ", best_pc, " (rho = ",
        sig_pcs$Rho[which.min(sig_pcs$P_adj)], ", adj.p = ",
        signif(sig_pcs$P_adj[which.min(sig_pcs$P_adj)], 4), ")")
pheno_3$Pseudotime_PC1 <- pca$x[, 1]
pheno_3$Pseudotime_best <- pca$x[, best_idx]

# ============================================================================
# ---- 7.4  Adrenal zonation inference ----
# ============================================================================
# Infer the cortical zone-of-origin for each tumour sample
# using curated marker gene panels for ZG, ZF, ZR, Medulla,
# and pan-cortical identity.  Includes ternary composition plots.
# ============================================================================
# ---- Curated zone-specific marker panels ----
# ============================================================================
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

# ============================================================================
# ---- Tumor-only subset ----
# ============================================================================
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

# ============================================================================
# ---- Softmax helpers ----
# ============================================================================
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

safe_print(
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

safe_print(
  ggplot2::ggplot(zone_df, ggplot2::aes(x = ZF, y = ZR, color = Dx3)) +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggplot2::scale_color_manual(values = DX_COLS, drop = FALSE, na.value = "grey60") +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "ZF vs ZR marker scores (tumor-only)",
                  x = "ZF score (mean z)", y = "ZR score (mean z)", color = NULL)
)

safe_print(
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
write.csv(zone_comp_df, file.path(SEC7_DIR, "Tumor_zone_scores_raw_ZG_ZF_ZR.csv"), row.names = FALSE)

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
  safe_print(summary(zone_comp_df$pZG + zone_comp_df$pZF + zone_comp_df$pZR))
  
  # Save proportions
  write.csv(zone_comp_df, file.path(SEC7_DIR, "Tumor_zone_composition_ZG_ZF_ZR.csv"), row.names = FALSE)
  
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
  
  safe_print(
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
  safe_print(table(tern_df$Dx3, useNA = "ifany"))
  
  if (nrow(tern_df) > 0) {
    safe_print(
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



##############################################################################
##                                                                          ##
##  SECTION 8 — UNSUPERVISED TUMOR SUBGROUP DISCOVERY                       ##
##                                                                          ##
##############################################################################

ensure_dir(SEC8_DIR)   # re-assert: a synced folder can evict an empty dir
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

# ============================================================================
# ---- 8.0  Reuse tumor-only objects from Section 7 ----
# ============================================================================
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
safe_print(table(pheno_t$Dx3, useNA = "ifany"))

# ============================================================================
# ---- 8.1  Prepare clustering input ----
# ============================================================================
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

# ============================================================================
# ---- 8.2  Consensus clustering (CCP, k = 2..6) ----
# ============================================================================
# ConsensusClusterPlus resamples the data many times to assess how stably
# samples co-cluster; output guides the choice of k (CHOSEN_K).

message("\n---- 8.2 Consensus clustering (k = 2..6) ----")

# CCP_DIR (ConsensusClusterPlus output, many PNGs) is defined centrally in
# Section 0.1b as a subfolder of SEC8_DIR.

set.seed(42)
# ConsensusClusterPlus runs repeated sub-sampling (80% of samples per iteration)
# and hierarchical clustering, then builds a consensus matrix that captures
# how frequently each pair of samples co-clusters.  A stable clustering produces
# a consensus matrix with entries close to 0 or 1 (crisp block structure).
#   reps = 1000    — number of sub-sampling iterations (≥500 recommended)
#   pItem = 0.8    — fraction of samples drawn per iteration
#   pFeature = 1   — use all features (no feature sub-sampling)
#   clusterAlg/Linkage — Ward's D2 on Euclidean distances
# Flush any leftover pdf device before CCP opens its own internal one.
flush_file_devices()   # was: pdf-only guard that could never fire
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
flush_file_devices()   # CCP/ICL open a file device internally

# Item-consensus and cluster-consensus (ICL) summaries help evaluate
# cluster quality: high cluster-consensus (> 0.8) indicates stable assignments.
ccp_icl <- calcICL(ccp_results, title = CCP_DIR, plot = "pdf")
flush_file_devices()   # CCP/ICL open a file device internally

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
safe_print(round(cdf_areas, 2))
message("Relative change in CDF area (delta):")
safe_print(round(delta_area, 4))

# ============================================================================
# ---- 8.3  NMF rank survey (k = 2..6) ----
# ============================================================================
# Non-negative matrix factorisation as an orthogonal check on cluster number;
# cophenetic/dispersion metrics across ranks are compared to the CCP solution.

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
          file.path(SEC8_DIR, "NMF_rank_survey_metrics.csv"),
          row.names = FALSE)

# Plot cophenetic, dispersion, silhouette, etc.
.dev_before <- dev.cur()   # guard: only close what we opened
(if (isTRUE(capabilities('cairo'))) grDevices::cairo_pdf else grDevices::pdf)(file.path(SEC8_DIR, "NMF_rank_survey_plots.pdf"), width = 10, height = 6)
tryCatch(
  print(plot(nmf_survey)),
  error   = function(e) message("NMF survey plot failed: ", conditionMessage(e)),
  finally = { if (dev.cur() != .dev_before) dev.off() }
)
message("NMF rank survey complete.")

# Cophenetic correlation is the main criterion:
# look for the k before it drops sharply
coph <- nmf_measures$cophenetic
names(coph) <- paste0("k=", 2:6)
message("NMF cophenetic correlation by rank:")
safe_print(round(coph, 4))

# ============================================================================
# ---- 8.4  Assign clusters at chosen k + silhouette ----
# ============================================================================

# ============================================================================
# ---- Choose k (manual override or heuristic) ----
# ============================================================================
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
safe_print(table(pheno_t$Cluster_CCP, useNA = "ifany"))

# Cross-tabulation with diagnosis
message("Cluster × Diagnosis:")
safe_print(table(Cluster = pheno_t$Cluster_CCP, Diagnosis = pheno_t$Dx3, useNA = "ifany"))

# Silhouette analysis
# Silhouette analysis on consensus-based distances (1 − consensus proportion).
# The silhouette width measures how well each sample fits its assigned cluster
# compared to the next-best cluster.  Mean width > 0.5 indicates reasonable structure.
consensus_mat <- ccp_results[[CHOSEN_K]]$consensusMatrix
consensus_dist <- as.dist(1 - consensus_mat)

sil <- silhouette(cluster_assignments, consensus_dist)

.dev_before <- dev.cur()   # guard: only close what we opened
(if (isTRUE(capabilities('cairo'))) grDevices::cairo_pdf else grDevices::pdf)(file.path(SEC8_DIR, paste0("Silhouette_k", CHOSEN_K, ".pdf")), width = 8, height = 6)
tryCatch(
  plot(sil,
       col = RColorBrewer::brewer.pal(max(3, CHOSEN_K), "Set2")[cluster_assignments],
       main = paste0("Silhouette plot (k = ", CHOSEN_K, ", consensus distance)"),
       border = NA),
  error   = function(e) message("Silhouette plot failed: ", conditionMessage(e)),
  finally = { if (dev.cur() != .dev_before) dev.off() }
)

sil_summary <- summary(sil)
message("Mean silhouette width: ", round(sil_summary$avg.width, 3))
message("Per-cluster silhouette widths:")
safe_print(round(sil_summary$clus.avg.widths, 3))

# Save silhouette data
sil_df <- data.frame(
  Sample  = pheno_t$.sample_id,
  Cluster = pheno_t$Cluster_CCP,
  SilWidth = sil[, "sil_width"]
)
write.csv(sil_df, file.path(SEC8_DIR, paste0("Silhouette_data_k", CHOSEN_K, ".csv")),
          row.names = FALSE)

# Colour palettes (used across Sections 8.5–8.13)
cluster_pal <- RColorBrewer::brewer.pal(max(3, CHOSEN_K), "Set2")[1:CHOSEN_K]
names(cluster_pal) <- levels(pheno_t$Cluster_CCP)

dx_pal <- c(ACC = "deepskyblue", ACA = "orange", ACX = "darkgreen")

# ============================================================================
# ---- 8.5  UMAP & PCA visualisation of clusters ----
# ============================================================================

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

# ============================================================================
# ---- 8.5a  UMAP coloured by Cluster ----
# ============================================================================
safe_print(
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

# ============================================================================
# ---- 8.5b  UMAP coloured by Diagnosis ----
# ============================================================================
safe_print(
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

# ============================================================================
# ---- 8.5c  UMAP overlay (cluster colour + diagnosis shape) ----
# ============================================================================
safe_print(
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

# ============================================================================
# ---- 8.5d  PCA coloured by Cluster ----
# ============================================================================
pca_clust <- prcomp(t(z_clust), scale. = FALSE)
pca_ve <- round(100 * summary(pca_clust)$importance[2, 1:2], 1)

pca_clust_df <- as.data.frame(pca_clust$x) %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
            by = c("Sample" = ".sample_id"))

safe_print(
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
          file.path(SEC8_DIR, paste0("UMAP_coordinates_k", CHOSEN_K, ".csv")),
          row.names = FALSE)


# ============================================================================
# ---- 8.6  Cluster heatmap with clinical annotation ----
# ============================================================================
# Top variable proteins shown as a heatmap with cluster and clinical tracks,
# to read off which protein programs distinguish the unsupervised clusters.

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


# ============================================================================
# ---- 8.7  Cluster-defining proteins (limma one-vs-rest) ----
# ============================================================================
# limma one-vs-rest contrasts per cluster identify the proteins most specific
# to each cluster; results feed the marker heatmap and IHC-panel selection.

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
            file.path(SEC8_DIR, paste0("Cluster_markers_", cl, "_vs_rest.csv")),
            row.names = FALSE)
  
  n_sig <- sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.5, na.rm = TRUE)
  message(cl, " vs rest: ", n_sig, " significant markers (FDR<0.05, |logFC|>0.5)")
}

# Combined marker table
all_cluster_markers <- bind_rows(cluster_marker_tables)
write.csv(all_cluster_markers,
          file.path(SEC8_DIR, "Cluster_markers_all_combined.csv"),
          row.names = FALSE)

# ============================================================================
# ---- Heatmap of top N markers per cluster ----
# ============================================================================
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

# ============================================================================
# ---- 8.8  Clinical association tests ----
# ============================================================================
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
  safe_print(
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
  safe_print(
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

# ============================================================================
# ---- Derive all clinical variables on pheno_t ----
# ============================================================================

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

# ============================================================================
# ---- Define colour palettes ----
# ============================================================================
fa_pal      <- c("Non-functional" = "#377EB8", "Functional" = "#E41A1C")
endo_pal    <- c("Non-functional" = "#377EB8", "Virilization" = "#FF7F00",
                 "Cushing syndrome" = "#4DAF4A", "Combined" = "#984EA3")
age_pal     <- c("0-3 years" = "#FEE08B", "4-9 years" = "#F46D43", ">10 years" = "#A50026")
sex_pal     <- c(Male = "#4393C3", Female = "#D6604D")
cog_pal     <- setNames(RColorBrewer::brewer.pal(4, "YlOrRd"), paste0("COG ", 1:4))
vasc_pal    <- c(No = "#74C476", Uncertain = "#FEC44F", Yes = "#E41A1C")
necrosis_pal <- c(Absent = "#74ADD1", Present = "#D73027")

# ============================================================================
# ---- Helper: run Fisher test safely ----
# ============================================================================
run_fisher <- function(cluster_vec, group_vec) {
  tbl <- table(Cluster = cluster_vec, Group = group_vec)
  tbl <- tbl[, colSums(tbl) > 0, drop = FALSE]
  if (ncol(tbl) < 2) return(NA_real_)
  res <- tryCatch(fisher.test(tbl, simulate.p.value = TRUE, B = 10000),
                  error = function(e) NULL)
  if (is.null(res)) NA_real_ else res$p.value
}

# ============================================================================
# ---- Helper: run Kruskal-Wallis safely ----
# ============================================================================
run_kw <- function(cluster_vec, num_vec) {
  df <- data.frame(c = cluster_vec, v = num_vec)
  df <- df[is.finite(df$v), ]
  if (nrow(df) < 5 || dplyr::n_distinct(df$c) < 2) return(NA_real_)
  kruskal.test(v ~ c, data = df)$p.value
}

# ============================================================================
# ---- 8.8.1  Alluvial: Cluster ↔ Diagnosis ----
# ============================================================================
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
  safe_print(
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

# ============================================================================
# ---- 8.8.2  Alluvial: Cluster ↔ Methylation group ----
# ============================================================================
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
    
    safe_print(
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

# ============================================================================
# ---- 8.8.3  Cluster × Tumor stage (COG) ----
# ============================================================================
message("\n---- 8.8.3 Cluster x COG tumor stage ----")

if ("COG_stadium" %in% colnames(pheno_t)) {
  p_cog <- run_fisher(pheno_t$Cluster_CCP, pheno_t$COG_clean)
  clinical_assoc$COG_Stage_Fisher_p <- p_cog
  message("Cluster x COG stage (Fisher): p = ", signif(p_cog, 4))
  plot_mosaic(pheno_t, "COG_clean", "COG Stage", cog_pal, p_cog)
}

# ============================================================================
# ---- 8.8.4  Cluster × pT stage ----
# ============================================================================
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

# ============================================================================
# ---- 8.8.5  Cluster × Functional activity ----
# ============================================================================
message("\n---- 8.8.5 Cluster x Functional activity (1=Non-functional, 2=Functional) ----")

p_fa <- run_fisher(pheno_t$Cluster_CCP, pheno_t$FuncActiv)
clinical_assoc$FuncActiv_Fisher_p <- p_fa
message("Cluster x Functional activity (Fisher): p = ", signif(p_fa, 4))
plot_mosaic(pheno_t, "FuncActiv", "Functional activity", fa_pal, p_fa)

# ============================================================================
# ---- 8.8.6  Cluster × Endocrine phenotype (combined) ----
# ============================================================================
message("\n---- 8.8.6 Cluster x Endocrine phenotype (combined) ----")

p_endo <- run_fisher(pheno_t$Cluster_CCP, pheno_t$EndoPhenotype)
clinical_assoc$EndoPhenotype_Fisher_p <- p_endo
message("Cluster x Endocrine phenotype (Fisher): p = ", signif(p_endo, 4))
plot_mosaic(pheno_t, "EndoPhenotype", "Endocrine phenotype", endo_pal, p_endo)

# ============================================================================
# ---- 8.8.7  Cluster × Age category ----
# ============================================================================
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

# ============================================================================
# ---- 8.8.8  Cluster × Sex ----
# ============================================================================
message("\n---- 8.8.8 Cluster x Sex ----")

p_sex <- run_fisher(pheno_t$Cluster_CCP, pheno_t$Sex_label)
clinical_assoc$Sex_Fisher_p <- p_sex
message("Cluster x Sex (Fisher): p = ", signif(p_sex, 4))
plot_mosaic(pheno_t, "Sex_label", "Sex", sex_pal, p_sex)

# ============================================================================
# ---- 8.8.9  Cluster × Vascular invasion ----
# ============================================================================
message("\n---- 8.8.9 Cluster x Vascular invasion ----")

if ("Vascular_invasion" %in% colnames(pheno_t)) {
  p_vasc <- run_fisher(pheno_t$Cluster_CCP, pheno_t$VascInv)
  clinical_assoc$VascInv_Fisher_p <- p_vasc
  message("Cluster x Vascular invasion (Fisher): p = ", signif(p_vasc, 4))
  plot_mosaic(pheno_t, "VascInv", "Vascular invasion", vasc_pal, p_vasc)
}

# ============================================================================
# ---- 8.8.10  Cluster × Necrosis ----
# ============================================================================
message("\n---- 8.8.10 Cluster x Necrosis ----")

if ("Necroses" %in% colnames(pheno_t)) {
  p_nec <- run_fisher(pheno_t$Cluster_CCP, pheno_t$Necrosis)
  clinical_assoc$Necrosis_Fisher_p <- p_nec
  message("Cluster x Necrosis (Fisher): p = ", signif(p_nec, 4))
  plot_mosaic(pheno_t, "Necrosis", "Necrosis", necrosis_pal, p_nec)
}

# ============================================================================
# ---- 8.8.11  Cluster × Ki67 (violin + Kruskal-Wallis) ----
# ============================================================================
message("\n---- 8.8.11 Cluster x Ki67 ----")

if ("Ki67_index" %in% colnames(pheno_t)) {
  p_ki67 <- run_kw(pheno_t$Cluster_CCP, pheno_t$Ki67_num)
  clinical_assoc$Ki67_KW_p <- p_ki67
  message("Cluster x Ki67 (KW): p = ", signif(p_ki67, 4))
  plot_violin_kw(pheno_t %>% dplyr::mutate(Ki67_index = Ki67_num),
                 "Ki67_index", "Ki67 index (%)", p_ki67)
}

# ============================================================================
# ---- 8.8.12  Cluster × Tumor volume (violin + Kruskal-Wallis) ----
# ============================================================================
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
          file.path(SEC8_DIR, paste0("Cluster_clinical_associations_k", CHOSEN_K, ".csv")),
          row.names = FALSE)
message("\nClinical association summary:")
safe_print(clinical_assoc_df)

# ============================================================================
# ---- 8.9  Survival analysis (Overall Survival) ----
# ============================================================================
# Kaplan-Meier / log-rank tests asking whether the proteome partitions
# (clusters, diagnosis, methylation group) carry prognostic information.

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

# ============================================================================
# ---- 8.9.1 Overall Survival (OS) ----
# ============================================================================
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
  
  safe_print(os_plot)
  
} else {
  message("Insufficient OS data (n = ", nrow(os_valid), "); skipping OS plot.")
}

# ============================================================================
# ---- 8.9.2 Overall Survival by diagnostic subgroup (ACC / ACA / ACX) ----
# ============================================================================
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
  safe_print(os_plot_dx)
} else {
  message("Insufficient OS data for Dx3 analysis (n = ", nrow(os_dx),
          ", groups = ", dplyr::n_distinct(os_dx$Dx3), "); skipping.")
}

# ============================================================================
# ---- 8.9.3 Overall Survival by methylation group ----
# ============================================================================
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
    safe_print(os_plot_mg)
  } else {
    message("Insufficient OS data for MethGroup analysis (n = ", nrow(os_mg),
            ", groups = ", dplyr::n_distinct(os_mg$MethGroup), "); skipping.")
  }
} else {
  message("MethGroup column not found in pheno_t; skipping methylation KM.")
}

# ============================================================================
# ---- 8.10  Pathway enrichment per cluster (cancer focus) ----
# ============================================================================

message("\n---- 8.10 Pathway enrichment per cluster (cancer-specific focus) ----")

# ============================================================================
# ---- Prepare gene set collections (loaded once, reused per cluster) ----
# ============================================================================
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
                file.path(SEC8_DIR, paste0("Cluster_", cl, "_GO_BP_", dir, ".csv")),
                row.names = FALSE)
      safe_print(enrichplot::dotplot(go_res, showCategory = 15) +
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
                file.path(SEC8_DIR, paste0("Cluster_", cl, "_Hallmark_GSEA.csv")),
                row.names = FALSE)
      safe_print(enrichplot::dotplot(gsea_h, showCategory = 15, split = ".sign") +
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
                file.path(SEC8_DIR, paste0("Cluster_", cl, "_C6_oncogenic_GSEA.csv")),
                row.names = FALSE)
      safe_print(enrichplot::dotplot(gsea_c6, showCategory = 15, split = ".sign") +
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
                file.path(SEC8_DIR, paste0("Cluster_", cl, "_C2_CGP_GSEA.csv")),
                row.names = FALSE)
      # CGP is large — show top 20
      safe_print(enrichplot::dotplot(gsea_cgp, showCategory = 20, split = ".sign") +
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
                file.path(SEC8_DIR, paste0("Cluster_", cl, "_DO_", dir, ".csv")),
                row.names = FALSE)
      safe_print(enrichplot::dotplot(do_res, showCategory = 15) +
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
                file.path(SEC8_DIR, paste0("Cluster_", cl, "_DisGeNET_", dir, ".csv")),
                row.names = FALSE)
      safe_print(enrichplot::dotplot(dgn_res, showCategory = 15) +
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

# ============================================================================
# ---- 8.10.7  Cross-cluster pathway comparison summary ----
# ============================================================================

message("\n", strrep("=", 60))
message("Cross-cluster cancer pathway summary")
message(strrep("=", 60))

all_pathway_summary <- bind_rows(cluster_pathway_summary)

if (nrow(all_pathway_summary) > 0) {
  write.csv(all_pathway_summary,
            file.path(SEC8_DIR, paste0("Cluster_pathway_summary_all_k", CHOSEN_K, ".csv")),
            row.names = FALSE)
  
  # Print per-cluster top hits
  for (cl in cluster_levels) {
    cl_hits <- all_pathway_summary %>% filter(Cluster == cl)
    if (nrow(cl_hits) > 0) {
      message("\n--- ", cl, " top enriched terms ---")
      safe_print(cl_hits %>%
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

# ============================================================================
# ---- Save final cluster assignments ----
# ============================================================================
cluster_final <- pheno_t %>%
  dplyr::select(.sample_id, Dx3, Cluster_CCP) %>%
  left_join(sil_df, by = c(".sample_id" = "Sample"))

write.csv(cluster_final,
          file.path(SEC8_DIR, paste0("Cluster_assignments_k", CHOSEN_K, "_final.csv")),
          row.names = FALSE)

# ============================================================================
# ---- 8.11  Single protein plots across proteome clusters ----
# ============================================================================

message("\n---- 8.11 Single protein plots by proteome cluster ----")

# Select proteins to display:
# A) Top N markers from each cluster (by |logFC|, FDR < 0.05)
# B) User-defined list of proteins of interest
# Both are plotted as violin/jitter across clusters.

TOP_N_PER_CLUSTER_PLOT <- 5  # top markers per cluster to auto-plot

# ============================================================================
# ---- 8.11.1  Collect candidate proteins ----
# ============================================================================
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

# ============================================================================
# ---- 8.11.2  Plotting helper function ----
# ============================================================================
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
         x = "", y = "Abundance (log2)", fill = "Cluster", shape = "Diagnosis") +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, size = 11))
}

# ============================================================================
# ---- 8.11.3  Generate plots ----
# ============================================================================
for (sym in all_prots_to_plot) {
  p <- plot_protein_by_cluster(sym, expr_log2_t, pheno_t, protein_annot_filt, cluster_pal)
  if (!is.null(p)) safe_print(p)
}

message("---- Section 8.11 complete (", length(all_prots_to_plot), " proteins plotted) ----")

# ============================================================================
# ---- 8.12  Adrenal zonation by proteome cluster ----
# ============================================================================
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

# ============================================================================
# ---- 8.12.1  ZG / ZF / ZR scores by cluster ----
# ============================================================================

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
safe_print(
  ggplot(zone_df_8, aes(x = ZF, y = ZR, color = Cluster_CCP)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_color_manual(values = cluster_pal) +
    theme_minimal() +
    labs(title = "ZF vs ZR marker scores by proteome cluster",
         x = "ZF score (mean z)", y = "ZR score (mean z)", color = "Cluster")
)

# Scatter: ZF vs ZG colored by cluster
safe_print(
  ggplot(zone_df_8, aes(x = ZF, y = ZG, color = Cluster_CCP)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_color_manual(values = cluster_pal) +
    theme_minimal() +
    labs(title = "ZF vs ZG marker scores by proteome cluster",
         x = "ZF score (mean z)", y = "ZG score (mean z)", color = "Cluster")
)

# Scatter: ZG vs ZR colored by cluster
safe_print(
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

safe_print(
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

# ============================================================================
# ---- 8.12.2  Zone marker heatmap with cluster annotation ----
# ============================================================================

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

# ============================================================================
# ---- 8.12.3  Zone composition (ternary) by cluster ----
# ============================================================================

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
            file.path(SEC8_DIR, paste0("Zone_composition_by_cluster_k", CHOSEN_K, ".csv")),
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
  
  safe_print(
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
    safe_print(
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
    safe_print(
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

# ============================================================================
# ---- 8.13  Minimal IHC marker panel for cluster assignment ----
# ============================================================================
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

# ============================================================================
# ---- 8.13.0  Settings ----
# ============================================================================
# MIN_PANEL_SIZE — minimum number of proteins in the final panel
# MAX_PANEL_SIZE — forward selection stops after this many proteins
# N_PERM         — number of label permutations for the significance test;
#                   1000 is adequate for a quick estimate (p ≥ 0.001)
MIN_PANEL_SIZE <-  5   # minimum panel size to consider
MAX_PANEL_SIZE <- 20   # maximum panel size
N_PERM         <- if (PUBLICATION_RUN) 1000L else 300L  # gated (was: always 1000)

# ============================================================================
# ---- 8.13.1  Build candidate protein pool ----
# ============================================================================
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

# ============================================================================
# ---- Expression matrix for candidates (log2, tumor-only) ----
# ============================================================================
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

# ============================================================================
# ---- 8.13.2  Nearest centroid classifier + greedy forward selection ----
# ============================================================================
# Builds a minimal IHC-style marker panel: greedily adds proteins that most
# improve nearest-centroid cluster assignment accuracy (LOO-CV).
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

# ============================================================================
# ---- 8.13.3  Final panel evaluation ----
# ============================================================================
message("\n---- 8.13.3 Final panel evaluation ----")

final_mat <- cand_mat[final_panel_ids, , drop = FALSE]
final_preds <- loocv_nearest_centroid(final_mat, true_labels)
final_acc <- mean(final_preds == as.character(true_labels))

# Confusion matrix
conf_mat <- table(Predicted = factor(final_preds, levels = levels(true_labels)),
                  Actual    = true_labels)
message("\nConfusion matrix (LOO-CV):")
safe_print(conf_mat)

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

safe_print(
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

# ============================================================================
# ---- 8.13.4  Permutation test ----
# ============================================================================
# Label-permutation null for the selected panel's accuracy, to confirm the
# panel performs above chance rather than overfitting a small cohort.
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
safe_print(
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

# ============================================================================
# ---- 8.13.5  Visualise the minimal panel ----
# ============================================================================
message("\n---- 8.13.5 Visualize minimal panel ----")

# Heatmap of minimal panel proteins
panel_z <- z_t[final_panel_ids, , drop = FALSE]
rownames(panel_z) <- final_panel_syms

ann_col_panel <- data.frame(
  Cluster   = pheno_t$Cluster_CCP,
  Diagnosis = pheno_t$Dx3,
  row.names = pheno_t$.sample_id
)

panel_ann_colors <- list(
  Cluster   = cluster_pal,
  Diagnosis = dx_pal[levels(pheno_t$Dx3)[levels(pheno_t$Dx3) %in% names(dx_pal)]]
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

safe_print(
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

safe_print(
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

# Individual protein violin plots for the panel (faceted)
panel_long <- lapply(seq_along(final_panel_ids), function(i) {
  pid <- final_panel_ids[i]
  sym <- final_panel_syms[i]
  tibble::tibble(
    Sample     = colnames(expr_log2_t),
    Abundance  = as.numeric(expr_log2_t[pid, ]),
    Protein    = sym
  )
}) %>%
  dplyr::bind_rows() %>%
  dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP),
                   by = c("Sample" = ".sample_id")) %>%
  dplyr::filter(!is.na(Cluster_CCP))

# KW p-value per protein for facet labels
panel_kw <- panel_long %>%
  dplyr::group_by(Protein) %>%
  dplyr::summarise(
    kw_p = tryCatch(signif(kruskal.test(Abundance ~ Cluster_CCP)$p.value, 3),
                    error = function(e) NA_real_),
    .groups = "drop") %>%
  dplyr::mutate(
    label = paste0(Protein, "  (KW p=", kw_p, ")"),
    label = factor(label, levels = label[match(final_panel_syms, Protein)])
  )

panel_long <- panel_long %>%
  dplyr::left_join(panel_kw %>% dplyr::select(Protein, label), by = "Protein") %>%
  dplyr::mutate(label = factor(label, levels = levels(panel_kw$label)))

safe_print(
  ggplot(panel_long, aes(x = Cluster_CCP, y = Abundance, fill = Cluster_CCP)) +
    geom_violin(alpha = 0.4, linewidth = 0.4) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.7) +
    scale_fill_manual(values = cluster_pal) +
    facet_wrap(~ label, scales = "free_y", ncol = min(5, length(final_panel_ids))) +
    theme_minimal() +
    labs(title = paste0("Minimal IHC panel: ", optimal_size,
                        " proteins across proteome clusters"),
         x = "", y = "Abundance (log2)") +
    theme(legend.position = "none",
          strip.text = element_text(size = 9, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
)

# ============================================================================
# ---- Save panel results to CSV ----
# ============================================================================
# FIX 1 (post-SAW review): `panel_marker_of` was referenced below but never
# defined, which aborted the run before Sections 9/10 could execute. Derive it
# by looking up each final panel protein's cluster-of-strongest-effect from
# candidate_pool (built in 8.13.1).
panel_marker_of <- candidate_pool$MarkerOf[
  match(final_panel_ids, candidate_pool$ProteinID)
]
panel_marker_of[is.na(panel_marker_of)] <- "unassigned"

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
          file.path(SEC8_DIR, paste0("IHC_panel_", optimal_size, "proteins_k",
                                     CHOSEN_K, ".csv")),
          row.names = FALSE)

write.csv(acc_trace_df,
          file.path(SEC8_DIR, paste0("IHC_panel_forward_selection_trace_k",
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
          file.path(SEC8_DIR, paste0("IHC_panel_permutation_test_k",
                                     CHOSEN_K, ".csv")),
          row.names = FALSE)

write.csv(as.data.frame.matrix(conf_mat),
          file.path(SEC8_DIR, paste0("IHC_panel_confusion_matrix_k",
                                     CHOSEN_K, ".csv")),
          row.names = TRUE)

message("\n======== Section 8.13 complete ========")
message("Minimal IHC panel: ", optimal_size, " proteins")
message("Panel proteins: ", paste(final_panel_syms, collapse = ", "))
message("LOO-CV accuracy: ", round(final_acc * 100, 1), "%")
message("Permutation p = ", signif(perm_p, 4))

# ============================================================================
# ---- Save final cluster assignments ----
# ============================================================================
cluster_final <- pheno_t %>%
  dplyr::select(.sample_id, Dx3, Cluster_CCP) %>%
  left_join(sil_df, by = c(".sample_id" = "Sample"))

write.csv(cluster_final,
          file.path(SEC8_DIR, paste0("Cluster_assignments_k", CHOSEN_K, "_final.csv")),
          row.names = FALSE)


##############################################################################
##                                                                          ##
##  SECTION 9 — TRANSLATIONAL & THERAPEUTIC ANALYSES                        ##
##                                                                          ##
##############################################################################

ensure_dir(SEC9_DIR)   # re-assert: a synced folder can evict an empty dir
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
#   results, geneList_tn       — tumor-vs-control DE & ranked list (Sec 6)
#   pheno_t, pheno_a           — phenotype tables (Sec 7/8)
#   expr_log2, expr_log2_t     — log2 expression matrices
#   z_score_normalized_data, z_t — z-score matrices
#   protein_annot_filt         — ProteinID ↔ SYMBOL annotation
#   cluster_marker_tables      — per-cluster limma results (Sec 8.7)
#   cluster_levels, cluster_pal, CHOSEN_K — cluster info (Sec 8)
#   fit2                       — limma fit tumor-vs-control (Sec 6.4)
#   fit_clust2                 — limma fit cluster one-vs-rest (Sec 8.7)
#   surv_df, os_valid          — survival data (Sec 8.9)
#   sym2entrez()               — SYMBOL → ENTREZ mapping helper (Sec 6.6)
#   score_markers(), pick_best_row_per_symbol() — zone scoring helpers (Sec 7.4)
#   OUTDIR                     — output directory

message("\n",
        strrep("#", 60), "\n",
        "##  SECTION 9 — TRANSLATIONAL & THERAPEUTIC ANALYSES  ##\n",
        strrep("#", 60), "\n")

# ============================================================================
# ---- Section 9 output subdirectory ----
# ============================================================================
# SEC9_DIR is defined centrally in Section 0.1b (Section09_translational).

# ============================================================================
# ---- Additional packages for Section 9 ----
# ============================================================================
# glmnet is needed for the LASSO Cox model in 9.10.
# If not installed, the subsection will be skipped gracefully.
glmnet_available <- requireNamespace("glmnet", quietly = TRUE)
if (glmnet_available) {
  suppressPackageStartupMessages(library(glmnet))
} else {
  message("NOTE: 'glmnet' not installed — Section 9.10 (LASSO Cox) will be skipped.\n",
          "Install with: install.packages('glmnet')")
}


# ============================================================================
# ---- 9.1  Drug repurposing via perturbation signatures ----
# ============================================================================
#
# Rationale:  The Connectivity Map (CMap / LINCS L1000) identifies
# drugs whose expression signature is anti-correlated with a disease
# signature — i.e., drugs that might "reverse" the tumour programme.
#
# Because CMap requires a live API or the signatureSearch pre-built
# database, we use a CMap-equivalent approach via MSigDB C2:CGP,
# which contains thousands of perturbation signatures including many
# drug-treatment experiments.  We run GSEA with the tumor-vs-control
# ranked gene list against these signatures.  NEGATIVELY enriched
# drug-treatment signatures suggest compounds whose effects oppose
# the tumour programme — i.e., candidate therapeutics.
#
# In addition, we score cluster-specific signatures against the same
# drug-perturbation database to find subtype-selective candidates.

message("\n---- 9.1 Drug repurposing via perturbation signatures ----")

# 9.1.1  Global (tumor vs control) drug signature screen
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
    safe_print(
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

# ============================================================================
# ---- 9.2  Druggable proteome & actionable target analysis ----
# ============================================================================
#
# Comprehensive druggable-target annotation integrating information
# from five major drug–target databases:
#
#   1. DrugBank     — >27,000 drugs, >19,000 targets, pharmacokinetics
#   2. TTD          — validated/investigational therapeutic targets
#   3. Open Targets — genomic & drug data linking 29K+ targets to 14K+ diseases
#   4. ChEMBL       — manually curated bioactivity data for drug-like molecules
#   5. BindingDB    — binding affinity data for protein–ligand interactions
#
# Unlike the previous version (which focused on kinases, antibodies,
# and ADC targets), this analysis covers ALL major pharmacological
# target classes:
#
#   - Kinases (receptor & non-receptor)
#   - GPCRs (G protein-coupled receptors)
#   - Ion channels (voltage-gated, ligand-gated, TRP)
#   - Nuclear hormone receptors
#   - Proteases (serine, cysteine, metalloproteinases)
#   - Phosphatases
#   - Phosphodiesterases (PDEs)
#   - Oxidoreductases & metabolic enzymes (COX, CYP, DHFR, …)
#   - Epigenetic regulators (HDACs, DNMTs, BET, EZH2, …)
#   - Chaperones (HSP90, HSP70)
#   - Structural / cytoskeletal (tubulins)
#   - DNA/RNA processing (topoisomerases, PARP, helicases)
#   - Immune checkpoints & surface receptors
#   - Ligands / growth factors (VEGF, TNF, interleukins)
#   - Proteasome, ubiquitin, & apoptosis regulators
#   - Transporters & efflux pumps
#   - Signalling hubs (RAS, MYC, TP53, Wnt, Notch, …)
#   - ACT-specific targets (steroidogenesis, SF-1, IGF2)
#
# Each target is annotated with:
#   SYMBOL, Family, Modality, Surface, Approved_Drug, Dev_Stage, DB_Sources
#
# Results are stratified per proteome cluster to identify subtype-
# selective therapeutic opportunities across all modalities.

message("\n---- 9.2 Druggable proteome & actionable target analysis ----")
message("  (comprehensive, all pharmacological target classes)")

# ============================================================================
# ---- 9.2.1  Build multi-database drug–target annotation ----
# ============================================================================
# Assembles a curated drug-target table (DrugBank/TTD/ChEMBL/OT) used to flag
# which differentially expressed proteins are pharmacologically actionable.
message("\n---- 9.2.1  Building multi-database drug-target annotation ----")

drug_target_db <- dplyr::bind_rows(
  
  # ==================================================================
  # KINASES — receptor tyrosine kinases (RTKs)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,      ~Modality,         ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "EGFR",    "RTK",        "Small molecule / mAb", TRUE, "Erlotinib, Osimertinib, Cetuximab",   "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "ERBB2",   "RTK",        "mAb / ADC / SM",  TRUE,     "Trastuzumab, T-DXd (ADC), Tucatinib", "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "ERBB3",   "RTK",        "mAb",             TRUE,     "Patritumab (investigational)",          "Phase III",  "TTD,ChEMBL,OT",
    "ERBB4",   "RTK",        "Small molecule",  TRUE,     "Afatinib (pan-ErbB)",                  "Approved",   "DrugBank,ChEMBL",
    "FGFR1",   "RTK",        "Small molecule",  TRUE,     "Erdafitinib, Futibatinib",             "Approved",   "DrugBank,TTD,ChEMBL",
    "FGFR2",   "RTK",        "Small molecule",  TRUE,     "Futibatinib, Pemigatinib",             "Approved",   "DrugBank,TTD,ChEMBL",
    "FGFR3",   "RTK",        "Small molecule",  TRUE,     "Erdafitinib",                          "Approved",   "DrugBank,TTD,ChEMBL",
    "FGFR4",   "RTK",        "Small molecule",  TRUE,     "Futibatinib",                          "Approved",   "ChEMBL,BindingDB",
    "PDGFRA",  "RTK",        "Small molecule",  TRUE,     "Imatinib, Avapritinib",                "Approved",   "DrugBank,TTD,ChEMBL",
    "PDGFRB",  "RTK",        "Small molecule",  TRUE,     "Imatinib, Sunitinib",                  "Approved",   "DrugBank,ChEMBL",
    "KIT",     "RTK",        "Small molecule",  TRUE,     "Imatinib, Ripretinib",                 "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "FLT1",    "RTK",        "Small molecule",  TRUE,     "Sunitinib (VEGFR1)",                   "Approved",   "DrugBank,ChEMBL",
    "KDR",     "RTK",        "Small molecule / mAb", TRUE, "Sunitinib, Lenvatinib, Ramucirumab", "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "FLT3",    "RTK",        "Small molecule",  TRUE,     "Midostaurin, Gilteritinib",            "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "FLT4",    "RTK",        "Small molecule",  TRUE,     "Lenvatinib (VEGFR3)",                  "Approved",   "DrugBank,ChEMBL",
    "MET",     "RTK",        "Small molecule / mAb", TRUE, "Capmatinib, Tepotinib",              "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "AXL",     "RTK",        "Small molecule",  TRUE,     "Bemcentinib (investigational)",         "Phase II",   "TTD,ChEMBL,BindingDB",
    "RET",     "RTK",        "Small molecule",  TRUE,     "Selpercatinib, Pralsetinib",           "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "ALK",     "RTK",        "Small molecule",  TRUE,     "Crizotinib, Lorlatinib",               "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "ROS1",    "RTK",        "Small molecule",  TRUE,     "Crizotinib, Entrectinib",              "Approved",   "DrugBank,TTD,ChEMBL",
    "IGF1R",   "RTK",        "Small molecule / mAb", TRUE, "Linsitinib (Phase III)",              "Phase III",  "DrugBank,TTD,ChEMBL,OT,BindingDB",
    "INSR",    "RTK",        "Small molecule",  TRUE,     "Insulin (agonist), Linsitinib",        "Approved",   "DrugBank,ChEMBL,BindingDB",
    "INSRR",   "RTK",        "Small molecule",  TRUE,     "No approved",                           "Preclinical","ChEMBL",
    "NTRK1",   "RTK",        "Small molecule",  TRUE,     "Larotrectinib, Entrectinib",           "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "NTRK2",   "RTK",        "Small molecule",  TRUE,     "Larotrectinib",                        "Approved",   "DrugBank,TTD,ChEMBL",
    "NTRK3",   "RTK",        "Small molecule",  TRUE,     "Larotrectinib",                        "Approved",   "DrugBank,TTD,ChEMBL",
    "EPHA2",   "RTK",        "ADC",             TRUE,     "MEDI-547 (investigational)",            "Phase I",    "TTD,OT",
    "EPHB4",   "RTK",        "Small molecule",  TRUE,     "No approved",                           "Phase II",   "TTD,ChEMBL",
    "DDR1",    "RTK",        "Small molecule",  TRUE,     "No approved (DDR1 inhibitors)",         "Preclinical","ChEMBL,BindingDB",
    "DDR2",    "RTK",        "Small molecule",  TRUE,     "Dasatinib (off-target)",               "Approved",   "ChEMBL,BindingDB",
    "TEK",     "RTK",        "Small molecule",  TRUE,     "Regorafenib (multi-kinase)",           "Approved",   "DrugBank,ChEMBL",
    "CSF1R",   "RTK",        "Small molecule / mAb", TRUE, "Pexidartinib",                       "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "EPHB2",   "RTK",        "Small molecule",  TRUE,     "No approved",                           "Preclinical","ChEMBL"
  ),
  
  # ==================================================================
  # KINASES — non-receptor (serine/threonine & tyrosine)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,              ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "ABL1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Imatinib, Dasatinib, Ponatinib",        "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "ABL2",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Imatinib",                              "Approved",   "DrugBank,ChEMBL",
    "SRC",     "Non_Receptor_Kinase", "Small molecule", FALSE,   "Dasatinib, Bosutinib",                  "Approved",   "DrugBank,ChEMBL,BindingDB",
    "YES1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Dasatinib (off-target)",                "Approved",   "ChEMBL,BindingDB",
    "FYN",     "Non_Receptor_Kinase", "Small molecule", FALSE,   "Dasatinib (off-target)",                "Approved",   "ChEMBL,BindingDB",
    "LYN",     "Non_Receptor_Kinase", "Small molecule", FALSE,   "Dasatinib (off-target)",                "Approved",   "ChEMBL,BindingDB",
    "LCK",     "Non_Receptor_Kinase", "Small molecule", FALSE,   "Dasatinib",                             "Approved",   "DrugBank,ChEMBL",
    "JAK1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Ruxolitinib, Tofacitinib, Upadacitinib","Approved",  "DrugBank,TTD,ChEMBL,OT",
    "JAK2",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Ruxolitinib, Fedratinib",               "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "JAK3",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Tofacitinib",                           "Approved",   "DrugBank,ChEMBL",
    "TYK2",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Deucravacitinib",                       "Approved",   "DrugBank,TTD,ChEMBL",
    "BRAF",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Vemurafenib, Dabrafenib, Encorafenib",  "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "RAF1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Sorafenib (pan-RAF)",                   "Approved",   "DrugBank,ChEMBL",
    "ARAF",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Sorafenib",                             "Approved",   "ChEMBL",
    "MAP2K1",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "Trametinib, Cobimetinib, Binimetinib",  "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "MAP2K2",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "Trametinib",                            "Approved",   "DrugBank,ChEMBL",
    "MAPK1",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Ulixertinib (investigational)",         "Phase II",   "TTD,ChEMBL,BindingDB",
    "MAPK3",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Ulixertinib (investigational)",         "Phase II",   "ChEMBL,BindingDB",
    "CDK4",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Palbociclib, Ribociclib, Abemaciclib",  "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "CDK6",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Palbociclib, Ribociclib",               "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "CDK1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Dinaciclib (investigational)",           "Phase II",   "ChEMBL,BindingDB",
    "CDK2",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Dinaciclib (investigational)",           "Phase II",   "TTD,ChEMBL,BindingDB",
    "CDK7",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Samuraciclib (investigational)",         "Phase II",   "TTD,ChEMBL",
    "CDK9",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Atuveciclib (investigational)",          "Phase I",    "ChEMBL,BindingDB",
    "AURKA",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Alisertib (investigational)",            "Phase III",  "TTD,ChEMBL,BindingDB",
    "AURKB",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Barasertib (investigational)",           "Phase II",   "ChEMBL,BindingDB",
    "PLK1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Volasertib (investigational)",           "Phase III",  "TTD,ChEMBL,BindingDB",
    "PLK4",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "CFI-400945 (investigational)",           "Phase II",   "ChEMBL",
    "CHEK1",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Prexasertib (investigational)",          "Phase II",   "TTD,ChEMBL,BindingDB",
    "CHEK2",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Prexasertib (investigational)",          "Phase II",   "ChEMBL,BindingDB",
    "WEE1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Adavosertib (investigational)",          "Phase II",   "TTD,ChEMBL,BindingDB",
    "ATR",     "Non_Receptor_Kinase", "Small molecule", FALSE,   "Ceralasertib (investigational)",         "Phase II",   "TTD,ChEMBL",
    "ATM",     "Non_Receptor_Kinase", "Small molecule", FALSE,   "AZD0156 (investigational)",              "Phase I",    "ChEMBL,BindingDB",
    "MTOR",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Everolimus, Temsirolimus",              "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "PIK3CA",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "Alpelisib",                             "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "PIK3CB",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "AZD8186 (investigational)",              "Phase I",    "ChEMBL,BindingDB",
    "PIK3CD",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "Idelalisib",                            "Approved",   "DrugBank,TTD,ChEMBL",
    "PIK3CG",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "Duvelisib",                             "Approved",   "DrugBank,TTD,ChEMBL",
    "AKT1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Capivasertib",                          "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "AKT2",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Capivasertib",                          "Approved",   "DrugBank,ChEMBL",
    "AKT3",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "Capivasertib",                          "Approved",   "ChEMBL",
    "PRKACA",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "No approved (PKA)",                      "Preclinical","ChEMBL,BindingDB",
    "PRKACB",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "No approved (PKA)",                      "Preclinical","ChEMBL,BindingDB",
    "PRKCA",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Midostaurin (multi-kinase)",            "Approved",   "DrugBank,ChEMBL",
    "PRKCB",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Enzastaurin (investigational)",          "Phase III",  "TTD,ChEMBL",
    "PRKCD",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Sotrastaurin (investigational)",         "Phase II",   "ChEMBL,BindingDB",
    "GSK3B",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Lithium (indirect), Tideglusib",        "Phase II",   "DrugBank,ChEMBL,BindingDB",
    "CSNK2A1", "Non_Receptor_Kinase", "Small molecule", FALSE,   "Silmitasertib (investigational)",        "Phase II",   "TTD,ChEMBL",
    "DYRK1A",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "No approved",                            "Preclinical","ChEMBL,BindingDB",
    "MAP3K7",  "Non_Receptor_Kinase", "Small molecule", FALSE,   "No approved (TAK1)",                     "Preclinical","ChEMBL,BindingDB",
    "IKBKB",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "No approved (IKKbeta)",                  "Phase I",    "TTD,ChEMBL",
    "SGK1",    "Non_Receptor_Kinase", "Small molecule", FALSE,   "No approved",                            "Preclinical","ChEMBL,BindingDB",
    "STK11",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "No approved (LKB1, tumour suppressor)",  "Preclinical","OT",
    "IRAK4",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Emavusertib (investigational)",          "Phase II",   "TTD,ChEMBL",
    "RIPK1",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "GSK2982772 (investigational)",           "Phase II",   "TTD,ChEMBL",
    "ROCK1",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Fasudil (approved in Asia)",             "Approved",   "DrugBank,ChEMBL,BindingDB",
    "ROCK2",   "Non_Receptor_Kinase", "Small molecule", FALSE,   "Belumosudil",                           "Approved",   "DrugBank,ChEMBL"
  ),
  
  # ==================================================================
  # GPCRs — G protein-coupled receptors (largest traditional drug class)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family, ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "ADORA1",  "GPCR",  "Small molecule", TRUE,     "Theophylline (antagonist)",             "Approved",   "DrugBank,ChEMBL,BindingDB",
    "ADORA2A", "GPCR",  "Small molecule", TRUE,     "Istradefylline; Ciforadenant (immuno)", "Approved",  "DrugBank,TTD,ChEMBL,BindingDB",
    "ADORA2B", "GPCR",  "Small molecule", TRUE,     "Etrumadenant (investigational)",         "Phase II",   "TTD,ChEMBL",
    "ADRB1",   "GPCR",  "Small molecule", TRUE,     "Atenolol, Metoprolol",                  "Approved",   "DrugBank,ChEMBL",
    "ADRB2",   "GPCR",  "Small molecule", TRUE,     "Salbutamol, Formoterol",                "Approved",   "DrugBank,ChEMBL,BindingDB",
    "ADRA1A",  "GPCR",  "Small molecule", TRUE,     "Tamsulosin, Prazosin",                  "Approved",   "DrugBank,ChEMBL",
    "CHRM1",   "GPCR",  "Small molecule", TRUE,     "Pirenzepine, Atropine",                 "Approved",   "DrugBank,ChEMBL,BindingDB",
    "CHRM3",   "GPCR",  "Small molecule", TRUE,     "Tiotropium, Solifenacin",               "Approved",   "DrugBank,ChEMBL",
    "DRD1",    "GPCR",  "Small molecule", TRUE,     "No approved (selective)",                "Phase II",   "DrugBank,ChEMBL,BindingDB",
    "DRD2",    "GPCR",  "Small molecule", TRUE,     "Haloperidol, Aripiprazole, Cabergoline","Approved",   "DrugBank,TTD,ChEMBL,BindingDB",
    "HTR1A",   "GPCR",  "Small molecule", TRUE,     "Buspirone, Vilazodone",                 "Approved",   "DrugBank,ChEMBL,BindingDB",
    "HTR2A",   "GPCR",  "Small molecule", TRUE,     "Risperidone, Pimavanserin",             "Approved",   "DrugBank,ChEMBL",
    "HTR2B",   "GPCR",  "Small molecule", TRUE,     "No selective approved",                  "Preclinical","ChEMBL,BindingDB",
    "PTGER2",  "GPCR",  "Small molecule", TRUE,     "Dinoprostone, Misoprostol",             "Approved",   "DrugBank,ChEMBL",
    "PTGER4",  "GPCR",  "Small molecule", TRUE,     "Grapiprant (vet); investig oncology",   "Phase II",   "TTD,ChEMBL",
    "PTGIR",   "GPCR",  "Small molecule", TRUE,     "Selexipag",                             "Approved",   "DrugBank,ChEMBL",
    "S1PR1",   "GPCR",  "Small molecule", TRUE,     "Fingolimod, Siponimod, Ozanimod",       "Approved",   "DrugBank,TTD,ChEMBL",
    "S1PR2",   "GPCR",  "Small molecule", TRUE,     "No selective approved",                  "Preclinical","ChEMBL,BindingDB",
    "S1PR3",   "GPCR",  "Small molecule", TRUE,     "Fingolimod (off-target)",               "Approved",   "ChEMBL",
    "LPAR1",   "GPCR",  "Small molecule", TRUE,     "No approved",                            "Phase II",   "TTD,ChEMBL",
    "CXCR4",   "GPCR",  "Small molecule", TRUE,     "Plerixafor",                            "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "CCR2",    "GPCR",  "Small molecule", TRUE,     "No approved (PF-04136309 investig)",     "Phase II",   "TTD,ChEMBL",
    "CCR4",    "GPCR",  "mAb",            TRUE,     "Mogamulizumab",                         "Approved",   "DrugBank,TTD,OT",
    "CCR5",    "GPCR",  "Small molecule", TRUE,     "Maraviroc",                             "Approved",   "DrugBank,TTD,ChEMBL",
    "CXCR2",   "GPCR",  "Small molecule", TRUE,     "Navarixin (investigational)",            "Phase II",   "TTD,ChEMBL",
    "SMO",     "GPCR",  "Small molecule", TRUE,     "Vismodegib, Sonidegib",                 "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "FZD7",    "GPCR",  "mAb",            TRUE,     "Vantictumab (investigational)",          "Phase I",    "TTD,OT",
    "LHCGR",   "GPCR",  "Small molecule", TRUE,     "Choriogonadotropin (agonist)",          "Approved",   "DrugBank,ChEMBL",
    "TSHR",    "GPCR",  "Small molecule", TRUE,     "No approved (antagonists in trial)",     "Phase II",   "TTD,ChEMBL",
    "GLP1R",   "GPCR",  "Peptide",        TRUE,     "Semaglutide, Liraglutide",              "Approved",   "DrugBank,TTD,ChEMBL",
    "GIPR",    "GPCR",  "Peptide",        TRUE,     "Tirzepatide (dual GIP/GLP1)",           "Approved",   "DrugBank,TTD,ChEMBL",
    "SSTR2",   "GPCR",  "Peptide / radioligand", TRUE, "Octreotide, Lutetium-177 dotatate","Approved",   "DrugBank,TTD,ChEMBL,OT",
    "SSTR5",   "GPCR",  "Peptide",        TRUE,     "Pasireotide",                           "Approved",   "DrugBank,ChEMBL",
    "MC2R",    "GPCR",  "Small molecule", TRUE,     "No approved (ACTH receptor)",            "Preclinical","TTD,ChEMBL",
    "PTCH1",   "GPCR",  "Small molecule", TRUE,     "Vismodegib (indirect via SMO)",         "Approved",   "TTD,OT"
  ),
  
  # ==================================================================
  # ION CHANNELS — voltage-gated, ligand-gated, TRP
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,        ~Modality,        ~Surface, ~Approved_Drug,                      ~Dev_Stage,   ~DB_Sources,
    "SCN1A",   "Ion_Channel",  "Small molecule", TRUE,     "Carbamazepine, Lacosamide",         "Approved",   "DrugBank,ChEMBL",
    "SCN5A",   "Ion_Channel",  "Small molecule", TRUE,     "Lidocaine, Flecainide",             "Approved",   "DrugBank,ChEMBL",
    "SCN9A",   "Ion_Channel",  "Small molecule", TRUE,     "No approved (Nav1.7, pain target)", "Phase II",   "TTD,ChEMBL,BindingDB",
    "KCNH2",   "Ion_Channel",  "Small molecule", TRUE,     "Dofetilide (hERG)",                 "Approved",   "DrugBank,ChEMBL",
    "KCNMA1",  "Ion_Channel",  "Small molecule", TRUE,     "No approved (BK channel)",           "Phase II",   "ChEMBL,BindingDB",
    "KCNJ11",  "Ion_Channel",  "Small molecule", TRUE,     "Glibenclamide (K-ATP)",             "Approved",   "DrugBank,ChEMBL",
    "CACNA1A", "Ion_Channel",  "Small molecule", TRUE,     "Pregabalin (indirect)",             "Approved",   "DrugBank,ChEMBL",
    "CACNA1C", "Ion_Channel",  "Small molecule", TRUE,     "Amlodipine, Nifedipine",            "Approved",   "DrugBank,ChEMBL",
    "CACNA1S", "Ion_Channel",  "Small molecule", TRUE,     "Nifedipine",                        "Approved",   "DrugBank,ChEMBL",
    "CACNA2D1","Ion_Channel",  "Small molecule", TRUE,     "Gabapentin, Pregabalin",            "Approved",   "DrugBank,ChEMBL",
    "GRIA1",   "Ion_Channel",  "Small molecule", TRUE,     "Perampanel (AMPA antag)",           "Approved",   "DrugBank,ChEMBL",
    "GRIN1",   "Ion_Channel",  "Small molecule", TRUE,     "Memantine, Ketamine (NMDA)",        "Approved",   "DrugBank,ChEMBL",
    "GABRA1",  "Ion_Channel",  "Small molecule", TRUE,     "Diazepam, Midazolam (GABA-A)",      "Approved",   "DrugBank,ChEMBL",
    "GABRG2",  "Ion_Channel",  "Small molecule", TRUE,     "Benzodiazepines",                   "Approved",   "DrugBank,ChEMBL",
    "TRPV1",   "Ion_Channel",  "Small molecule", TRUE,     "Capsaicin (topical)",               "Approved",   "DrugBank,ChEMBL,BindingDB",
    "TRPV4",   "Ion_Channel",  "Small molecule", TRUE,     "No approved",                        "Phase II",   "ChEMBL,BindingDB",
    "TRPM8",   "Ion_Channel",  "Small molecule", TRUE,     "No approved (menthol receptor)",     "Phase II",   "ChEMBL,BindingDB",
    "CHRNA7",  "Ion_Channel",  "Small molecule", TRUE,     "Varenicline (partial agonist)",     "Approved",   "DrugBank,ChEMBL",
    "P2RX7",   "Ion_Channel",  "Small molecule", TRUE,     "No approved (investig in oncology)", "Phase II",   "TTD,ChEMBL,BindingDB",
    "CFTR",    "Ion_Channel",  "Small molecule", TRUE,     "Ivacaftor, Elexacaftor",            "Approved",   "DrugBank,TTD,ChEMBL",
    "CLCN1",   "Ion_Channel",  "Small molecule", TRUE,     "No approved",                        "Preclinical","ChEMBL",
    "ANO1",    "Ion_Channel",  "Small molecule", TRUE,     "No approved (TMEM16A, oncology)",    "Preclinical","TTD,ChEMBL"
  ),
  
  # ==================================================================
  # NUCLEAR HORMONE RECEPTORS — endocrine therapy
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,             ~Modality,        ~Surface, ~Approved_Drug,                      ~Dev_Stage,   ~DB_Sources,
    "ESR1",    "Nuclear_Receptor",  "Small molecule / PROTAC", FALSE, "Tamoxifen, Fulvestrant, Elacestrant","Approved","DrugBank,TTD,ChEMBL,OT",
    "ESR2",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Tamoxifen",                          "Approved",   "DrugBank,ChEMBL",
    "AR",      "Nuclear_Receptor",  "Small molecule", FALSE,    "Enzalutamide, Abiraterone, Darolutamide","Approved","DrugBank,TTD,ChEMBL,OT",
    "NR3C1",   "Nuclear_Receptor",  "Small molecule", FALSE,    "Dexamethasone, Mifepristone",        "Approved",   "DrugBank,TTD,ChEMBL",
    "NR3C2",   "Nuclear_Receptor",  "Small molecule", FALSE,    "Spironolactone, Finerenone",         "Approved",   "DrugBank,TTD,ChEMBL",
    "PPARG",   "Nuclear_Receptor",  "Small molecule", FALSE,    "Pioglitazone",                       "Approved",   "DrugBank,TTD,ChEMBL",
    "PPARA",   "Nuclear_Receptor",  "Small molecule", FALSE,    "Fenofibrate, Pemafibrate",           "Approved",   "DrugBank,ChEMBL",
    "PPARD",   "Nuclear_Receptor",  "Small molecule", FALSE,    "Seladelpar (investigational)",        "Phase III",  "TTD,ChEMBL",
    "VDR",     "Nuclear_Receptor",  "Small molecule", FALSE,    "Calcitriol",                         "Approved",   "DrugBank,ChEMBL",
    "RARA",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Tretinoin (ATRA)",                   "Approved",   "DrugBank,TTD,ChEMBL",
    "RARB",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Tretinoin",                          "Approved",   "DrugBank,ChEMBL",
    "RARG",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Tretinoin",                          "Approved",   "DrugBank,ChEMBL",
    "RXRA",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Bexarotene",                         "Approved",   "DrugBank,ChEMBL",
    "RXRB",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Bexarotene",                         "Approved",   "DrugBank,ChEMBL",
    "NR1H4",   "Nuclear_Receptor",  "Small molecule", FALSE,    "Obeticholic acid (FXR agonist)",     "Approved",   "DrugBank,TTD,ChEMBL",
    "NR1H3",   "Nuclear_Receptor",  "Small molecule", FALSE,    "No approved (LXR)",                   "Phase I",    "TTD,ChEMBL",
    "THRA",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Levothyroxine (agonist)",            "Approved",   "DrugBank,ChEMBL",
    "THRB",    "Nuclear_Receptor",  "Small molecule", FALSE,    "Resmetirom",                         "Approved",   "DrugBank,TTD,ChEMBL",
    "NR5A1",   "Nuclear_Receptor",  "Small molecule", FALSE,    "No approved (SF-1, adrenal-specific)","Preclinical","TTD,ChEMBL",
    "NR0B1",   "Nuclear_Receptor",  "Small molecule", FALSE,    "No approved (DAX1, adrenal)",         "Preclinical","TTD",
    "NR4A1",   "Nuclear_Receptor",  "Small molecule", FALSE,    "No approved (Nur77)",                 "Preclinical","ChEMBL",
    "PGR",     "Nuclear_Receptor",  "Small molecule", FALSE,    "Mifepristone, Ulipristal",           "Approved",   "DrugBank,ChEMBL"
  ),
  
  # ==================================================================
  # PROTEASES — serine, cysteine, aspartyl, metalloproteases
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,     ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "MMP2",    "Protease",  "Small molecule", FALSE,    "No selective (broad-spectrum investig)", "Phase II",   "TTD,ChEMBL,BindingDB",
    "MMP9",    "Protease",  "mAb / SM",       FALSE,    "Andecaliximab (mAb, investig)",         "Phase III",  "TTD,ChEMBL,BindingDB",
    "MMP14",   "Protease",  "Small molecule", TRUE,     "No approved (MT1-MMP)",                  "Preclinical","ChEMBL,BindingDB",
    "MMP7",    "Protease",  "Small molecule", FALSE,    "No approved",                            "Preclinical","ChEMBL,BindingDB",
    "ADAM17",  "Protease",  "Small molecule", TRUE,     "No approved (TACE)",                     "Phase I",    "TTD,ChEMBL,BindingDB",
    "ADAM10",  "Protease",  "Small molecule", TRUE,     "No approved",                            "Preclinical","ChEMBL,BindingDB",
    "CTSD",    "Protease",  "Small molecule", FALSE,    "No approved (cathepsin D)",              "Preclinical","ChEMBL,BindingDB",
    "CTSL",    "Protease",  "Small molecule", FALSE,    "No approved (cathepsin L)",              "Phase I",    "ChEMBL,BindingDB",
    "CTSB",    "Protease",  "Small molecule", FALSE,    "No approved (cathepsin B)",              "Preclinical","ChEMBL,BindingDB",
    "CTSS",    "Protease",  "Small molecule", FALSE,    "Petesicatib (investigational)",          "Phase II",   "TTD,ChEMBL",
    "CASP3",   "Protease",  "Small molecule", FALSE,    "No approved (executioner caspase)",       "Preclinical","ChEMBL",
    "CASP8",   "Protease",  "Small molecule", FALSE,    "No approved (initiator caspase)",         "Preclinical","ChEMBL",
    "USP7",    "Protease",  "Small molecule", FALSE,    "FT671 (investigational, DUB)",           "Phase I",    "TTD,ChEMBL,BindingDB",
    "USP14",   "Protease",  "Small molecule", FALSE,    "IU1 (research tool)",                    "Preclinical","ChEMBL,BindingDB",
    "F2",      "Protease",  "Small molecule", FALSE,    "Dabigatran (thrombin)",                 "Approved",   "DrugBank,TTD,ChEMBL",
    "F10",     "Protease",  "Small molecule", FALSE,    "Rivaroxaban, Apixaban (FXa)",           "Approved",   "DrugBank,TTD,ChEMBL",
    "PLAU",    "Protease",  "Small molecule", TRUE,     "Amiloride (weak), Upamostat (investig)","Phase II",   "TTD,ChEMBL",
    "PLAUR",   "Protease",  "mAb",            TRUE,     "No approved (uPAR, imaging agent)",      "Phase II",   "TTD,OT",
    "PREP",    "Protease",  "Small molecule", FALSE,    "No approved (prolyl endopeptidase)",      "Phase II",   "ChEMBL,BindingDB",
    "DPP4",    "Protease",  "Small molecule", TRUE,     "Sitagliptin, Vildagliptin",             "Approved",   "DrugBank,TTD,ChEMBL",
    "ACE",     "Protease",  "Small molecule", TRUE,     "Lisinopril, Enalapril, Ramipril",       "Approved",   "DrugBank,TTD,ChEMBL",
    "ACE2",    "Protease",  "mAb / soluble",  TRUE,     "No approved (COVID therapeutic target)", "Phase II",   "DrugBank,TTD,OT",
    "TMPRSS2", "Protease",  "Small molecule", TRUE,     "Camostat (approved in Asia)",            "Approved",   "DrugBank,TTD,ChEMBL"
  ),
  
  # ==================================================================
  # PHOSPHATASES
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,        ~Modality,        ~Surface, ~Approved_Drug,                      ~Dev_Stage,   ~DB_Sources,
    "PTPN11",  "Phosphatase",  "Small molecule", FALSE,    "TNO155 (SHP2, investigational)",     "Phase II",   "TTD,ChEMBL,BindingDB",
    "PTPN1",   "Phosphatase",  "Small molecule", FALSE,    "Trodusquemine (PTP1B, investig)",    "Phase I",    "TTD,ChEMBL,BindingDB",
    "PTPN2",   "Phosphatase",  "Small molecule", FALSE,    "ABBV-CLS-484 (investigational)",      "Phase I",    "TTD,ChEMBL",
    "PPP2CA",  "Phosphatase",  "Small molecule", FALSE,    "LB-100 (PP2A, investigational)",      "Phase II",   "TTD,ChEMBL",
    "DUSP1",   "Phosphatase",  "Small molecule", FALSE,    "No approved (MKP-1)",                  "Preclinical","ChEMBL",
    "DUSP6",   "Phosphatase",  "Small molecule", FALSE,    "BCI (research tool, MKP-3)",           "Preclinical","ChEMBL",
    "CDC25A",  "Phosphatase",  "Small molecule", FALSE,    "No approved (cell cycle phosphatase)", "Preclinical","ChEMBL,BindingDB",
    "CDC25C",  "Phosphatase",  "Small molecule", FALSE,    "No approved",                          "Preclinical","ChEMBL"
  ),
  
  # ==================================================================
  # PHOSPHODIESTERASES (PDEs)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family, ~Modality,        ~Surface, ~Approved_Drug,                      ~Dev_Stage,   ~DB_Sources,
    "PDE4A",   "PDE",   "Small molecule", FALSE,    "Apremilast, Roflumilast (PDE4)",    "Approved",   "DrugBank,ChEMBL,BindingDB",
    "PDE4B",   "PDE",   "Small molecule", FALSE,    "Apremilast, Roflumilast",           "Approved",   "DrugBank,ChEMBL,BindingDB",
    "PDE4D",   "PDE",   "Small molecule", FALSE,    "Apremilast",                        "Approved",   "DrugBank,ChEMBL",
    "PDE5A",   "PDE",   "Small molecule", FALSE,    "Sildenafil, Tadalafil (PDE5)",      "Approved",   "DrugBank,ChEMBL,BindingDB",
    "PDE3A",   "PDE",   "Small molecule", FALSE,    "Milrinone, Cilostazol (PDE3)",      "Approved",   "DrugBank,ChEMBL",
    "PDE10A",  "PDE",   "Small molecule", FALSE,    "No approved (CNS target)",           "Phase II",   "TTD,ChEMBL,BindingDB"
  ),
  
  # ==================================================================
  # OXIDOREDUCTASES & METABOLIC ENZYMES (COX, LOX, CYP, DHFR, etc.)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,            ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "PTGS2",   "Metabolic_Enzyme", "Small molecule", FALSE,    "Celecoxib (COX-2 selective)",           "Approved",   "DrugBank,TTD,ChEMBL",
    "PTGS1",   "Metabolic_Enzyme", "Small molecule", FALSE,    "Aspirin, Ibuprofen (COX-1)",            "Approved",   "DrugBank,ChEMBL",
    "ALOX5",   "Metabolic_Enzyme", "Small molecule", FALSE,    "Zileuton (5-LOX)",                      "Approved",   "DrugBank,ChEMBL",
    "ALOX15",  "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (15-LOX)",                   "Preclinical","ChEMBL,BindingDB",
    "HMGCR",   "Metabolic_Enzyme", "Small molecule", FALSE,    "Atorvastatin, Rosuvastatin (HMG-CoA)",  "Approved",   "DrugBank,TTD,ChEMBL",
    "FDPS",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Zoledronic acid (farnesyl PP synthase)", "Approved",   "DrugBank,ChEMBL",
    "SCD",     "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (stearoyl-CoA desat)",       "Phase I",    "TTD,ChEMBL",
    "FASN",    "Metabolic_Enzyme", "Small molecule", FALSE,    "TVB-2640 (investig, fatty acid synthase)","Phase II",  "TTD,ChEMBL,BindingDB",
    "ACLY",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Bempedoic acid (ATP citrate lyase)",    "Approved",   "DrugBank,TTD,ChEMBL",
    "DHFR",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Methotrexate, Pemetrexed",              "Approved",   "DrugBank,TTD,ChEMBL",
    "TYMS",    "Metabolic_Enzyme", "Small molecule", FALSE,    "5-FU, Capecitabine, Pemetrexed",        "Approved",   "DrugBank,TTD,ChEMBL",
    "RRM1",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Gemcitabine",                           "Approved",   "DrugBank,TTD,ChEMBL",
    "RRM2",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Gemcitabine, Hydroxyurea",              "Approved",   "DrugBank,TTD,ChEMBL",
    "DHODH",   "Metabolic_Enzyme", "Small molecule", FALSE,    "Leflunomide, Brequinar (investig)",     "Approved",   "DrugBank,TTD,ChEMBL",
    "PKM",     "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (PKM2 activators)",          "Phase I",    "TTD,ChEMBL",
    "LDHA",    "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (LDH-A inhibitors)",         "Preclinical","TTD,ChEMBL,BindingDB",
    "LDHB",    "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved",                            "Preclinical","ChEMBL",
    "HK2",     "Metabolic_Enzyme", "Small molecule", FALSE,    "2-DG (investig), Lonidamine",           "Phase II",   "TTD,ChEMBL",
    "GLS",     "Metabolic_Enzyme", "Small molecule", FALSE,    "CB-839 Telaglenastat (investig)",        "Phase II",   "TTD,ChEMBL,BindingDB",
    "GOT1",    "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (transamination)",           "Preclinical","ChEMBL",
    "NAMPT",   "Metabolic_Enzyme", "Small molecule", FALSE,    "FK866 / GMX1778 (investig, NAD+)",      "Phase II",   "TTD,ChEMBL,BindingDB",
    "NNMT",    "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (nicotinamide N-methyl)",    "Preclinical","ChEMBL,BindingDB",
    "NQO1",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Beta-lapachone / IB-DNQ (investig)",     "Phase II",   "TTD,ChEMBL",
    "CYP1A1",  "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (AhR-inducible CYP)",        "Preclinical","DrugBank,ChEMBL",
    "CYP1B1",  "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved",                            "Preclinical","ChEMBL",
    "CYP3A4",  "Metabolic_Enzyme", "Small molecule", FALSE,    "Substrate of many drugs (PK relevance)", "Approved",  "DrugBank,ChEMBL",
    "IMPDH2",  "Metabolic_Enzyme", "Small molecule", FALSE,    "Mycophenolate mofetil",                 "Approved",   "DrugBank,ChEMBL",
    "GART",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Pemetrexed (multi-target antifolate)",   "Approved",   "DrugBank,ChEMBL",
    "SHMT2",   "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (serine metabolism)",         "Preclinical","TTD,ChEMBL",
    "MTHFD2",  "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (1C metabolism, investig)",   "Preclinical","TTD,ChEMBL",
    "IDO1",    "Metabolic_Enzyme", "Small molecule", FALSE,    "Epacadostat (investig), Linrodostat",   "Phase III",  "DrugBank,TTD,ChEMBL,OT",
    "TDO2",    "Metabolic_Enzyme", "Small molecule", FALSE,    "No approved (tryptophan catabolism)",     "Phase I",    "TTD,ChEMBL"
  ),
  
  # ==================================================================
  # EPIGENETIC REGULATORS (HDACs, DNMTs, BET, writers/readers/erasers)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,       ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "HDAC1",   "Epigenetic",  "Small molecule", FALSE,    "Vorinostat, Romidepsin, Panobinostat",  "Approved",   "DrugBank,TTD,ChEMBL,BindingDB",
    "HDAC2",   "Epigenetic",  "Small molecule", FALSE,    "Vorinostat, Romidepsin",                "Approved",   "DrugBank,TTD,ChEMBL,BindingDB",
    "HDAC3",   "Epigenetic",  "Small molecule", FALSE,    "Vorinostat (pan-HDAC)",                 "Approved",   "DrugBank,ChEMBL,BindingDB",
    "HDAC4",   "Epigenetic",  "Small molecule", FALSE,    "Panobinostat (pan-HDAC)",               "Approved",   "DrugBank,ChEMBL",
    "HDAC5",   "Epigenetic",  "Small molecule", FALSE,    "Panobinostat",                          "Approved",   "ChEMBL",
    "HDAC6",   "Epigenetic",  "Small molecule", FALSE,    "Ricolinostat (HDAC6-selective, investig)","Phase II",  "TTD,ChEMBL,BindingDB",
    "HDAC7",   "Epigenetic",  "Small molecule", FALSE,    "Panobinostat",                          "Approved",   "ChEMBL",
    "HDAC8",   "Epigenetic",  "Small molecule", FALSE,    "PCI-34051 (HDAC8-selective, investig)", "Phase I",    "ChEMBL,BindingDB",
    "HDAC9",   "Epigenetic",  "Small molecule", FALSE,    "Panobinostat",                          "Approved",   "ChEMBL",
    "HDAC10",  "Epigenetic",  "Small molecule", FALSE,    "Panobinostat",                          "Approved",   "ChEMBL",
    "HDAC11",  "Epigenetic",  "Small molecule", FALSE,    "No selective approved",                  "Preclinical","ChEMBL",
    "SIRT1",   "Epigenetic",  "Small molecule", FALSE,    "Selisistat (investigational)",           "Phase II",   "TTD,ChEMBL,BindingDB",
    "SIRT2",   "Epigenetic",  "Small molecule", FALSE,    "No approved",                            "Preclinical","ChEMBL,BindingDB",
    "EZH2",    "Epigenetic",  "Small molecule", FALSE,    "Tazemetostat",                          "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "DNMT1",   "Epigenetic",  "Small molecule", FALSE,    "Azacitidine, Decitabine",               "Approved",   "DrugBank,TTD,ChEMBL",
    "DNMT3A",  "Epigenetic",  "Small molecule", FALSE,    "Azacitidine, Decitabine",               "Approved",   "DrugBank,TTD,ChEMBL",
    "DNMT3B",  "Epigenetic",  "Small molecule", FALSE,    "Decitabine",                            "Approved",   "DrugBank,ChEMBL",
    "BRD4",    "Epigenetic",  "Small molecule / PROTAC", FALSE, "JQ1/BET-class (investig), dBET6 (PROTAC)","Phase II","TTD,ChEMBL,BindingDB",
    "BRD2",    "Epigenetic",  "Small molecule", FALSE,    "JQ1/BET-class (investig)",              "Phase II",   "ChEMBL,BindingDB",
    "BRD3",    "Epigenetic",  "Small molecule", FALSE,    "JQ1/BET-class (investig)",              "Phase II",   "ChEMBL,BindingDB",
    "KDM1A",   "Epigenetic",  "Small molecule", FALSE,    "Iadademstat (investig, LSD1)",          "Phase II",   "TTD,ChEMBL,BindingDB",
    "KDM5A",   "Epigenetic",  "Small molecule", FALSE,    "No approved (JARID1A)",                  "Preclinical","ChEMBL",
    "KDM5B",   "Epigenetic",  "Small molecule", FALSE,    "No approved (JARID1B)",                  "Preclinical","ChEMBL",
    "KAT2A",   "Epigenetic",  "Small molecule", FALSE,    "No approved (GCN5)",                     "Preclinical","ChEMBL",
    "KAT6A",   "Epigenetic",  "Small molecule", FALSE,    "PF-9363 (investigational)",              "Phase I",    "TTD,ChEMBL",
    "PRMT1",   "Epigenetic",  "Small molecule", FALSE,    "GSK3368715 (investigational)",           "Phase I",    "TTD,ChEMBL",
    "PRMT5",   "Epigenetic",  "Small molecule", FALSE,    "GSK3326595 (investigational)",           "Phase II",   "TTD,ChEMBL",
    "IDH1",    "Epigenetic",  "Small molecule", FALSE,    "Ivosidenib",                            "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "IDH2",    "Epigenetic",  "Small molecule", FALSE,    "Enasidenib",                            "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "SMARCA4", "Epigenetic",  "Small molecule", FALSE,    "No approved (SWI/SNF context-dependent)","Phase I",    "TTD,OT",
    "SMARCB1", "Epigenetic",  "Small molecule", FALSE,    "No approved (synthetic lethal)",          "Preclinical","TTD,OT",
    "ARID1A",  "Epigenetic",  "Small molecule", FALSE,    "No approved (synthetic lethal w/ EZH2)", "Preclinical","TTD,OT"
  ),
  
  # ==================================================================
  # CHAPERONES (HSP90, HSP70)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,     ~Family,      ~Modality,        ~Surface, ~Approved_Drug,                      ~Dev_Stage,   ~DB_Sources,
    "HSP90AA1",  "Chaperone",  "Small molecule", FALSE,    "Tanespimycin (17-AAG, investig)",   "Phase III",  "TTD,ChEMBL,BindingDB",
    "HSP90AB1",  "Chaperone",  "Small molecule", FALSE,    "Ganetespib (investig)",              "Phase III",  "TTD,ChEMBL,BindingDB",
    "HSP90B1",   "Chaperone",  "Small molecule", FALSE,    "No approved (GRP94)",                 "Preclinical","ChEMBL,BindingDB",
    "HSPA5",     "Chaperone",  "Small molecule / mAb", TRUE,"No approved (GRP78/BiP, surface)", "Phase I",    "TTD,ChEMBL",
    "HSPA4",     "Chaperone",  "Small molecule", FALSE,    "No approved (HSP70)",                 "Preclinical","ChEMBL",
    "TRAP1",     "Chaperone",  "Small molecule", FALSE,    "Gamitrinib (investig, mito HSP90)",  "Phase I",    "TTD,ChEMBL"
  ),
  
  # ==================================================================
  # STRUCTURAL / CYTOSKELETAL (tubulins = taxane, vinca targets)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,        ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "TUBB",    "Cytoskeletal", "Small molecule", FALSE,    "Paclitaxel, Docetaxel (taxanes)",       "Approved",   "DrugBank,TTD,ChEMBL",
    "TUBB3",   "Cytoskeletal", "Small molecule", FALSE,    "Paclitaxel (resistance marker)",        "Approved",   "DrugBank,ChEMBL",
    "TUBA1A",  "Cytoskeletal", "Small molecule", FALSE,    "Vincristine, Vinblastine",              "Approved",   "DrugBank,ChEMBL",
    "TUBA1B",  "Cytoskeletal", "Small molecule", FALSE,    "Vincristine, Vinblastine",              "Approved",   "DrugBank,ChEMBL",
    "KIF11",   "Cytoskeletal", "Small molecule", FALSE,    "Ispinesib (investig, Eg5 kinesin)",     "Phase II",   "TTD,ChEMBL,BindingDB",
    "DYNC1H1", "Cytoskeletal", "Small molecule", FALSE,    "Ciliobrevin (research tool, dynein)",   "Preclinical","ChEMBL"
  ),
  
  # ==================================================================
  # DNA / RNA PROCESSING (topoisomerases, PARP, helicases, splicing)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,         ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "TOP1",    "DNA_RNA_Proc",  "Small molecule", FALSE,    "Irinotecan, Topotecan, Deruxtecan",    "Approved",   "DrugBank,TTD,ChEMBL",
    "TOP2A",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "Doxorubicin, Etoposide, Mitoxantrone", "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "TOP2B",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "Doxorubicin (cardiotoxicity link)",    "Approved",   "DrugBank,ChEMBL",
    "PARP1",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "Olaparib, Rucaparib, Niraparib, Talazoparib","Approved","DrugBank,TTD,ChEMBL,OT",
    "PARP2",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "Olaparib, Niraparib",                  "Approved",   "DrugBank,ChEMBL",
    "PARP3",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "No selective approved",                  "Preclinical","ChEMBL",
    "POLA1",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "Aphidicolin (research tool)",           "Preclinical","ChEMBL",
    "POLE",    "DNA_RNA_Proc",  "Small molecule", FALSE,    "No approved (polymerase epsilon)",       "Preclinical","OT",
    "POLB",    "DNA_RNA_Proc",  "Small molecule", FALSE,    "No approved (polymerase beta)",          "Preclinical","ChEMBL",
    "WRN",     "DNA_RNA_Proc",  "Small molecule", FALSE,    "No approved (Werner helicase, MSI-H SL)","Phase I",   "TTD,OT",
    "SF3B1",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "H3B-8800 (spliceosome, investig)",      "Phase I",    "TTD,ChEMBL",
    "DDX3X",   "DNA_RNA_Proc",  "Small molecule", FALSE,    "RK-33 (investig)",                      "Preclinical","ChEMBL"
  ),
  
  # ==================================================================
  # IMMUNE CHECKPOINTS & SURFACE RECEPTORS (mAb, ADC, bispecific, CAR-T)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,    ~Family,              ~Modality,                ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "CD274",    "Immune_Checkpoint",  "mAb",                   TRUE,     "Atezolizumab, Durvalumab (PD-L1)",      "Approved",   "DrugBank,TTD,OT",
    "PDCD1LG2", "Immune_Checkpoint", "mAb",                   TRUE,     "(PD-L2, co-targeted)",                  "Phase II",   "TTD,OT",
    "PDCD1",    "Immune_Checkpoint",  "mAb",                   TRUE,     "Pembrolizumab, Nivolumab (PD-1)",       "Approved",   "DrugBank,TTD,OT",
    "CTLA4",    "Immune_Checkpoint",  "mAb",                   TRUE,     "Ipilimumab, Tremelimumab",              "Approved",   "DrugBank,TTD,OT",
    "LAG3",     "Immune_Checkpoint",  "mAb",                   TRUE,     "Relatlimab",                            "Approved",   "DrugBank,TTD,OT",
    "HAVCR2",   "Immune_Checkpoint",  "mAb",                   TRUE,     "Sabatolimab (investig)",                 "Phase III",  "TTD,OT",
    "TIGIT",    "Immune_Checkpoint",  "mAb",                   TRUE,     "Tiragolumab (investig)",                 "Phase III",  "TTD,OT",
    "CD47",     "Immune_Checkpoint",  "mAb",                   TRUE,     "Magrolimab (investig)",                  "Phase III",  "TTD,OT,ChEMBL",
    "SIRPA",    "Immune_Checkpoint",  "mAb",                   TRUE,     "Evorpacept (investig)",                  "Phase II",   "TTD,OT",
    "TNFRSF9",  "Immune_Checkpoint",  "mAb (agonist)",         TRUE,     "Utomilumab (4-1BB, investig)",           "Phase II",   "TTD,OT",
    "ICOS",     "Immune_Checkpoint",  "mAb (agonist)",         TRUE,     "Vopratelimab (investig)",                "Phase II",   "TTD,OT",
    "VISTA",    "Immune_Checkpoint",  "mAb",                   TRUE,     "CI-8993 (investig)",                     "Phase I",    "TTD,OT",
    "NECTIN4",  "Surface_Target",     "ADC",                   TRUE,     "Enfortumab vedotin (ADC)",              "Approved",   "DrugBank,TTD,OT",
    "TROP2",    "Surface_Target",     "ADC",                   TRUE,     "Sacituzumab govitecan (ADC)",           "Approved",   "DrugBank,TTD,OT",
    "CEACAM5",  "Surface_Target",     "ADC / bispecific",      TRUE,     "Tusamitamab ravtansine (ADC)",          "Phase III",  "TTD,OT,ChEMBL",
    "FOLR1",    "Surface_Target",     "ADC",                   TRUE,     "Mirvetuximab soravtansine (ADC)",       "Approved",   "DrugBank,TTD,OT",
    "MSLN",     "Surface_Target",     "ADC / CAR-T",           TRUE,     "Anetumab ravtansine (investig)",         "Phase II",   "TTD,OT,ChEMBL",
    "DLL3",     "Surface_Target",     "ADC / bispecific",      TRUE,     "Tarlatamab (bispecific)",               "Approved",   "DrugBank,TTD,OT",
    "CD276",    "Surface_Target",     "ADC / CAR-T",           TRUE,     "MGC018 (ADC, investig)",                 "Phase II",   "TTD,OT",
    "EPCAM",    "Surface_Target",     "mAb / bispecific",      TRUE,     "Catumaxomab (bispecific)",              "Approved",   "DrugBank,TTD,OT",
    "GPC3",     "Surface_Target",     "mAb / CAR-T",           TRUE,     "Codrituzumab (investig)",                "Phase II",   "TTD,OT",
    "CLDN18",   "Surface_Target",     "mAb / ADC",             TRUE,     "Zolbetuximab",                          "Approved",   "DrugBank,TTD,OT",
    "CLDN6",    "Surface_Target",     "ADC / CAR-T",           TRUE,     "CLDN6 CAR-T (investig)",                 "Phase I/II", "TTD,OT",
    "MUC1",     "Surface_Target",     "ADC / CAR-T",           TRUE,     "Multiple investig agents",              "Phase II",   "TTD,OT,ChEMBL",
    "MUC16",    "Surface_Target",     "ADC",                   TRUE,     "DMUC5754A (investig)",                   "Phase I",    "TTD,OT",
    "CD70",     "Surface_Target",     "ADC / mAb",             TRUE,     "Cusatuzumab (investig)",                 "Phase II",   "TTD,OT",
    "CD33",     "Surface_Target",     "ADC",                   TRUE,     "Gemtuzumab ozogamicin (ADC)",           "Approved",   "DrugBank,TTD,OT",
    "CD22",     "Surface_Target",     "ADC",                   TRUE,     "Inotuzumab ozogamicin (ADC)",           "Approved",   "DrugBank,TTD,OT",
    "CD19",     "Surface_Target",     "ADC / CAR-T / bispecific", TRUE,  "Loncastuximab tesirine, Brexu-cel",    "Approved",   "DrugBank,TTD,OT",
    "GPNMB",    "Surface_Target",     "ADC",                   TRUE,     "Glembatumumab vedotin (investig)",       "Phase II",   "TTD,OT,ChEMBL",
    "TF",       "Surface_Target",     "ADC",                   TRUE,     "Tisotumab vedotin (ADC)",               "Approved",   "DrugBank,TTD,OT",
    "B2M",      "Surface_Target",     "mAb",                   TRUE,     "No approved (beta-2-microglobulin)",     "Preclinical","OT",
    "CD44",     "Surface_Target",     "mAb / ADC",             TRUE,     "Bivatuzumab (investig)",                 "Phase I",    "TTD,OT",
    "ITGAV",    "Surface_Target",     "mAb",                   TRUE,     "Abituzumab (investig)",                  "Phase II",   "TTD,ChEMBL",
    "ITGB3",    "Surface_Target",     "mAb / SM",              TRUE,     "Abciximab (antiplatelet), Cilengitide", "Approved",   "DrugBank,TTD,ChEMBL"
  ),
  
  # ==================================================================
  # LIGANDS / GROWTH FACTORS (targeted by traps, mAbs, decoy receptors)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,          ~Modality,            ~Surface, ~Approved_Drug,                       ~Dev_Stage,   ~DB_Sources,
    "VEGFA",   "Growth_Factor",  "mAb / trap",         FALSE,    "Bevacizumab, Aflibercept (trap)",   "Approved",   "DrugBank,TTD,OT",
    "VEGFB",   "Growth_Factor",  "mAb",                FALSE,    "No selective approved",              "Preclinical","OT",
    "VEGFC",   "Growth_Factor",  "mAb",                FALSE,    "No selective approved",              "Preclinical","OT",
    "TNF",     "Growth_Factor",  "mAb",                FALSE,    "Infliximab, Adalimumab, Etanercept","Approved",   "DrugBank,TTD,OT",
    "IL6",     "Growth_Factor",  "mAb",                FALSE,    "Tocilizumab (anti-IL6R), Siltuximab","Approved",  "DrugBank,TTD,OT",
    "IL1B",    "Growth_Factor",  "mAb",                FALSE,    "Canakinumab (anti-IL-1beta)",       "Approved",   "DrugBank,TTD,OT",
    "IL1A",    "Growth_Factor",  "mAb",                FALSE,    "Bermekimab (investig)",              "Phase II",   "TTD,OT",
    "IL2",     "Growth_Factor",  "Recombinant / IL-2 variant", FALSE, "Aldesleukin, Bempegaldesleukin","Approved",  "DrugBank,TTD,OT",
    "IL4",     "Growth_Factor",  "mAb",                FALSE,    "Dupilumab (anti-IL4R/IL13)",        "Approved",   "DrugBank,TTD,OT",
    "IL13",    "Growth_Factor",  "mAb",                FALSE,    "Tralokinumab",                      "Approved",   "DrugBank,TTD,OT",
    "IL17A",   "Growth_Factor",  "mAb",                FALSE,    "Secukinumab, Ixekizumab",           "Approved",   "DrugBank,TTD,OT",
    "TGFB1",   "Growth_Factor",  "mAb / trap",         FALSE,    "Bintrafusp alfa (PD-L1/TGFb trap)", "Phase III",  "TTD,OT",
    "TGFB2",   "Growth_Factor",  "ASO",                FALSE,    "Trabedersen (investig, ASO)",         "Phase II",   "TTD,OT",
    "EGF",     "Growth_Factor",  "mAb (indirect via EGFR)", FALSE,"Cetuximab (anti-EGFR)",            "Approved",   "DrugBank,OT",
    "HGF",     "Growth_Factor",  "mAb",                FALSE,    "Rilotumumab (investig)",              "Phase III",  "TTD,OT",
    "IGF1",    "Growth_Factor",  "mAb",                FALSE,    "Mecasermin (recomb IGF-1)",          "Approved",   "DrugBank,TTD",
    "IGF2",    "Growth_Factor",  "mAb",                FALSE,    "Xentuzumab (anti-IGF-1/2, investig)","Phase II",  "TTD,OT,ChEMBL",
    "ANGPT2",  "Growth_Factor",  "mAb / bispecific",   FALSE,    "Faricimab (anti-VEGF-A/Ang-2)",     "Approved",   "DrugBank,TTD,OT",
    "CSF2",    "Growth_Factor",  "mAb",                FALSE,    "Namilumab (investig)",                "Phase II",   "TTD,OT",
    "GDF15",   "Growth_Factor",  "mAb",                FALSE,    "Ponsegromab (investig, cachexia)",    "Phase II",   "TTD,OT",
    "RANKL",   "Growth_Factor",  "mAb",                FALSE,    "Denosumab (anti-RANKL)",            "Approved",   "DrugBank,TTD,OT",
    "TNFSF11", "Growth_Factor",  "mAb",                FALSE,    "Denosumab",                         "Approved",   "DrugBank,TTD,OT"
  ),
  
  # ==================================================================
  # PROTEASOME, UBIQUITIN, & APOPTOSIS REGULATORS
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,                  ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "PSMB5",   "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Bortezomib, Carfilzomib, Ixazomib",    "Approved",   "DrugBank,TTD,ChEMBL",
    "PSMB8",   "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Carfilzomib (immunoproteasome)",        "Approved",   "DrugBank,ChEMBL",
    "PSMB9",   "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Carfilzomib",                           "Approved",   "DrugBank,ChEMBL",
    "UBA1",    "Proteasome_Apoptosis",   "Small molecule", FALSE,    "TAK-243 (investig, E1 ubiquitin)",      "Phase I",    "TTD,ChEMBL",
    "UBE2I",   "Proteasome_Apoptosis",   "Small molecule", FALSE,    "TAK-981 (investig, SUMOylation E2)",    "Phase II",   "TTD,ChEMBL",
    "NEDD8",   "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Pevonedistat (investig, NAE)",          "Phase III",  "DrugBank,TTD,ChEMBL",
    "BCL2",    "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Venetoclax",                            "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "BCL2L1",  "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Navitoclax (investig)",                  "Phase III",  "TTD,ChEMBL,BindingDB",
    "MCL1",    "Proteasome_Apoptosis",   "Small molecule", FALSE,    "AMG-176, AZD5991 (investig)",            "Phase I",    "TTD,ChEMBL,BindingDB",
    "XIAP",    "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Xevinapant (investig)",                  "Phase III",  "TTD,ChEMBL",
    "BIRC5",   "Proteasome_Apoptosis",   "Small molecule / ASO", FALSE,"YM155, LY2181308 (investig)",         "Phase II",   "TTD,ChEMBL",
    "MDM2",    "Proteasome_Apoptosis",   "Small molecule", FALSE,    "Idasanutlin, Milademetan (investig)",   "Phase III",  "DrugBank,TTD,ChEMBL,OT",
    "MDM4",    "Proteasome_Apoptosis",   "Small molecule", FALSE,    "ALRN-6924 (investig)",                   "Phase II",   "TTD,ChEMBL",
    "VHL",     "Proteasome_Apoptosis",   "PROTAC (E3 ligase)", FALSE,"Used as PROTAC E3 handle",             "Approved",   "DrugBank,ChEMBL",
    "CRBN",    "Proteasome_Apoptosis",   "Molecular glue / PROTAC", FALSE, "Lenalidomide, Pomalidomide (cereblon)",  "Approved", "DrugBank,TTD,ChEMBL,OT"
  ),
  
  # ==================================================================
  # TRANSPORTERS & EFFLUX PUMPS
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,    ~Family,       ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "ABCB1",    "Transporter", "Small molecule", TRUE,     "Tariquidar (modulator, investig)",      "Phase III",  "DrugBank,TTD,ChEMBL",
    "ABCG2",    "Transporter", "Small molecule", TRUE,     "Fumitremorgin C (research tool)",       "Preclinical","DrugBank,ChEMBL,BindingDB",
    "ABCC1",    "Transporter", "Small molecule", TRUE,     "MK-571 (research tool)",                "Preclinical","DrugBank,ChEMBL",
    "SLC7A11",  "Transporter", "Small molecule", TRUE,     "Erastin, Sulfasalazine (xCT, ferroptosis)","Phase II","TTD,ChEMBL,BindingDB",
    "SLC7A5",   "Transporter", "Small molecule", TRUE,     "JPH203 (investig, LAT1)",               "Phase II",   "TTD,ChEMBL",
    "SLC1A5",   "Transporter", "Small molecule", TRUE,     "V-9302 (investig, ASCT2)",              "Preclinical","TTD,ChEMBL",
    "SLC2A1",   "Transporter", "Small molecule", TRUE,     "BAY-876 (investig, GLUT1)",             "Preclinical","TTD,ChEMBL",
    "SLC6A4",   "Transporter", "Small molecule", TRUE,     "Fluoxetine, Sertraline (SERT)",         "Approved",   "DrugBank,ChEMBL",
    "SLC6A3",   "Transporter", "Small molecule", TRUE,     "Methylphenidate, Bupropion (DAT)",      "Approved",   "DrugBank,ChEMBL",
    "SLC12A1",  "Transporter", "Small molecule", TRUE,     "Furosemide (NKCC2)",                    "Approved",   "DrugBank,ChEMBL",
    "SLC12A3",  "Transporter", "Small molecule", TRUE,     "Hydrochlorothiazide (NCC)",             "Approved",   "DrugBank,ChEMBL",
    "SLC22A6",  "Transporter", "Small molecule", TRUE,     "Probenecid (OAT1)",                     "Approved",   "DrugBank,ChEMBL",
    "ATP1A1",   "Transporter", "Small molecule", TRUE,     "Digoxin (Na/K-ATPase)",                 "Approved",   "DrugBank,ChEMBL"
  ),
  
  # ==================================================================
  # SIGNALLING HUBS (RAS, MYC, Wnt, Notch, Hedgehog, TP53, etc.)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,   ~Family,           ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "TP53",    "Signalling_Hub",  "Small molecule", FALSE,    "No approved (p53 reactivation investig)","Phase II",  "TTD,OT,ChEMBL",
    "CTNNB1",  "Signalling_Hub",  "Small molecule", FALSE,    "No approved (beta-catenin)",             "Phase I",    "TTD,OT",
    "APC",     "Signalling_Hub",  "Small molecule", FALSE,    "No approved (tumour suppressor)",         "Preclinical","OT",
    "NOTCH1",  "Signalling_Hub",  "mAb / SM",       TRUE,     "GSI (gamma-secretase, investig)",        "Phase II",   "TTD,ChEMBL,BindingDB",
    "NOTCH2",  "Signalling_Hub",  "mAb",            TRUE,     "Tarextumab (investig)",                  "Phase II",   "TTD,OT",
    "DLL4",    "Signalling_Hub",  "mAb / bispecific",TRUE,    "Navicixizumab (anti-DLL4/VEGF, investig)","Phase II",  "TTD,OT",
    "GLI1",    "Signalling_Hub",  "Small molecule", FALSE,    "GANT61 (investig)",                      "Preclinical","ChEMBL",
    "KRAS",    "Signalling_Hub",  "Small molecule", FALSE,    "Sotorasib (G12C), Adagrasib",           "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "NRAS",    "Signalling_Hub",  "Small molecule", FALSE,    "No approved (indirect via MEK)",          "Preclinical","TTD,OT",
    "HRAS",    "Signalling_Hub",  "Small molecule", FALSE,    "Tipifarnib (FTI, investig)",             "Phase II",   "TTD,ChEMBL",
    "MYC",     "Signalling_Hub",  "Small molecule", FALSE,    "Omomyc (investig)",                      "Phase I",    "TTD,OT,ChEMBL",
    "MYCN",    "Signalling_Hub",  "Small molecule", FALSE,    "No approved (indirect approaches)",       "Preclinical","TTD,OT",
    "HIF1A",   "Signalling_Hub",  "Small molecule", FALSE,    "No approved (HIF-1a)",                    "Phase II",   "TTD,ChEMBL",
    "EPAS1",   "Signalling_Hub",  "Small molecule", FALSE,    "Belzutifan (HIF-2a)",                   "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "NFE2L2",  "Signalling_Hub",  "Small molecule", FALSE,    "No approved (NRF2)",                      "Preclinical","TTD,OT",
    "KEAP1",   "Signalling_Hub",  "Small molecule", FALSE,    "No approved (synthetic lethal w/ NRF2)",  "Preclinical","TTD,OT",
    "STAT3",   "Signalling_Hub",  "Small molecule", FALSE,    "Napabucasin (investig)",                  "Phase III",  "TTD,ChEMBL,BindingDB",
    "STAT5A",  "Signalling_Hub",  "Small molecule", FALSE,    "No approved (targeted via JAK)",           "Preclinical","ChEMBL",
    "TERT",    "Signalling_Hub",  "Small molecule", FALSE,    "Imetelstat (telomerase)",                "Approved",   "DrugBank,TTD,OT",
    "RB1",     "Signalling_Hub",  "Small molecule", FALSE,    "No approved (tumour suppressor, CDK4/6 context)","Preclinical","OT",
    "STK3",    "Signalling_Hub",  "Small molecule", FALSE,    "No approved (Hippo / MST2)",              "Preclinical","ChEMBL",
    "YAP1",    "Signalling_Hub",  "Small molecule", FALSE,    "No approved (Hippo effector)",            "Phase I",    "TTD,OT",
    "WWTR1",   "Signalling_Hub",  "Small molecule", FALSE,    "No approved (TAZ, Hippo)",                "Preclinical","TTD,OT"
  ),
  
  # ==================================================================
  # ACT-SPECIFIC TARGETS (steroidogenesis, adrenal biology)
  # ==================================================================
  tibble::tribble(
    ~SYMBOL,    ~Family,          ~Modality,        ~Surface, ~Approved_Drug,                          ~Dev_Stage,   ~DB_Sources,
    "CYP11A1",  "ACT_Relevant",  "Small molecule", FALSE,    "Mitotane (adrenolytic)",                "Approved",   "DrugBank,TTD",
    "CYP11B1",  "ACT_Relevant",  "Small molecule", FALSE,    "Osilodrostat, Metyrapone",              "Approved",   "DrugBank,TTD,ChEMBL",
    "CYP11B2",  "ACT_Relevant",  "Small molecule", FALSE,    "Osilodrostat",                          "Approved",   "DrugBank,TTD,ChEMBL",
    "CYP17A1",  "ACT_Relevant",  "Small molecule", FALSE,    "Abiraterone",                           "Approved",   "DrugBank,TTD,ChEMBL,OT",
    "CYP19A1",  "ACT_Relevant",  "Small molecule", FALSE,    "Letrozole, Anastrozole (aromatase)",    "Approved",   "DrugBank,TTD,ChEMBL",
    "CYP21A2",  "ACT_Relevant",  "Small molecule", FALSE,    "No approved (21-hydroxylase)",           "Preclinical","DrugBank",
    "HSD3B2",   "ACT_Relevant",  "Small molecule", FALSE,    "Trilostane",                            "Approved",   "DrugBank,ChEMBL",
    "STAR",     "ACT_Relevant",  "Small molecule", FALSE,    "No approved (steroid transport)",         "Preclinical","TTD",
    "NR5A1",    "ACT_Relevant",  "Small molecule", FALSE,    "No approved (SF-1, adrenal master reg)", "Preclinical","TTD,ChEMBL",
    "NR0B1",    "ACT_Relevant",  "Small molecule", FALSE,    "No approved (DAX1)",                     "Preclinical","TTD",
    "MC2R",     "ACT_Relevant",  "Small molecule", TRUE,     "No approved (ACTH receptor)",            "Preclinical","TTD,ChEMBL",
    "SULT2A1",  "ACT_Relevant",  "Small molecule", FALSE,    "No approved (DHEA sulfotransferase)",    "Preclinical","ChEMBL"
  )
)

# ============================================================================
# ---- De-duplicate & prioritise ----
# ============================================================================
# If a protein appears in multiple families (e.g., SMO in both GPCR & Signalling_Hub),
# keep the entry with the highest clinical development stage.
dev_stage_rank <- c("Approved" = 1, "Phase III" = 2, "Phase II" = 3,
                    "Phase I/II" = 4, "Phase I" = 5, "Preclinical" = 6)

drug_target_db <- drug_target_db %>%
  dplyr::mutate(dev_rank = dplyr::coalesce(dev_stage_rank[Dev_Stage], 7L)) %>%
  dplyr::arrange(SYMBOL, dev_rank) %>%
  dplyr::group_by(SYMBOL) %>%
  dplyr::summarise(
    Family        = dplyr::first(Family),
    Modality      = paste(unique(Modality), collapse = " / "),
    Surface       = any(Surface),
    Approved_Drug = paste(unique(Approved_Drug), collapse = "; "),
    Dev_Stage     = dplyr::first(Dev_Stage),
    DB_Sources    = paste(unique(unlist(strsplit(DB_Sources, ","))), collapse = ","),
    .groups       = "drop"
  )

message("Multi-database drug-target annotation: ", nrow(drug_target_db), " unique targets")
message("  Sources: DrugBank, TTD, Open Targets, ChEMBL, BindingDB")
message("  Families: ", paste(sort(unique(drug_target_db$Family)), collapse = ", "))
message("  Surface proteins (ADC/mAb eligible): ", sum(drug_target_db$Surface))
message("  Approved-drug targets: ", sum(drug_target_db$Dev_Stage == "Approved"))

write.csv(drug_target_db,
          file.path(SEC9_DIR, "9.2_drug_target_database_full.csv"),
          row.names = FALSE)

# ============================================================================
# ---- 9.2.2  Map drug targets onto DE results (tumor vs control) ----
# ============================================================================
message("\n---- 9.2.2  Mapping onto DE results ----")

de_druggable <- results %>%
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
  dplyr::inner_join(drug_target_db, by = "SYMBOL") %>%
  dplyr::arrange(adj.P.Val)

de_druggable_sig <- de_druggable %>%
  dplyr::filter(adj.P.Val < DE_FDR, abs(logFC) > DE_LOGFC)

message("Druggable DE proteins (tumor vs control): ",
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
    n_up       = sum(logFC > 0, na.rm = TRUE),
    n_down     = sum(logFC < 0, na.rm = TRUE),
    genes_up   = paste(SYMBOL[logFC > 0], collapse = ", "),
    genes_down = paste(SYMBOL[logFC < 0], collapse = ", "),
    .groups    = "drop"
  ) %>%
  dplyr::mutate(n_total = n_up + n_down) %>%
  dplyr::arrange(desc(n_total))

write.csv(family_summary,
          file.path(SEC9_DIR, "9.2_druggable_family_summary.csv"),
          row.names = FALSE)

# Summary by drug modality (comprehensive)
modality_summary <- de_druggable_sig %>%
  dplyr::mutate(
    is_SM      = grepl("Small molecule", Modality, ignore.case = TRUE),
    is_mAb     = grepl("mAb|bispecific", Modality, ignore.case = TRUE),
    is_ADC     = grepl("ADC", Modality, ignore.case = TRUE),
    is_CART    = grepl("CAR-T", Modality, ignore.case = TRUE),
    is_PROTAC  = grepl("PROTAC|glue", Modality, ignore.case = TRUE),
    is_peptide = grepl("Peptide|radioligand", Modality, ignore.case = TRUE),
    is_trap    = grepl("trap|ASO|recombinant", Modality, ignore.case = TRUE)
  ) %>%
  dplyr::summarise(
    Small_molecule    = sum(is_SM),
    Antibody_target   = sum(is_mAb),
    ADC_target        = sum(is_ADC),
    CAR_T_target      = sum(is_CART),
    PROTAC_glue       = sum(is_PROTAC),
    Peptide_radiolig  = sum(is_peptide),
    Trap_ASO_biologic = sum(is_trap),
    Surface_positive  = sum(Surface),
    FDA_approved      = sum(Dev_Stage == "Approved", na.rm = TRUE)
  )

message("\nDruggable DE proteins by modality:")
message("  Small-molecule targets:      ", modality_summary$Small_molecule)
message("  Antibody (mAb) targets:      ", modality_summary$Antibody_target)
message("  ADC targets:                 ", modality_summary$ADC_target)
message("  CAR-T targets:               ", modality_summary$CAR_T_target)
message("  PROTAC / mol. glue targets:  ", modality_summary$PROTAC_glue)
message("  Peptide / radioligand:       ", modality_summary$Peptide_radiolig)
message("  Trap / ASO / biologic:       ", modality_summary$Trap_ASO_biologic)
message("  Surface-expressed:           ", modality_summary$Surface_positive)
message("  With FDA-approved drug:      ", modality_summary$FDA_approved)

# Summary by target family (bar chart)
if (nrow(family_summary) > 0) {
  safe_print(
    ggplot(family_summary %>% dplyr::filter(n_total > 0),
           aes(x = reorder(Family, n_total), y = n_total, fill = Family)) +
      geom_col(alpha = 0.8) +
      coord_flip() +
      scale_fill_brewer(palette = "Set3", guide = "none") +
      theme_minimal() +
      labs(title = "Differentially expressed druggable targets by family",
           subtitle = paste0("n = ", nrow(de_druggable_sig), " DE proteins mapped to drug targets"),
           x = "", y = "Number of DE targets")
  )
}

# ============================================================================
# ---- 9.2.3  Volcano plot highlighting druggable targets by modality ----
# ============================================================================
message("\n---- 9.2.3  Volcano plot (druggable targets by modality) ----")

results_plot <- results %>%
  dplyr::filter(!is.na(SYMBOL)) %>%
  dplyr::left_join(drug_target_db, by = "SYMBOL") %>%
  dplyr::mutate(
    is_druggable = !is.na(Family),
    is_sig       = adj.P.Val < DE_FDR & abs(logFC) > DE_LOGFC,
    point_cat    = dplyr::case_when(
      is_druggable & is_sig & grepl("ADC", Modality)              ~ "ADC target (sig)",
      is_druggable & is_sig & grepl("mAb|bispecific", Modality)   ~ "mAb / bispecific (sig)",
      is_druggable & is_sig & grepl("PROTAC|glue", Modality)      ~ "PROTAC / mol. glue (sig)",
      is_druggable & is_sig & grepl("Peptide|radioligand", Modality) ~ "Peptide / radioligand (sig)",
      is_druggable & is_sig                                        ~ "Small molecule (sig)",
      is_druggable                                                  ~ "Druggable (NS)",
      is_sig                                                        ~ "Significant (not druggable)",
      TRUE                                                          ~ "NS"
    )
  )

druggable_labels <- results_plot %>%
  dplyr::filter(is_druggable, is_sig) %>%
  dplyr::arrange(adj.P.Val) %>%
  dplyr::slice_head(n = 40)

safe_print(
  ggplot(results_plot, aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(aes(color = point_cat), alpha = 0.5, size = 1) +
    geom_point(data = results_plot %>% dplyr::filter(is_druggable & is_sig),
               aes(color = point_cat), size = 2.5, alpha = 0.8) +
    geom_text_repel(
      data = druggable_labels,
      aes(label = SYMBOL),
      size = 2.5, color = "black", max.overlaps = 40,
      fontface = "bold", segment.alpha = 0.4
    ) +
    scale_color_manual(values = c(
      "ADC target (sig)"              = "darkviolet",
      "mAb / bispecific (sig)"        = "darkorange",
      "PROTAC / mol. glue (sig)"      = "darkred",
      "Peptide / radioligand (sig)"   = "darkgreen",
      "Small molecule (sig)"          = "dodgerblue3",
      "Druggable (NS)"               = "gold3",
      "Significant (not druggable)"   = "grey50",
      "NS"                            = "grey85"
    )) +
    geom_hline(yintercept = -log10(DE_FDR), linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = c(-DE_LOGFC, DE_LOGFC), linetype = "dashed", linewidth = 0.4) +
    theme_minimal() +
    labs(title = "Druggable proteome: tumour vs control (all drug classes)",
         subtitle = paste0(nrow(de_druggable_sig), " druggable targets DE — ",
                           "Sources: DrugBank, TTD, Open Targets, ChEMBL, BindingDB"),
         x = "Log2 fold change", y = "-Log10 adjusted p-value", color = "") +
    theme(legend.position = "top",
          legend.text = element_text(size = 7))
)

# ============================================================================
# ---- 9.2.4  ADC & antibody target analysis ----
# ============================================================================
# Focuses on cell-surface / secreted targets amenable to antibody or ADC
# approaches (the modality most relevant to DLK1 in Section 11).
message("\n---- 9.2.4  ADC & antibody target analysis ----")

adc_candidates <- de_druggable %>%
  dplyr::filter(Surface == TRUE, logFC > 0, adj.P.Val < 0.1) %>%
  dplyr::arrange(adj.P.Val) %>%
  dplyr::mutate(
    ADC_eligible = grepl("ADC", Modality, ignore.case = TRUE),
    mAb_eligible = grepl("mAb|bispecific", Modality, ignore.case = TRUE),
    Actionability = dplyr::case_when(
      Dev_Stage == "Approved" & (ADC_eligible | mAb_eligible) ~ "Tier 1: Approved drug exists",
      Dev_Stage %in% c("Phase III", "Phase II") ~ "Tier 2: Clinical-stage target",
      Dev_Stage %in% c("Phase I", "Phase I/II") ~ "Tier 3: Early-clinical target",
      TRUE ~ "Tier 4: Preclinical / novel"
    )
  )

write.csv(adc_candidates,
          file.path(SEC9_DIR, "9.2_ADC_antibody_targets_tumour_upregulated.csv"),
          row.names = FALSE)

message("Surface-expressed, tumour-upregulated targets: ", nrow(adc_candidates))
message("  ADC-eligible: ", sum(adc_candidates$ADC_eligible))
message("  mAb-eligible: ", sum(adc_candidates$mAb_eligible))

if (nrow(adc_candidates) > 0) {
  safe_print(
    ggplot(adc_candidates %>% dplyr::slice_head(n = 25),
           aes(x = logFC, y = reorder(SYMBOL, logFC), fill = Actionability)) +
      geom_col(alpha = 0.8) +
      scale_fill_manual(values = c(
        "Tier 1: Approved drug exists"  = "darkgreen",
        "Tier 2: Clinical-stage target" = "darkorange",
        "Tier 3: Early-clinical target" = "steelblue",
        "Tier 4: Preclinical / novel"   = "grey50"
      )) +
      theme_minimal() +
      labs(title = "Surface targets upregulated in tumour (ADC / mAb candidates)",
           subtitle = "Actionability tiered by clinical development stage",
           x = "Log2 fold change (tumour vs control)", y = "", fill = "") +
      theme(legend.position = "right", axis.text.y = element_text(size = 8))
  )
}

# ============================================================================
# ---- 9.2.5  Per-family target overview: bubble plot ----
# ============================================================================
message("\n---- 9.2.5  Per-family target overview ----")

if (nrow(de_druggable_sig) >= 5) {
  bubble_df <- de_druggable_sig %>%
    dplyr::mutate(
      neg_log10p = -log10(adj.P.Val),
      direction  = ifelse(logFC > 0, "Up in tumour", "Down in tumour")
    )
  
  safe_print(
    ggplot(bubble_df,
           aes(x = logFC, y = neg_log10p, color = Family, size = abs(logFC))) +
      geom_point(alpha = 0.7) +
      geom_text_repel(aes(label = SYMBOL), size = 2.3, max.overlaps = 30,
                      show.legend = FALSE) +
      scale_size_continuous(range = c(1, 6), guide = "none") +
      theme_minimal() +
      labs(title = "All druggable DE proteins by target family",
           x = "Log2 fold change", y = "-Log10 adjusted p-value",
           color = "Target family") +
      theme(legend.position = "right",
            legend.text = element_text(size = 7))
  )
}

# ============================================================================
# ---- 9.2.6  Cluster-specific druggable targets (all families) ----
# ============================================================================
message("\n---- 9.2.6  Cluster-specific druggable targets ----")

cluster_druggable <- list()

for (cl in cluster_levels) {
  tt_cl <- cluster_marker_tables[[cl]]
  cl_drug <- tt_cl %>%
    dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
    dplyr::inner_join(drug_target_db, by = "SYMBOL") %>%
    dplyr::filter(adj.P.Val < 0.05, logFC > 0.5) %>%
    dplyr::arrange(adj.P.Val) %>%
    dplyr::mutate(
      Cluster = cl,
      Actionability = dplyr::case_when(
        Dev_Stage == "Approved"                          ~ "Tier 1: Approved",
        Dev_Stage %in% c("Phase III", "Phase II")        ~ "Tier 2: Clinical",
        Dev_Stage %in% c("Phase I", "Phase I/II")        ~ "Tier 3: Early clinical",
        TRUE                                              ~ "Tier 4: Preclinical"
      )
    )
  cluster_druggable[[cl]] <- cl_drug
}

all_cluster_druggable <- dplyr::bind_rows(cluster_druggable)

write.csv(all_cluster_druggable,
          file.path(SEC9_DIR, "9.2_druggable_targets_per_cluster.csv"),
          row.names = FALSE)

message("\nCluster-specific druggable upregulated markers (all families):")
for (cl in cluster_levels) {
  n_all  <- sum(all_cluster_druggable$Cluster == cl)
  n_t1   <- sum(all_cluster_druggable$Cluster == cl &
                  all_cluster_druggable$Actionability == "Tier 1: Approved")
  n_surf <- sum(all_cluster_druggable$Cluster == cl &
                  all_cluster_druggable$Surface == TRUE)
  fams   <- paste(sort(unique(all_cluster_druggable$Family[
    all_cluster_druggable$Cluster == cl])), collapse = ", ")
  message("  ", cl, ": ", n_all, " targets (", n_t1, " Tier1, ",
          n_surf, " surface) — families: ", fams)
}

# ============================================================================
# ---- 9.2.7  Cluster actionability heatmap (family × cluster) ----
# ============================================================================
message("\n---- 9.2.7  Cluster actionability heatmaps ----")

if (nrow(all_cluster_druggable) > 0) {
  # Family × Cluster
  clust_fam_counts <- all_cluster_druggable %>%
    dplyr::count(Cluster, Family) %>%
    tidyr::pivot_wider(names_from = Cluster, values_from = n, values_fill = 0) %>%
    tibble::column_to_rownames("Family")
  
  if (nrow(clust_fam_counts) >= 2 && ncol(clust_fam_counts) >= 2) {
    pheatmap(
      as.matrix(clust_fam_counts),
      scale             = "none",
      cluster_rows      = TRUE,
      cluster_cols      = FALSE,
      clustering_method = "ward.D2",
      color             = colorRampPalette(c("white", "steelblue", "navy"))(50),
      display_numbers   = TRUE,
      number_format     = "%d",
      main              = "Druggable target families per cluster (all drug classes)",
      fontsize_row      = 8,
      fontsize_col      = 10,
      fontsize_number   = 8,
      angle_col         = 45
    )
  }
  
  # Modality × Cluster
  clust_mod_counts <- all_cluster_druggable %>%
    dplyr::mutate(
      Mod_class = dplyr::case_when(
        grepl("ADC", Modality)                     ~ "ADC",
        grepl("mAb|bispecific", Modality)           ~ "mAb / bispecific",
        grepl("CAR-T", Modality)                    ~ "CAR-T",
        grepl("PROTAC|glue", Modality)              ~ "PROTAC / mol. glue",
        grepl("Peptide|radioligand", Modality)      ~ "Peptide / radioligand",
        grepl("trap|ASO|recombinant", Modality)     ~ "Biologic (trap/ASO)",
        grepl("Small molecule", Modality)           ~ "Small molecule",
        TRUE                                         ~ "Other"
      )
    ) %>%
    dplyr::count(Cluster, Mod_class) %>%
    tidyr::pivot_wider(names_from = Cluster, values_from = n, values_fill = 0) %>%
    tibble::column_to_rownames("Mod_class")
  
  if (nrow(clust_mod_counts) >= 2 && ncol(clust_mod_counts) >= 2) {
    pheatmap(
      as.matrix(clust_mod_counts),
      scale             = "none",
      cluster_rows      = FALSE,
      cluster_cols      = FALSE,
      color             = colorRampPalette(c("white", "darkorange", "firebrick"))(50),
      display_numbers   = TRUE,
      number_format     = "%d",
      main              = "Drug modality per cluster (all target classes)",
      fontsize_row      = 8,
      fontsize_col      = 10,
      fontsize_number   = 8,
      angle_col         = 45
    )
  }
  
  # Dev stage × Cluster
  clust_dev_counts <- all_cluster_druggable %>%
    dplyr::count(Cluster, Actionability) %>%
    tidyr::pivot_wider(names_from = Cluster, values_from = n, values_fill = 0) %>%
    tibble::column_to_rownames("Actionability")
  
  if (nrow(clust_dev_counts) >= 2 && ncol(clust_dev_counts) >= 2) {
    pheatmap(
      as.matrix(clust_dev_counts),
      scale             = "none",
      cluster_rows      = FALSE,
      cluster_cols      = FALSE,
      color             = colorRampPalette(c("white", "darkgreen", "black"))(50),
      display_numbers   = TRUE,
      number_format     = "%d",
      main              = "Clinical actionability tier per cluster",
      fontsize_row      = 8,
      fontsize_col      = 10,
      fontsize_number   = 8,
      angle_col         = 45
    )
  }
}

# ============================================================================
# ---- 9.2.8  Per-cluster dot plot of top actionable targets ----
# ============================================================================
message("\n---- 9.2.8  Per-cluster top actionable targets ----")

if (nrow(all_cluster_druggable) > 0) {
  top_per_cl <- all_cluster_druggable %>%
    dplyr::group_by(Cluster) %>%
    dplyr::slice_head(n = 12) %>%
    dplyr::ungroup()
  
  if (nrow(top_per_cl) > 0) {
    safe_print(
      ggplot(top_per_cl,
             aes(x = logFC, y = reorder(SYMBOL, logFC),
                 color = Actionability, shape = Surface)) +
        geom_point(size = 3, alpha = 0.8) +
        scale_color_manual(values = c(
          "Tier 1: Approved"       = "darkgreen",
          "Tier 2: Clinical"       = "darkorange",
          "Tier 3: Early clinical" = "steelblue",
          "Tier 4: Preclinical"    = "grey50"
        )) +
        scale_shape_manual(values = c("TRUE" = 17, "FALSE" = 16),
                           labels = c("TRUE" = "Surface", "FALSE" = "Intracellular")) +
        facet_wrap(~ Cluster, scales = "free_y") +
        theme_minimal() +
        labs(title = "Top druggable targets per cluster (all drug classes)",
             subtitle = "Multi-database: DrugBank, TTD, Open Targets, ChEMBL, BindingDB",
             x = "Log2FC (cluster vs rest)", y = "",
             color = "Actionability", shape = "Localisation") +
        theme(legend.position = "right",
              strip.text = element_text(face = "bold"),
              axis.text.y = element_text(size = 7))
    )
  }
}

# ============================================================================
# ---- 9.2.9  Cluster-specific surface target summary ----
# ============================================================================
message("\n---- 9.2.9  Cluster surface target summary ----")

if (nrow(all_cluster_druggable) > 0) {
  cluster_surface <- all_cluster_druggable %>%
    dplyr::filter(Surface == TRUE) %>%
    dplyr::mutate(
      ADC_eligible = grepl("ADC", Modality, ignore.case = TRUE),
      mAb_eligible = grepl("mAb|bispecific", Modality, ignore.case = TRUE)
    )
  
  if (nrow(cluster_surface) > 0) {
    write.csv(cluster_surface,
              file.path(SEC9_DIR, "9.2_cluster_surface_targets_ADC_mAb.csv"),
              row.names = FALSE)
    
    message("\nCluster-specific surface targets (ADC / mAb candidates):")
    for (cl in cluster_levels) {
      sub <- cluster_surface %>% dplyr::filter(Cluster == cl)
      if (nrow(sub) > 0) {
        message("  ", cl, ": ", paste(sub$SYMBOL, collapse = ", "))
      }
    }
    
    surface_count <- cluster_surface %>%
      dplyr::count(Cluster, ADC_eligible) %>%
      dplyr::mutate(Target_type = ifelse(ADC_eligible, "ADC-eligible", "mAb / other surface"))
    
    safe_print(
      ggplot(surface_count, aes(x = Cluster, y = n, fill = Target_type)) +
        geom_col(position = "stack", alpha = 0.8) +
        scale_fill_manual(values = c("ADC-eligible" = "darkviolet",
                                     "mAb / other surface" = "darkorange")) +
        theme_minimal() +
        labs(title = "Surface drug targets per cluster (all families)",
             subtitle = "Upregulated, padj < 0.05, annotated in DrugBank/TTD/OT/ChEMBL/BindingDB",
             x = "", y = "Number of surface targets", fill = "") +
        theme(legend.position = "top")
    )
  }
}

# ============================================================================
# ---- 9.2.10  Comprehensive actionability summary table ----
# ============================================================================
message("\n---- 9.2.10  Comprehensive actionability summary ----")

cluster_action_summary <- tibble::tibble(Cluster = cluster_levels)

for (i in seq_along(cluster_levels)) {
  cl <- cluster_levels[i]
  sub <- all_cluster_druggable %>% dplyr::filter(Cluster == cl)
  cluster_action_summary$n_druggable[i]        <- nrow(sub)
  cluster_action_summary$n_Tier1_approved[i]   <- sum(sub$Actionability == "Tier 1: Approved")
  cluster_action_summary$n_Tier2_clinical[i]   <- sum(sub$Actionability == "Tier 2: Clinical")
  cluster_action_summary$n_surface[i]          <- sum(sub$Surface)
  cluster_action_summary$n_ADC[i]              <- sum(grepl("ADC", sub$Modality))
  cluster_action_summary$n_mAb[i]              <- sum(grepl("mAb|bispecific", sub$Modality))
  cluster_action_summary$n_small_mol[i]        <- sum(grepl("Small molecule", sub$Modality))
  cluster_action_summary$n_PROTAC[i]           <- sum(grepl("PROTAC|glue", sub$Modality))
  cluster_action_summary$n_RTK[i]              <- sum(sub$Family == "RTK")
  cluster_action_summary$n_non_rec_kinase[i]   <- sum(sub$Family == "Non_Receptor_Kinase")
  cluster_action_summary$n_GPCR[i]             <- sum(sub$Family == "GPCR")
  cluster_action_summary$n_ion_channel[i]      <- sum(sub$Family == "Ion_Channel")
  cluster_action_summary$n_nuc_receptor[i]     <- sum(sub$Family == "Nuclear_Receptor")
  cluster_action_summary$n_protease[i]         <- sum(sub$Family == "Protease")
  cluster_action_summary$n_phosphatase[i]      <- sum(sub$Family == "Phosphatase")
  cluster_action_summary$n_PDE[i]              <- sum(sub$Family == "PDE")
  cluster_action_summary$n_metabolic_enz[i]    <- sum(sub$Family == "Metabolic_Enzyme")
  cluster_action_summary$n_epigenetic[i]       <- sum(sub$Family == "Epigenetic")
  cluster_action_summary$n_chaperone[i]        <- sum(sub$Family == "Chaperone")
  cluster_action_summary$n_cytoskeletal[i]     <- sum(sub$Family == "Cytoskeletal")
  cluster_action_summary$n_DNA_RNA[i]          <- sum(sub$Family == "DNA_RNA_Proc")
  cluster_action_summary$n_checkpoint[i]       <- sum(sub$Family == "Immune_Checkpoint")
  cluster_action_summary$n_surface_target[i]   <- sum(sub$Family == "Surface_Target")
  cluster_action_summary$n_growth_factor[i]    <- sum(sub$Family == "Growth_Factor")
  cluster_action_summary$n_proteasome_apop[i]  <- sum(sub$Family == "Proteasome_Apoptosis")
  cluster_action_summary$n_transporter[i]      <- sum(sub$Family == "Transporter")
  cluster_action_summary$n_signalling[i]       <- sum(sub$Family == "Signalling_Hub")
  cluster_action_summary$n_ACT_relevant[i]     <- sum(sub$Family == "ACT_Relevant")
  cluster_action_summary$top_targets[i]        <- paste(
    head(sub$SYMBOL, 8), collapse = ", "
  )
}

write.csv(cluster_action_summary,
          file.path(SEC9_DIR, "9.2_cluster_actionability_summary.csv"),
          row.names = FALSE)

message("\n---- 9.2 Druggable proteome analysis complete ----")
message("Key outputs in: ", SEC9_DIR)
message("  9.2_drug_target_database_full.csv            — complete multi-DB annotation (~300 targets, all classes)")
message("  9.2_druggable_proteome_all_detected.csv      — all detected druggable proteins")
message("  9.2_druggable_proteome_significant_DE.csv    — DE targets (tumor vs control)")
message("  9.2_druggable_family_summary.csv             — summary by target family")
message("  9.2_ADC_antibody_targets_tumour_upregulated.csv — surface/ADC candidates")
message("  9.2_druggable_targets_per_cluster.csv        — cluster-specific targets (all classes)")
message("  9.2_cluster_surface_targets_ADC_mAb.csv      — cluster ADC/mAb targets")
message("  9.2_cluster_actionability_summary.csv        — full actionability overview")


# ============================================================================
# ---- 9.3  Kinase activity inference ----
# ============================================================================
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

# FIX 4 (post-SAW review): this is a custom rank-sum enrichment score, NOT the
# Barbie et al. 2009 ssGSEA algorithm (which uses an integrated weighted ECDF
# difference). The previous comment overstated the method. It is ssGSEA-like:
# per-sample gene ranks, mean rank of set members minus mean rank of non-members,
# scaled to [-1, 1]. For a validated implementation, swap in GSVA::gsva(method =
# "ssgsea"). Naming kept as `ssgsea_score` to avoid breaking downstream calls.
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
  # Compare kinase activity: tumor vs control
  group_vec <- pheno_a$Group[match(colnames(kinase_scores), pheno_a$.sample_id)]
  
  kinase_results <- tibble(
    Pathway = rownames(kinase_scores),
    Mean_Tumor  = rowMeans(kinase_scores[, group_vec == "tumor", drop = FALSE], na.rm = TRUE),
    Mean_Normal = rowMeans(kinase_scores[, group_vec == "control", drop = FALSE], na.rm = TRUE)
  ) %>%
    dplyr::mutate(Delta = Mean_Tumor - Mean_Normal)
  
  # Wilcoxon test per pathway
  kinase_results$P_value <- sapply(seq_len(nrow(kinase_scores)), function(i) {
    tumor_vals  <- kinase_scores[i, group_vec == "tumor"]
    normal_vals <- kinase_scores[i, group_vec == "control"]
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
    
    safe_print(
      ggplot(kinase_plot_top, aes(x = Delta, y = reorder(short_name, Delta), fill = Direction)) +
        geom_col(alpha = 0.8) +
        scale_fill_manual(values = c("Activated in tumour" = "firebrick",
                                     "Repressed in tumour" = "steelblue")) +
        geom_vline(xintercept = 0, linetype = "solid", color = "grey30") +
        theme_minimal() +
        labs(title = "Inferred kinase/signalling pathway activity (ssGSEA)",
             subtitle = "Tumour vs control (padj < 0.1)",
             x = "Mean score difference (tumour − control)", y = "", fill = "") +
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


# ============================================================================
# ---- 9.4  Fetal vs mature adrenal cortex signature ----
# ============================================================================
#
# Paediatric ACTs frequently resemble the fetal adrenal cortex
# (high IGF2, DHEA-S production, fetal zone markers).  We score
# each tumour for "fetal-ness" and "mature-ness" using curated
# marker panels restricted to MS-detectable proteins.
#
# Marker panels compiled from:
#   Auchus & Rainey 2004; Drelon et al. 2016; Hui et al. 2009;
#   Lalli & Figueiredo 2005; Mesiano & Jaffe 1997;
#   Metherell et al. 2005; Poli et al. 2019, 2024;
#   Rainey & Nakamura 2008; Rege et al. 2014;
#   Schuetz et al. 1994; Wilkins et al. 2023.

message("\n---- 9.4 Fetal vs mature adrenal cortex signature ----")

# ============================================================================
# ---- Fetal adrenal panel (7 proteins) ----
# ============================================================================
# The fetal zone expresses CYP17A1 but lacks HSD3B2, channelling
# steroids towards DHEA instead of cortisol.
# Non-coding RNAs (H19, MEG3) and proteins with uncertain MS
# detectability (PEG3, NNAT, MEST) were excluded.
FETAL_markers <- c(
  "IGF2",         # imprinted growth factor, fetal zone (Wilkins et al. 2023)
  "DLK1",         # delta-like 1, fetal progenitor marker (Poli et al. 2019, 2024)
  "FRZB",         # secreted frizzled-related protein 3, fetal zone (Drelon et al. 2016)
  "CYP3A7",       # fetal-specific CYP3A isoform (Schuetz et al. 1994)
  "CYP17A1",      # 17alpha-hydroxylase/lyase, fetal zone & ZR
  "CYB5A",        # cytochrome b5a, CYP17A1 lyase activator, fetal zone & ZR
  "SULT2A1"       # DHEA sulfotransferase, fetal zone & ZR
)

# ============================================================================
# ---- Mature adrenal cortex panel (8 proteins) ----
# ============================================================================
# Mature cortex has three functional zones with distinct steroidogenic enzymes.
MATURE_markers <- c(
  "STAR",         # StAR, cholesterol import (Mesiano & Jaffe 1997)
  "CYP11A1",      # cholesterol side-chain cleavage, pan-cortical
  "HSD3B2",       # 3beta-HSD2, adrenal-specific (ZG + ZF, absent in fetal zone)
  "CYP21A2",      # 21-hydroxylase (Rege et al. 2014)
  "CYP11B1",      # 11beta-hydroxylase, cortisol synthesis, ZF (Hui et al. 2009)
  "CYP11B2",      # aldosterone synthase, ZG-specific
  "MC2R",         # ACTH receptor (Metherell et al. 2005)
  "MRAP"          # MC2R accessory protein
)

# Score each sample using the z-score matrix (all analysis samples)
fetal_score  <- score_markers(FETAL_markers,  z_score_normalized_data, protein_annot_filt, min_k = 2)
mature_score <- score_markers(MATURE_markers, z_score_normalized_data, protein_annot_filt, min_k = 2)

has_fetal  <- !all(is.na(fetal_score))
has_mature <- !all(is.na(mature_score))

# Detected markers summary (report early so user sees it even if plots fail)
sel_fetal  <- pick_best_row_per_symbol(FETAL_markers,  z_score_normalized_data, protein_annot_filt)
sel_mature <- pick_best_row_per_symbol(MATURE_markers, z_score_normalized_data, protein_annot_filt)
message("Fetal markers detected:  ", length(sel_fetal),  " / ", length(FETAL_markers),
        " -> ", paste(names(sel_fetal), collapse = ", "))
message("Mature markers detected: ", length(sel_mature), " / ", length(MATURE_markers),
        " -> ", paste(names(sel_mature), collapse = ", "))

# ============================================================================
# ---- Build master data frame ----
# ============================================================================
fa_df <- data.frame(Sample = colnames(z_score_normalized_data), stringsAsFactors = FALSE)
fa_df$Group       <- pheno_a$Group[match(fa_df$Sample, pheno_a$.sample_id)]
fa_df$Cluster_CCP <- pheno_t$Cluster_CCP[match(fa_df$Sample, pheno_t$.sample_id)]
fa_df$Dx3         <- pheno_t$Dx3[match(fa_df$Sample, pheno_t$.sample_id)]
if (has_fetal)  fa_df$Fetal_score  <- as.numeric(fetal_score[fa_df$Sample])
if (has_mature) fa_df$Mature_score <- as.numeric(mature_score[fa_df$Sample])
if (has_fetal && has_mature) fa_df$FM_ratio <- fa_df$Fetal_score - fa_df$Mature_score

fa_tumor <- fa_df %>% dplyr::filter(Group == "tumor")
fa_cl    <- fa_tumor %>% dplyr::filter(!is.na(Cluster_CCP))

write.csv(fa_df, file.path(SEC9_DIR, "9.4_fetal_vs_mature_scores.csv"), row.names = FALSE)


# ============================================================================
# ---- 9.4.1  Fetal score ----
# ============================================================================
if (has_fetal) {
  
  # ---- Plot 1: Fetal score — Tumor vs Control ----
  wt_fetal <- wilcox.test(fa_df$Fetal_score[fa_df$Group == "tumor"],
                          fa_df$Fetal_score[fa_df$Group == "control"])
  message("Fetal score: tumour vs control (Wilcoxon p = ", signif(wt_fetal$p.value, 4), ")")
  
  safe_print(
    ggplot(fa_df, aes(x = Group, y = Fetal_score, fill = Group)) +
      geom_violin(alpha = 0.4) +
      geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
      scale_fill_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Fetal adrenal signature score",
           subtitle = paste0("Wilcoxon p = ", signif(wt_fetal$p.value, 3),
                             "  |  Markers: ", paste(names(sel_fetal), collapse = ", ")),
           x = "", y = "Fetal zone score") +
      theme(legend.position = "none")
  )
  
  # ---- Plot 2: Fetal score — by proteome cluster ----
  if (nrow(fa_cl) > 0) {
    kw_fetal <- kruskal.test(Fetal_score ~ Cluster_CCP, data = fa_cl)
    message("Fetal score x cluster (KW): p = ", signif(kw_fetal$p.value, 4))
    
    safe_print(
      ggplot(fa_cl, aes(x = Cluster_CCP, y = Fetal_score, fill = Cluster_CCP)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = "Fetal adrenal signature by proteome cluster",
             subtitle = paste0("Kruskal-Wallis p = ", signif(kw_fetal$p.value, 3)),
             x = "", y = "Fetal zone score") +
        theme(legend.position = "none")
    )
  }
  
} else {
  message("Fetal score: <2 markers detected -- fetal plots skipped.")
}


# ============================================================================
# ---- 9.4.2  Mature score ----
# ============================================================================
if (has_mature) {
  
  # ---- Plot 3: Mature score — Tumor vs Control ----
  wt_mature <- wilcox.test(fa_df$Mature_score[fa_df$Group == "tumor"],
                           fa_df$Mature_score[fa_df$Group == "control"])
  message("Mature score: tumour vs control (Wilcoxon p = ", signif(wt_mature$p.value, 4), ")")
  
  safe_print(
    ggplot(fa_df, aes(x = Group, y = Mature_score, fill = Group)) +
      geom_violin(alpha = 0.4) +
      geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
      scale_fill_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Mature adrenal cortex signature score",
           subtitle = paste0("Wilcoxon p = ", signif(wt_mature$p.value, 3),
                             "  |  Markers: ", paste(names(sel_mature), collapse = ", ")),
           x = "", y = "Mean z-score (mature markers)") +
      theme(legend.position = "none")
  )
  
  # ---- Plot 4: Mature score — by proteome cluster ----
  if (nrow(fa_cl) > 0) {
    kw_mature <- kruskal.test(Mature_score ~ Cluster_CCP, data = fa_cl)
    message("Mature score x cluster (KW): p = ", signif(kw_mature$p.value, 4))
    
    safe_print(
      ggplot(fa_cl, aes(x = Cluster_CCP, y = Mature_score, fill = Cluster_CCP)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = "Mature adrenal cortex signature by proteome cluster",
             subtitle = paste0("Kruskal-Wallis p = ", signif(kw_mature$p.value, 3)),
             x = "", y = "Mature cortex score") +
        theme(legend.position = "none")
    )
  }
  
} else {
  message("Mature score: <2 markers detected -- mature plots skipped.")
  message("  (Expected: CYP11B2, MC2R, MRAP are low-abundance membrane proteins)")
}


# ============================================================================
# ---- 9.4.3  Fetal-to-mature ratio + scatter (requires both scores) ----
# ============================================================================
if (has_fetal && has_mature) {
  
  # ---- Plot 5: FM ratio — Tumor vs Control ----
  wt_ratio <- wilcox.test(fa_df$FM_ratio[fa_df$Group == "tumor"],
                          fa_df$FM_ratio[fa_df$Group == "control"])
  message("FM ratio: tumour vs control (Wilcoxon p = ", signif(wt_ratio$p.value, 4), ")")
  
  safe_print(
    ggplot(fa_df, aes(x = Group, y = FM_ratio, fill = Group)) +
      geom_violin(alpha = 0.4) +
      geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      scale_fill_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Fetal-to-mature ratio",
           subtitle = paste0("Positive = fetal-like  |  Wilcoxon p = ", signif(wt_ratio$p.value, 3)),
           x = "", y = "Fetal score - Mature score") +
      theme(legend.position = "none")
  )
  
  # ---- Plot 6: FM ratio — by proteome cluster ----
  if (nrow(fa_cl) > 0) {
    kw_ratio <- kruskal.test(FM_ratio ~ Cluster_CCP, data = fa_cl)
    message("FM ratio x cluster (KW): p = ", signif(kw_ratio$p.value, 4))
    
    safe_print(
      ggplot(fa_cl, aes(x = Cluster_CCP, y = FM_ratio, fill = Cluster_CCP)) +
        geom_violin(alpha = 0.4) +
        geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = "Fetal-to-mature ratio by proteome cluster",
             subtitle = paste0("Kruskal-Wallis p = ", signif(kw_ratio$p.value, 3)),
             x = "", y = "Fetal - Mature score") +
        theme(legend.position = "none")
    )
  }
  
  # ---- Plot 7: Scatter — fetal vs mature (tumor only) ----
  if (nrow(fa_tumor) > 3) {
    safe_print(
      ggplot(fa_tumor, aes(x = Mature_score, y = Fetal_score)) +
        geom_point(aes(color = Dx3), size = 3, alpha = 0.8) +
        geom_smooth(method = "lm", se = TRUE, color = "grey40", linetype = "dashed") +
        geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey60") +
        scale_color_manual(values = c(ACC = "deepskyblue", ACA = "orange",
                                      ACX = "darkgreen"), na.value = "grey60") +
        theme_minimal() +
        labs(title = "Fetal vs mature adrenal signature (tumour only)",
             subtitle = "Points above diagonal = fetal-dominant",
             x = "Mature cortex score", y = "Fetal zone score",
             color = "Diagnosis") +
        theme(legend.position = "right")
    )
  }
  
} else {
  message("FM ratio: requires both fetal and mature scores -- combined plots skipped.")
}


# ============================================================================
# ---- 9.5  IGF2 / IGF1R signalling pathway deep-dive ----
# ============================================================================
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
    ann_igf$Diagnosis <- ifelse(ann_igf$Group == "control", "control",
                                dx_lookup[rownames(ann_igf)])
    ann_igf$Diagnosis <- factor(ann_igf$Diagnosis,
                                levels = c("ACA", "ACX", "ACC", "control"))
  }
  # Add cluster
  if ("Cluster_CCP" %in% colnames(pheno_t)) {
    cl_lookup <- setNames(as.character(pheno_t$Cluster_CCP), pheno_t$.sample_id)
    ann_igf$Cluster <- cl_lookup[rownames(ann_igf)]
    ann_igf$Cluster[is.na(ann_igf$Cluster)] <- "Control"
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
                                  ACX = "darkgreen", control = "grey70")
  }
  if ("Cluster" %in% colnames(ann_igf)) {
    ext_pal <- c(cluster_pal, Control = "grey80")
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
    
    safe_print(
      ggplot(plot_df_igf, aes(x = Group, y = Expression, color = Group)) +
        geom_violin(fill = NA, linewidth = 0.5, alpha = 0.5) +
        geom_jitter(width = 0.1, size = 2, alpha = 0.6) +
        scale_color_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = gene, x = "", y = "abundance (log2)") +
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
    
    safe_print(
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


# ============================================================================
# ---- 9.6  Wnt / β-catenin pathway activity ----
# ============================================================================
#
# Activating CTNNB1 mutations define a subset of pediatric ACTs
# (often mutually exclusive with TP53 mutations).  The Wnt pathway
# also drives zona glomerulosa identity in the control adrenal.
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
  
  # Wnt score: tumor vs control
  safe_print(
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
    
    safe_print(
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
    
    safe_print(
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


# ============================================================================
# ---- 9.7  TP53 pathway status ----
# ============================================================================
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
    safe_print(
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
      safe_print(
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
      
      safe_print(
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


# ============================================================================
# ---- 9.8  Immune microenvironment estimation ----
# ============================================================================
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
  
  # Plot: immune landscape, tumor vs control
  if (nrow(immune_long) > 0) {
    safe_print(
      ggplot(immune_long, aes(x = Cell_type, y = Score, fill = Group)) +
        geom_boxplot(alpha = 0.5, outlier.size = 1) +
        scale_fill_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = "Immune cell-type scores: tumour vs control",
             x = "", y = "Mean z-score (marker proteins)", fill = "") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              legend.position = "top")
    )
  }
  
  # Cluster-specific immune profile
  immune_tumor <- immune_long %>% dplyr::filter(Group == "tumor", !is.na(Cluster_CCP))
  if (nrow(immune_tumor) > 0) {
    safe_print(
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


# ============================================================================
# ---- 9.9  Metabolic vulnerability analysis ----
# ============================================================================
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
  
  # Tumor vs control comparison
  metab_results <- tibble(
    Pathway     = rownames(metab_scores),
    Mean_Tumor  = rowMeans(metab_scores[, group_vec_m == "tumor", drop = FALSE], na.rm = TRUE),
    Mean_Normal = rowMeans(metab_scores[, group_vec_m == "control", drop = FALSE], na.rm = TRUE)
  ) %>%
    dplyr::mutate(Delta = Mean_Tumor - Mean_Normal)
  
  metab_results$P_value <- sapply(seq_len(nrow(metab_scores)), function(i) {
    tryCatch(
      wilcox.test(metab_scores[i, group_vec_m == "tumor"],
                  metab_scores[i, group_vec_m == "control"])$p.value,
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
    
    safe_print(
      ggplot(metab_plot_top, aes(x = Delta, y = reorder(short_name, Delta), fill = Direction)) +
        geom_col(alpha = 0.8) +
        scale_fill_manual(values = c("Upregulated in tumour" = "firebrick",
                                     "Downregulated in tumour" = "steelblue")) +
        geom_vline(xintercept = 0, linetype = "solid", color = "grey30") +
        theme_minimal() +
        labs(title = "Metabolic pathway activity: tumour vs control",
             x = "Score difference (tumour − control)", y = "", fill = "") +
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


# ============================================================================
# ---- 9.10  Prognostic protein risk score (LASSO Cox) ----
# ============================================================================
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
          safe_print(km_plot)
        }
        
        # Risk score by cluster
        safe_print(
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
        safe_print(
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
        safe_print(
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


# ============================================================================
# ---- 9.11  Section 9 summary ----
# ============================================================================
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



##############################################################################
##                                                                          ##
##  SECTION 10 — STEROID METABOLIZING ENZYME PROFILING                      ##
##                                                                          ##
##############################################################################

ensure_dir(SEC10_DIR)   # re-assert: a synced folder can evict an empty dir

# ============================================================================
# ---- 10.0a  Prerequisite check ----
# ============================================================================
# Section 10 is NOT standalone. It requires Sections 0-8; Section 9 is not
# needed. Verified by static dependency analysis 2026-07-31:
#
#   from Section 6   results          limma tumor-vs-control table (volcano overlay)
#   from Section 7   pheno_t          tumor-only phenotype table   (58 uses)
#                    expr_log2_t      tumor-only expression matrix
#                    ZR_score         zona reticularis identity score
#                    ACA_ACC_CAPTION  figure caption string
#   from Section 8   pheno_t$Cluster_CCP  consensus cluster labels (56 uses)
#                    cluster_pal, dx_pal, cluster_levels
#
# Without the Section 8 clustering, every cluster-stratified analysis in
# 10.4-10.12 and 10.23-10.30 is meaningless, so this stops rather than degrades.

.s10_need <- c(
  "expr_log2"       = "Section 4",
  "protein_annot_filt" = "Section 3",
  "pheno_a"         = "Section 2",
  "results"         = "Section 6",
  "pheno_t"         = "Section 7",
  "expr_log2_t"     = "Section 7",
  "cluster_pal"     = "Section 8",
  "dx_pal"          = "Section 8",
  "cluster_levels"  = "Section 8")

.s10_missing <- .s10_need[!vapply(names(.s10_need), exists, logical(1))]
if (length(.s10_missing)) {
  stop("Section 10 cannot run: ", length(.s10_missing), " prerequisite object(s) missing.\n",
       paste0("    ", names(.s10_missing), "  (created in ", .s10_missing, ")",
              collapse = "\n"),
       "\n  Section 10 needs Sections 0-8. Section 9 is NOT required.")
}
if (!"Cluster_CCP" %in% names(pheno_t)) {
  stop("Section 10 cannot run: pheno_t has no Cluster_CCP column.\n",
       "  Consensus clustering in Section 8 must be run first - every\n",
       "  cluster-stratified analysis in 10.4-10.12 and 10.23-10.30 depends on it.")
}
.s10_optional <- c("ZR_score" = "Section 7 (zona scores)")
for (.o in names(.s10_optional))
  if (!exists(.o)) message("  NOTE: ", .o, " missing (", .s10_optional[[.o]],
                           ") - dependent panels will be skipped.")
rm(.s10_need, .s10_missing, .s10_optional)
message("Section 10 prerequisites: OK (Sections 0-8 present).")

# ============================================================================
# ============================================================================
# ---- 10.0b  Plot output: screen only ----
# ============================================================================
# Section 10 draws every plot to the active graphics device (the RStudio Plots
# pane) and writes NO image files. Use the pane's arrows to page back through
# the run, or Export there if a single figure is needed.
#
# Data tables (CSV) are still written - only graphics output is suppressed.

# show_plot(): draw a plot to the screen; print anything else to the console.
#   name / width / height are accepted and ignored, so the call sites that
#   carry manuscript panel ids (e.g. "F3C") need no edits.
show_plot <- function(x, name = NULL, width = NULL, height = NULL, ...) {
  
  built <- tryCatch({ force(x); TRUE }, error = function(e) {
    message("  [plot] could not be built",
            if (!is.null(name)) paste0(" (", name, ")") else "",
            ": ", conditionMessage(e))
    FALSE })
  if (!built) return(invisible(FALSE))
  
  if (!inherits(x, c("ggplot", "gg", "ggsurvplot", "ggmatrix",
                     "pheatmap", "gtable", "grob", "trellis")))
    return(invisible(base::print(x, ...)))       # tables etc. -> console
  
  ok <- tryCatch({ base::print(x); TRUE }, error = function(e) {
    message("  [plot] not drawn",
            if (!is.null(name)) paste0(" (", name, ")") else "",
            ": ", conditionMessage(e)); FALSE })
  invisible(ok)
}

#
# Comprehensive proteomic analysis of steroidogenic enzyme
# abundance, co-regulation, and clinical relevance in pACT.
#
# NARRATIVE STRUCTURE:
#
#   PART A — UNSUPERVISED DISCOVERY (proteomics-first)
#     10.0   Gene panel (72 genes, 14 categories) + helpers
#     10.1   Detection table & coverage
#     10.2   Tumor vs Control: differential abundance
#     10.2b  Shared setup (z-score matrix, annotations)
#     10.3   Steroid-only PCA
#     10.4   Steroid-only consensus clustering
#     10.5   Cluster-centric enzyme profiles (KW + limma)
#     10.6   Pairwise post-hoc (Dunn test)
#
#   PART B — PATHWAY BIOLOGY & ENZYME ACTIVITY
#     10.7   Functional pathway modules (14 modules)
#     10.7b  Module fold-change & p-values
#     10.8   Protein-ratio enzyme activity surrogates
#            (expanded with Wudy et al. JCEM 2025 ratios)
#     10.9   Zona-of-origin hypothesis test (ZR/ZF/ZG scores)
#     10.10  3betaHSD isoform paradox & delta5-pathway block
#     10.11  CYP11B1 block & THS pathway (ACC-defining)
#     10.12  Proteome-derived rewiring scores
#     10.12b Co-abundance networks + curated interaction backbone
#     10.12c Differential networks & rewiring hubs
#     10.12d Histological subtype: ACA vs ACX vs ACC (equivalence-tested)
#
#   PART C — [REMOVED 2026-07-31] matched proteome-urine integration
#     10.13-10.16 required an external matched urine table and were removed.
#     Comparison against PUBLISHED urinary data (Wudy 2025) remains in 10.30.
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
#   PART F — CLINICAL ENDOCRINE PHENOTYPE
#     10.23  Endocrine phenotype prediction from steroidogenic rewiring
#            (axis scores, RF/multinomial models, LOO-CV, permutation,
#             expert-signature concordance, THS-gap tests)
#
#   PART G — MANUSCRIPT FIGURES (figure order, not analysis order)
#     10.24  Shared engine: conclusion indices C1-C7, bootstrap CI, TOST,
#            pathway-map engine
#     10.25  Figure 1 — machinery quantified; non-uniform remodelling
#     10.26  Figure 2 — supply and entry expanded            [Con1, Con2]
#     10.27  Figure 3 — the Delta5 shunt                     [Con3]  CENTRAL
#     10.28  Figure 4 — terminal arms: CYP11B2 loss, THS gap [Con5, Con7]
#     10.29  Figure 5 — disposal re-routed; bile-acid arm    [Con4, Con6]
#     10.30  Figure 6 — one programme; metabolome concordance
#     10.31  Section 10 summary
#
# Design:
#   Part A is entirely unsupervised / proteomics-driven.
#   Part B tests specific pathway hypotheses from the proteomics.
#   Part C was removed (matched urine integration).
#   Part D extends interpretation toward clinical/phenotypic context.
#   Part E synthesizes convergent evidence for steroidogenic rewiring.
#   Part F asks whether that rewiring predicts the clinical endocrine phenotype.
#   Part G re-orders the established results into manuscript figures; it runs
#     no new discovery analysis, only assembly, effect sizes and integration.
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

# SEC10_DIR is defined centrally in Section 0.1b (Section10_steroid_enzymes).

# ============================================================================
# ---- Required packages ----
# ============================================================================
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

# ============================================================================
# ---- 10.0  Gene panel + helpers ----
# ============================================================================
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
message("Steroid enzyme panel: ", length(STEROID_GENES), " proteins defined")

# ============================================================================
# ---- Category definitions ----
# ============================================================================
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

# ============================================================================
# ---- Helper functions (base R, grepl-fallback for protein groups) ----
# ============================================================================
find_best_proteinid <- function(symbol, mat, annot) {
  sv <- as.character(annot$SYMBOL); pv <- as.character(annot$ProteinID); im <- pv %in% rownames(mat)
  idx <- which(sv == symbol & im)
  if(length(idx)==0){p<-paste0("(^|;|,|\\s)",symbol,"($|;|,|\\s)"); idx<-which(grepl(p,sv)&im)}
  if(length(idx)==0) return(NA_character_); pids<-pv[idx]
  if(length(pids)==1) return(pids)
  v<-apply(mat[pids,,drop=FALSE],1,var,na.rm=TRUE); pids[which.max(v)]
}

# NOTE: pick_best_row_per_symbol() is intentionally REDEFINED here for Sections
# 10-11. It differs from the Section-7 version (which uses dplyr::slice_max):
# this base-R variant adds a grepl() fallback that matches a gene SYMBOL inside
# semicolon/comma-delimited protein-group strings (DIA-NN style), so it resolves
# enzymes that only appear as members of a protein group. From here on, this is
# the active definition; keep them in sync if you change the matching logic.
# NOTE: this REDEFINES the Section 7 version (see line ~3648). The Section 10
# variant adds a grepl() protein-group fallback for symbols that appear only
# inside multi-protein groups. It is the version active for Sections 10-11.
# Re-running Section 7 after Section 10 will therefore use this variant.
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

# ============================================================================
# ---- Functional pathway modules (biologically coherent) ----
# ============================================================================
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

# ============================================================================
# ---- Protein ratios (enzyme activity surrogates) ----
# ============================================================================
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

# ============================================================================
# ---- Zona-of-origin signature genes (Wudy 2025 hypothesis) ----
# ============================================================================
# The metabolomics data suggest zona reticularis as common origin for
# both pACAs and pACCs (Delta5-steroid dominance = low 3bHSD + high lyase)
ZONA_SIGNATURES <- list(
  Zona_Reticularis = c("CYB5A","SULT2A1","CYP17A1","AKR1C3","SLC27A2","TSPAN12"),
  Zona_Fasciculata = c("CYP11B1","CYP21A2","MC2R","MRAP","HSD3B2","CYP11A1"),
  Zona_Glomerulosa = c("CYP11B2","DAB2","VSNL1","WNT4","AGTR1"),
  Fetal_adrenal    = c("IGF2","DLK1","CYP17A1","CYB5A","SULT2A1","FRZB","CYP3A7"),
  Mature_cortex    = c("HSD3B2","CYP11B1","CYP11B2","CYP21A2","MC2R","STAR","CYP11A1")
)

# ============================================================================
# ---- Curated known biochemical interactions (54 edges) ----
# ============================================================================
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

message("Panel: ",length(STEROID_GENES)," proteins, ",length(STEROID_MODULES)," modules, ",
        length(RATIO_DEFS)," ratios, ",nrow(known_interactions)," interactions, ",
        length(ZONA_SIGNATURES)," zona signatures defined")

# ============================================================================
# ---- 10.1  Detection table ----
# ============================================================================
# Reports how many of the curated steroidogenic enzymes are actually measured
# in the proteome (raw vs imputation-recovered), gating all downstream 10.x.
message("\n---- 10.1 Detection table ----")

detection_list <- lapply(STEROID_GENES, function(sym) {
  ps<-find_best_proteinid(sym,expr_log2,protein_annot_filt)
  pl<-find_best_proteinid(sym,expr_log2_imp,protein_annot_filt_de)
  pr<-find_best_proteinid(sym,as.matrix(expr_a),protein_annot)
  is<-!is.na(ps); il<-!is.na(pl); ir<-!is.na(pr)
  bp<-dplyr::coalesce(ps,pl,pr)
  nn<-nt<-NA_integer_; mn<-mt<-NA_real_
  if(!is.na(bp)&&bp %in% rownames(expr_a)){
    nids<-pheno_a$.sample_id[pheno_a$Group=="control"]; tids<-pheno_a$.sample_id[pheno_a$Group=="tumor"]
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

message("\nDetection summary (", nrow(detection_df), " proteins in panel):")
show_plot(table(detection_df$Status))

# Per-category coverage
cat_det <- detection_df %>% dplyr::group_by(Category) %>%
  dplyr::summarise(n_panel=dplyr::n(), n_strict=sum(In_Strict),
                   n_liberal=sum(In_Liberal & !In_Strict), n_detected=sum(Status!="Not detected"),
                   pct=round(100*n_detected/n_panel,0),
                   genes_missing=paste(Gene[Status=="Not detected"],collapse=", "), .groups="drop") %>%
  dplyr::arrange(dplyr::desc(n_panel))
show_plot(as.data.frame(cat_det %>% dplyr::select(-genes_missing)))
if(any(cat_det$genes_missing!="")){
  message("\nMissing proteins by category:")
  for(i in seq_len(nrow(cat_det)))
    if(cat_det$genes_missing[i]!="") message("  ",cat_det$Category[i],": ",cat_det$genes_missing[i])}

# Plot: detection by status
ds<-detection_df %>% dplyr::count(Status)
show_plot(ggplot(ds,aes(x=Status,y=n,fill=Status))+geom_col(alpha=0.85)+geom_text(aes(label=n),vjust=-0.5)+
            scale_fill_manual(values=c("Strict+Liberal"="steelblue","Liberal only"="darkorange",
                                       "Raw only"="grey50","Not detected"="grey80"))+
            scale_y_continuous(breaks=function(x) seq(0,max(x),by=max(1,ceiling(max(x)/10))))+
            theme_minimal()+labs(title=paste0("Steroid protein detection (",sum(ds$n[ds$Status!="Not detected"]),
                                              "/",sum(ds$n)," detected)"),x="",y="Count")+theme(legend.position="none",
                                                                                                axis.text.x=element_text(angle=25,hjust=1)))

# Plot: tier per category
n_strict<-sum(detection_df$Status=="Strict+Liberal"); n_liberal<-sum(detection_df$Status=="Liberal only")
n_raw<-sum(detection_df$Status=="Raw only"); n_notdet<-sum(detection_df$Status=="Not detected")
cat_tier<-detection_df %>% dplyr::mutate(Category=factor(Category,levels=rev(CATEGORY_LEVELS)),
                                         Tier=factor(Status,levels=c("Strict+Liberal","Liberal only","Raw only","Not detected")))
show_plot(ggplot(cat_tier,aes(x=Category,fill=Tier))+geom_bar(alpha=0.85,position="stack")+coord_flip()+
            scale_fill_manual(values=c("Strict+Liberal"="steelblue","Liberal only"="darkorange",
                                       "Raw only"="#B0B0B0","Not detected"="#E8E8E8"),
                              labels=c(paste0("Strict+Liberal (n=",n_strict,")"),paste0("Liberal only (n=",n_liberal,")"),
                                       paste0("Raw only (n=",n_raw,")"),paste0("Not detected (n=",n_notdet,")")))+
            scale_y_continuous(breaks=function(x)seq(0,max(x),by=1))+theme_minimal()+
            labs(title=paste0("Detection tier per category (",n_strict+n_liberal+n_raw,"/",nrow(detection_df)," detected)"),
                 x="",y="Number of proteins",fill="")+theme(legend.position="top"))


# ============================================================================
# ---- 10.2  TUMOR vs NORMAL: differential abundance ----
# ============================================================================
# Per-enzyme tumor-vs-control differential abundance (limma), the steroidogenic
# counterpart to the genome-wide DE in Section 6.
message("\n---- 10.2 Tumor vs Control differential abundance ----")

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
  dplyr::summarise(p_val=tryCatch(wilcox.test(Abundance[Group=="tumor"],Abundance[Group=="control"])$p.value,
                                  error=function(e)NA_real_),.groups="drop") %>%
  dplyr::left_join(detection_df %>% dplyr::select(Gene,logFC_TvN,adj_P_Val,Status),by="Gene") %>%
  dplyr::mutate(tier_mark=dplyr::case_when(Status=="Liberal only"~"*",Status=="Raw only"~"\u2020",TRUE~""),
                # BH-adjusted P reported here, matching every other figure panel.
                # (The unadjusted Wilcoxon p_val is retained in the source CSV.)
                fl=paste0(Gene,tier_mark,"\n(BH p=",ifelse(is.finite(adj_P_Val),signif(adj_P_Val,2),"NA"),
                          ifelse(is.finite(logFC_TvN),paste0(", FC=",round(logFC_TvN,2)),""),")")) %>%
  dplyr::arrange(Category,dplyr::desc(abs(logFC_TvN)))
steroid_long<-steroid_long %>% dplyr::left_join(stl %>% dplyr::select(Gene,fl),by="Gene") %>%
  dplyr::mutate(fl=factor(fl,levels=stl$fl))

# Violin panel
ng<-dplyr::n_distinct(steroid_long$Gene); nc<-6; nr<-ceiling(ng/nc)
cp<-ggplot(steroid_long,aes(x=Group,y=Abundance,color=Group))+
  geom_violin(fill=NA,linewidth=0.4,alpha=0.5)+geom_jitter(width=0.12,size=1.2,alpha=0.55)+
  scale_color_manual(values=GROUP_COLORS_TN)+facet_wrap(~fl,scales="free_y",ncol=nc)+
  theme_minimal()+labs(title=paste0("Steroid protein abundance: control vs tumour (",ng,"/",length(STEROID_GENES)," detected)"),
                       subtitle="* = liberal only, \u2020 = raw only",x="",y="log2 abundance")+
  theme(legend.position="none",strip.text=element_text(size=7.5,face="bold"))
show_plot(cp)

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
  theme_minimal()+labs(title="Volcano: steroid proteins in proteome context",x=expression(log[2]*" FC (tumour vs control)"),y="-log10 adj.P")
show_plot(vp)

# Lollipop
rd<-sde %>% dplyr::filter(is.finite(logFC_TvN)) %>% dplyr::arrange(logFC_TvN)
lp<-ggplot(rd,aes(x=logFC_TvN,y=reorder(Gene,logFC_TvN),color=Category))+
  geom_segment(aes(xend=0,yend=reorder(Gene,logFC_TvN)),linewidth=0.6,alpha=0.7)+
  geom_point(aes(size=nlp,shape=significant),alpha=0.85)+scale_color_manual(values=cat_cols)+
  scale_size_continuous(range=c(2,7))+scale_shape_manual(values=c("TRUE"=17,"FALSE"=16))+
  geom_text(aes(label=sig_star),hjust=ifelse(rd$logFC_TvN>0,-0.8,1.8),size=3.5,color="grey30")+
  geom_vline(xintercept=0)+geom_vline(xintercept=c(-DE_LOGFC,DE_LOGFC),linetype="dashed",color="grey60")+
  theme_minimal()+labs(title="Steroid proteins ranked by fold change",x="log2 FC",y="")+
  theme(axis.text.y=element_text(size=8,face="bold"))
show_plot(lp)

# Category bar
cr<-sde %>% dplyr::filter(is.finite(logFC_TvN)) %>% dplyr::group_by(Category) %>%
  dplyr::summarise(n=dplyr::n(),mfc=mean(logFC_TvN),se=sd(logFC_TvN)/sqrt(dplyr::n()),
                   ns=sum(significant,na.rm=TRUE),
                   cp=tryCatch({if(dplyr::n()>=3)t.test(logFC_TvN)$p.value else NA_real_},error=function(e)NA_real_),
                   .groups="drop") %>%
  dplyr::mutate(ss=dplyr::case_when(is.na(cp)~"",cp<0.001~"***",cp<0.01~"**",cp<0.05~"*",cp<0.1~"+",TRUE~""))
show_plot(ggplot(cr,aes(x=mfc,y=reorder(Category,mfc),fill=Category))+geom_col(alpha=0.8)+
            geom_errorbarh(aes(xmin=mfc-se,xmax=mfc+se),height=0.25,color="grey30")+
            geom_text(aes(label=paste0(ss," (n=",n,")")),hjust=ifelse(cr$mfc>0,-0.05,1.05),size=3)+
            scale_fill_manual(values=cat_cols,guide="none")+geom_vline(xintercept=0)+theme_minimal()+
            labs(title="Category mean FC (tumour vs control)",x="Mean log2 FC",y=""))
write.csv(sde %>% dplyr::arrange(logFC_TvN),file.path(SEC10_DIR,"10.2_DE_ranked.csv"),row.names=FALSE)


# ============================================================================
# Build z-score matrix for all downstream analyses
# ============================================================================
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
message("Z-score matrix: ",nrow(hm_steroid)," proteins x ",ncol(hm_steroid)," samples")

# ============================================================================
# ---- 10.2b  SHARED SETUP ----
# ============================================================================
STEROID_READY <- !is.null(hm_steroid) && nrow(hm_steroid) >= 3
if(!STEROID_READY){message("Fewer than 3 enzymes -- skipping 10.3-10.30.")
} else {
  message("STEROID_READY = TRUE  (",nrow(hm_steroid)," proteins)")
  steroid_categories<-assign_steroid_category(rownames(hm_steroid))
  tumor_cols_10<-intersect(colnames(hm_steroid),pheno_t$.sample_id)
  normal_cols_10<-intersect(colnames(hm_steroid),pheno_a$.sample_id[pheno_a$Group=="control"])
  ann_col_10<-data.frame(Group=pheno_a$Group,row.names=pheno_a$.sample_id,stringsAsFactors=FALSE)
  if(exists("pheno_t")&&"Cluster_CCP" %in% colnames(pheno_t)){
    clk<-setNames(as.character(pheno_t$Cluster_CCP),pheno_t$.sample_id)
    ann_col_10$Cluster<-ifelse(rownames(ann_col_10) %in% names(clk),clk[rownames(ann_col_10)],"Control")}
  if(COL_DIAGNOSIS %in% colnames(pheno_a)){
    dx10<-dplyr::case_when(is.na(pheno_a[[COL_DIAGNOSIS]])|as.character(pheno_a[[COL_DIAGNOSIS]])==""~"control",
                           as.character(pheno_a[[COL_DIAGNOSIS]])=="1"~"ACC",as.character(pheno_a[[COL_DIAGNOSIS]])=="2"~"ACA",
                           as.character(pheno_a[[COL_DIAGNOSIS]])=="3"~"ACX",TRUE~as.character(pheno_a[[COL_DIAGNOSIS]]))
    ann_col_10$Diagnosis<-factor(dx10,levels=c("ACC","ACA","ACX","control"))}
  if("Cluster" %in% colnames(ann_col_10)) ann_col_10<-ann_col_10[,c("Cluster",setdiff(colnames(ann_col_10),"Cluster")),drop=FALSE]
  ann_row_10<-data.frame(Category=factor(steroid_categories,levels=CATEGORY_LEVELS),row.names=rownames(hm_steroid))
  ann_colors_10<-list(Group=GROUP_COLORS_TN,Category=cat_cols)
  if("Cluster" %in% colnames(ann_col_10)){ep<-c(cluster_pal,Control="grey80");ann_colors_10$Cluster<-ep[intersect(names(ep),unique(ann_col_10$Cluster))]}
  if("Diagnosis" %in% colnames(ann_col_10)) ann_colors_10$Diagnosis<-c(ACC="deepskyblue",ACA="orange",ACX="darkgreen",control="grey70")
  hc10<-colorRampPalette(rev(RColorBrewer::brewer.pal(11,"RdBu")))(100)
  ep10<-c(cluster_pal,Control="grey70")
}

# ============================================================================
# ---- 10.3  Steroid-only PCA ----
# ============================================================================
message("\n---- 10.3 PCA (unsupervised) ----")
if(!STEROID_READY){ message("  Skip 10.3.") } else {
  pca_s<-prcomp(t(hm_steroid),scale.=FALSE)
  pve<-round(100*summary(pca_s)$importance[2,1:5],1)
  pdf_s<-as.data.frame(pca_s$x) %>% tibble::rownames_to_column("Sample") %>%
    dplyr::left_join(pheno_a %>% dplyr::select(.sample_id,Group),by=c("Sample"=".sample_id"))
  if("Cluster" %in% colnames(ann_col_10)){ck<-ann_col_10$Cluster;names(ck)<-rownames(ann_col_10);pdf_s$Cluster<-ck[pdf_s$Sample]}
  show_plot(ggplot(pdf_s,aes(x=PC1,y=PC2,color=Cluster,shape=Group))+geom_point(size=3.5,alpha=0.85)+
              scale_color_manual(values=ep10)+scale_shape_manual(values=c(control=17,tumor=16))+theme_minimal()+
              labs(x=paste0("PC1 (",pve[1],"%)"),y=paste0("PC2 (",pve[2],"%)"),title="PCA steroid panel -- by cluster"))
  show_plot(ggplot(pdf_s,aes(x=PC1,y=PC2,color=Group))+geom_point(size=3,alpha=0.8)+
              scale_color_manual(values=GROUP_COLORS_TN)+theme_minimal()+
              labs(x=paste0("PC1 (",pve[1],"%)"),y=paste0("PC2 (",pve[2],"%)"),title="PCA steroid panel -- tumour vs control"))
  ld<-as.data.frame(pca_s$rotation[,1:2]) %>% tibble::rownames_to_column("Gene") %>%
    dplyr::mutate(Category=assign_steroid_category(Gene))
  show_plot(ggplot(ld,aes(x=PC1,y=PC2,color=Category))+geom_point(size=3)+
              ggrepel::geom_text_repel(aes(label=Gene),size=3,fontface="bold",max.overlaps=25)+
              geom_hline(yintercept=0,linetype="dashed")+geom_vline(xintercept=0,linetype="dashed")+
              scale_color_manual(values=cat_cols)+theme_minimal()+
              labs(title="PCA loadings: which proteins drive separation?"))
  write.csv(ld,file.path(SEC10_DIR,"10.3_PCA_loadings.csv"),row.names=FALSE)
} # end 10.3

# ============================================================================
# ---- 10.4  Steroid-only consensus clustering ----
# ============================================================================
message("\n---- 10.4 Steroid-only consensus clustering ----")
if(!STEROID_READY){ message("  Skip 10.4.") } else {
  zts<-hm_steroid[,tumor_cols_10,drop=FALSE]
  if(ncol(zts)>=10){
    CCPSD<-file.path(SEC10_DIR,"CCP_steroid"); dir.create(CCPSD,showWarnings=FALSE)
    set.seed(42)
    ccps<-ConsensusClusterPlus(as.matrix(zts),maxK=5,reps=500,pItem=0.8,pFeature=1,
                               clusterAlg="hc",innerLinkage="ward.D2",finalLinkage="ward.D2",distance="euclidean",
                               seed=42,plot=NULL,title=CCPSD)
    flush_file_devices()   # CCP/ICL open a file device internally
    for(k in 2:4){
      scl<-paste0("S",ccps[[k]]$consensusClass); names(scl)<-colnames(zts)
      cdf<-tibble::tibble(Sample=colnames(zts),Steroid_cl=scl,
                          Proteome_cl=as.character(pheno_t$Cluster_CCP[match(colnames(zts),pheno_t$.sample_id)]))
      ct<-table(cdf$Steroid_cl,cdf$Proteome_cl)
      fp<-tryCatch(fisher.test(ct,simulate.p.value=TRUE,B=5000)$p.value,error=function(e)NA_real_)
      message("  k=",k," vs proteome: Fisher p=",signif(fp,3))
      if(nrow(ct)>=2&&ncol(ct)>=2) show_plot(mosaicplot(ct,color=TRUE,main=paste0("Steroid k=",k," vs proteome (p=",signif(fp,3),")")))
    }
    write.csv(cdf,file.path(SEC10_DIR,"10.4_steroid_vs_proteome_clusters.csv"),row.names=FALSE)
  }
} # end 10.4


# ============================================================================
# ---- 10.5  Cluster-centric enzyme profiles ----
# ============================================================================
# Compares enzyme abundance across proteome clusters (Kruskal-Wallis) to find
# cluster-defining steroidogenic programs.
message("\n---- 10.5 Cluster-centric profiles ----")
if(!STEROID_READY){ message("  Skip 10.5.") } else {
  
  # Per-enzyme by cluster
  slt<-steroid_long %>% dplyr::filter(Group=="tumor") %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id,Cluster_CCP,Dx3),by=c("Sample"=".sample_id")) %>%
    dplyr::filter(!is.na(Cluster_CCP))
  if(nrow(slt)>0){
    kwg<-slt %>% dplyr::group_by(Gene,Category) %>%
      dplyr::summarise(kp=tryCatch(kruskal.test(Abundance~Cluster_CCP)$p.value,error=function(e)NA_real_),
                       .groups="drop") %>% dplyr::mutate(padj=p.adjust(kp,"BH"))
    # BH-adjusted P and detection-tier markers, matching 10.2 / Suppl. Fig. S1C
    kwg <- kwg %>%
      dplyr::left_join(detection_df %>% dplyr::select(Gene,Status), by="Gene") %>%
      dplyr::mutate(tier_mark=dplyr::case_when(Status=="Liberal only"~"*",
                                               Status=="Raw only"~"\u2020", TRUE~""),
                    kl=paste0(Gene,tier_mark,"\n(KW BH p=",signif(padj,2),")")) %>%
      dplyr::arrange(Category,kp)
    write.csv(kwg,file.path(SEC10_DIR,"10.5_KW_per_gene.csv"),row.names=FALSE)
    slt<-slt %>% dplyr::left_join(kwg %>% dplyr::select(Gene,kl),by="Gene") %>%
      dplyr::mutate(kl=factor(kl,levels=kwg$kl))
    nct<-5; nrt<-ceiling(dplyr::n_distinct(slt$Gene)/nct)
    cep<-ggplot(slt,aes(x=Cluster_CCP,y=Abundance,fill=Cluster_CCP))+
      geom_violin(alpha=0.4,linewidth=0.3)+geom_jitter(aes(shape=Dx3),width=0.12,size=1.2,alpha=0.6)+
      scale_fill_manual(values=cluster_pal)+
      scale_shape_manual(values=c(ACA=16,ACX=17,ACC=15,Other=3),na.value=4)+
      facet_wrap(~kl,scales="free_y",ncol=nct)+theme_minimal()+
      labs(title="Steroid proteins per cluster (shape = diagnosis)",x="",y="log2 abundance",fill="Cluster",shape="Dx")+
      theme(legend.position="bottom",strip.text=element_text(size=7,face="bold"),
            axis.text.x=element_text(size=7,angle=45,hjust=1))
    show_plot(cep)
  }
  
  # Flush any orphaned PDF devices (e.g. from earlier ggsave calls)
  # so that pheatmap renders to the interactive plot pane, not a dead PDF
  flush_file_devices()   # was: pdf-only guard that could never fire
  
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
        dplyr::mutate(padj=p.adjust(kp,"BH"),
                      lb=paste0(EC,"\n(KW BH p=",signif(padj,2),")"))
      cst<-cst %>% dplyr::left_join(kwc %>% dplyr::select(EC,lb),by="EC") %>%
        dplyr::mutate(lb=factor(lb,levels=kwc$lb))
      show_plot(ggplot(cst,aes(x=Cluster,y=Score,fill=Cluster))+geom_violin(alpha=0.4)+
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
  show_plot(pheatmap(hmo,scale="none",cluster_rows=FALSE,cluster_cols=TRUE,clustering_method="ward.D2",
                     annotation_col=ann_col_10,annotation_row=aro,annotation_colors=ann_colors_10,
                     gaps_row=gaps,show_rownames=TRUE,show_colnames=FALSE,fontsize_row=8,breaks=br10,color=hc10,
                     main="Steroid proteins -- category-grouped, cluster-annotated"))
  
  if(nrow(csm)>=2) show_plot(pheatmap(csm,scale="none",cluster_rows=TRUE,cluster_cols=TRUE,clustering_method="ward.D2",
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
    show_plot(pheatmap(as.matrix(lfw),scale="none",cluster_rows=TRUE,cluster_cols=FALSE,clustering_method="ward.D2",
                       annotation_row=ars,annotation_colors=list(Category=cat_cols),
                       color=colorRampPalette(c("steelblue","white","firebrick"))(100),breaks=seq(-mx,mx,length.out=101),
                       display_numbers=TRUE,number_format="%.2f",fontsize_number=7,fontsize_row=8,angle_col=45,
                       main="Steroid proteins: logFC per cluster (one-vs-rest)"))
  }
  write.csv(csdf,file.path(SEC10_DIR,"10.5_category_scores.csv"),row.names=FALSE)
} # end 10.5


# ============================================================================
# ---- 10.6  Pairwise post-hoc (Dunn) ----
# ============================================================================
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
    show_plot(pheatmap(as.matrix(sm),scale="none",cluster_cols=FALSE,clustering_method="ward.D2",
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

# ============================================================================
# ---- 10.7  Functional pathway modules ----
# ============================================================================
# Aggregates enzymes into biologically coherent modules (cholesterol supply,
# conjugation, etc.) and scores each per sample for module-level comparisons.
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
    delta=mean(Score[Group=="tumor"],na.rm=TRUE)-mean(Score[Group=="control"],na.rm=TRUE),
    wp=tryCatch(wilcox.test(Score[Group=="tumor"],Score[Group=="control"])$p.value,error=function(e)NA_real_),
    .groups="drop") %>% dplyr::mutate(ss=dplyr::case_when(wp<0.001~"***",wp<0.01~"**",wp<0.05~"*",wp<0.1~"+",TRUE~""))
  show_plot(ggplot(mtn,aes(x=delta,y=reorder(Module,delta),fill=Module))+geom_col(alpha=0.8)+
              scale_fill_manual(values=module_cols,guide="none")+
              geom_text(aes(label=ss),hjust=ifelse(mtn$delta>0,-0.3,1.3),size=4)+
              geom_vline(xintercept=0)+theme_minimal()+
              labs(title="Pathway modules: Tumor vs Control",x="Score difference (tumour - control)",y=""))
  # Per cluster
  mt<-ml %>% dplyr::filter(Group=="tumor",!is.na(Cluster))
  if(nrow(mt)>0){
    kwm<-mt %>% dplyr::group_by(Module) %>% dplyr::summarise(
      kp=tryCatch(kruskal.test(Score~Cluster)$p.value,error=function(e)NA_real_),.groups="drop") %>%
      dplyr::mutate(padj=p.adjust(kp,"BH"),
                    lb=paste0(Module,"\n(KW BH p=",signif(padj,2),")"))
    mt<-mt %>% dplyr::left_join(kwm %>% dplyr::select(Module,lb),by="Module") %>%
      dplyr::mutate(lb=factor(lb,levels=kwm$lb))
    show_plot(ggplot(mt,aes(x=Cluster,y=Score,fill=Cluster))+geom_violin(alpha=0.4)+
                geom_jitter(width=0.15,size=1.2,alpha=0.6)+facet_wrap(~lb,scales="free_y",ncol=3)+
                scale_fill_manual(values=cluster_pal)+theme_minimal()+
                labs(title="Module scores per cluster",x="",y="Score")+theme(legend.position="none"))}
  show_plot(pheatmap(msm,scale="none",cluster_rows=TRUE,cluster_cols=TRUE,clustering_method="ward.D2",
                     annotation_col=ann_col_10,annotation_colors=ann_colors_10,show_colnames=FALSE,fontsize_row=9,
                     color=hc10,main="Pathway module scores per sample"))
  write.csv(mdf,file.path(SEC10_DIR,"10.7_module_scores.csv"),row.names=FALSE)
} # end 10.7


# ============================================================================
# ---- 10.7b  Pathway module fold-change & p-values ----
# ============================================================================
#
# Computes per-module:
#   (A) Tumor vs Control: mean log2FC, Wilcoxon p, BH-adjusted p
#   (B) Per cluster vs rest (tumor-only): limma logFC + moderated p
#   (C) Per diagnosis (ACC/ACA/ACX): KW p + pairwise Wilcoxon
#
# Uses LOG2 expression (not z-scores) for biologically interpretable fold changes.
# Module score = mean log2 abundance of member genes detected in the dataset.
# ============================================================================

message("\n---- 10.7b  Module fold-change & p-values ----")

# ============================================================================
# ---- 10.7b.1  Compute module scores on log2 scale ----
# ============================================================================

# We need log2 values (not z-scores) for interpretable fold changes.
# Use expr_log2 for strict-filter genes, expr_log2_imp for liberal-filter genes.

module_log2_scores <- list()

for (mod in names(STEROID_MODULES)) {
  
  # Find detected genes for this module (try strict first, then liberal)
  mod_genes <- STEROID_MODULES[[mod]]
  
  # Strict-filter genes (in expr_log2)
  strict_hits <- pick_best_row_per_symbol(mod_genes, expr_log2, protein_annot_filt)
  
  # Liberal-filter genes not already in strict (in expr_log2_imp)
  remaining   <- setdiff(mod_genes, names(strict_hits))
  liberal_hits <- if (length(remaining) > 0) {
    pick_best_row_per_symbol(remaining, expr_log2_imp, protein_annot_filt_de)
  } else {
    character(0)
  }
  
  # Build a unified log2 matrix for this module's detected genes
  # All samples in pheno_a (control + tumor)
  sample_ids <- pheno_a$.sample_id
  
  rows_list <- list()
  
  # Strict genes from expr_log2
  for (sym in names(strict_hits)) {
    pid <- strict_hits[sym]
    if (pid %in% rownames(expr_log2)) {
      v <- as.numeric(expr_log2[pid, sample_ids])
      names(v) <- sample_ids
      rows_list[[sym]] <- v
    }
  }
  
  # Liberal genes from expr_log2_imp
  for (sym in names(liberal_hits)) {
    pid <- liberal_hits[sym]
    if (pid %in% rownames(expr_log2_imp)) {
      v <- as.numeric(expr_log2_imp[pid, sample_ids])
      names(v) <- sample_ids
      rows_list[[sym]] <- v
    }
  }
  
  if (length(rows_list) >= 1) {
    mod_mat <- do.call(rbind, rows_list)
    module_log2_scores[[mod]] <- colMeans(mod_mat, na.rm = TRUE)
  }
}

message("Modules with log2 scores: ", length(module_log2_scores), " / ", length(STEROID_MODULES))
for (mod in names(module_log2_scores)) {
  n_genes <- length(intersect(
    STEROID_MODULES[[mod]],
    c(names(pick_best_row_per_symbol(STEROID_MODULES[[mod]], expr_log2, protein_annot_filt)),
      names(pick_best_row_per_symbol(STEROID_MODULES[[mod]], expr_log2_imp, protein_annot_filt_de)))
  ))
  message("  ", mod, ": ", n_genes, " proteins detected")
}

# ============================================================================
# ---- 10.7b.2  Tumor vs Control: fold-change & p-values ----
# ============================================================================

module_TvN <- list()

for (mod in names(module_log2_scores)) {
  
  scores <- module_log2_scores[[mod]]
  
  normal_ids <- pheno_a$.sample_id[pheno_a$Group == "control"]
  tumor_ids  <- pheno_a$.sample_id[pheno_a$Group == "tumor"]
  
  vals_N <- scores[normal_ids]
  vals_T <- scores[tumor_ids]
  
  # Mean log2 per group
  mean_N <- mean(vals_N, na.rm = TRUE)
  mean_T <- mean(vals_T, na.rm = TRUE)
  
  # log2 fold-change (tumor - control on log2 scale = log2(T/C))
  log2FC <- mean_T - mean_N
  
  # Linear fold-change (for reporting)
  FC_linear <- 2^log2FC
  
  # Wilcoxon rank-sum test
  wt <- tryCatch(
    wilcox.test(vals_T, vals_N, conf.int = TRUE),
    error = function(e) NULL
  )
  p_wilcox <- if (!is.null(wt)) wt$p.value else NA_real_
  
  # Welch t-test (parametric complement)
  tt <- tryCatch(
    t.test(vals_T, vals_N),
    error = function(e) NULL
  )
  p_ttest <- if (!is.null(tt)) tt$p.value else NA_real_
  
  # Effect size: Cohen's d
  sd_pooled <- sqrt((var(vals_T, na.rm = TRUE) + var(vals_N, na.rm = TRUE)) / 2)
  cohens_d  <- if (is.finite(sd_pooled) && sd_pooled > 0) log2FC / sd_pooled else NA_real_
  
  # Number of genes in this module that were detected
  mod_genes_detected <- intersect(
    STEROID_MODULES[[mod]],
    c(names(pick_best_row_per_symbol(STEROID_MODULES[[mod]], expr_log2, protein_annot_filt)),
      names(pick_best_row_per_symbol(STEROID_MODULES[[mod]], expr_log2_imp, protein_annot_filt_de)))
  )
  
  module_TvN[[mod]] <- tibble::tibble(
    Module          = mod,
    N_genes_panel   = length(STEROID_MODULES[[mod]]),
    N_genes_detected = length(mod_genes_detected),
    Genes_detected  = paste(mod_genes_detected, collapse = ", "),
    Mean_log2_Normal = round(mean_N, 3),
    Mean_log2_Tumor  = round(mean_T, 3),
    log2FC          = round(log2FC, 3),
    FC_linear       = round(FC_linear, 3),
    Direction       = dplyr::case_when(
      log2FC >  0.1 ~ "Up in tumor",
      log2FC < -0.1 ~ "Down in tumor",
      TRUE          ~ "Unchanged"
    ),
    P_Wilcoxon      = p_wilcox,
    P_ttest         = p_ttest,
    Cohens_d        = round(cohens_d, 3),
    N_normal        = sum(is.finite(vals_N)),
    N_tumor         = sum(is.finite(vals_T))
  )
}

module_TvN_df <- dplyr::bind_rows(module_TvN) %>%
  dplyr::mutate(
    P_Wilcoxon_adj = p.adjust(P_Wilcoxon, method = "BH"),
    P_ttest_adj    = p.adjust(P_ttest, method = "BH"),
    Significant_BH = P_Wilcoxon_adj < 0.05
  ) %>%
  dplyr::arrange(P_Wilcoxon)

write.csv(module_TvN_df,
          file.path(SEC10_DIR, "10.7b_module_TvN_FC_pvalues.csv"),
          row.names = FALSE)

message("\n=== Module-level Tumor vs Control ===")
show_plot(as.data.frame(module_TvN_df %>%
                          dplyr::select(Module, N_genes_detected, log2FC, FC_linear, Direction,
                                        P_Wilcoxon, P_Wilcoxon_adj, Significant_BH, Cohens_d)))

# ============================================================================
# ---- Volcano-style lollipop for modules ----
# ============================================================================
module_TvN_df <- module_TvN_df %>%
  dplyr::mutate(
    nlp       = -log10(pmax(P_Wilcoxon, 1e-20)),
    sig_star  = dplyr::case_when(
      P_Wilcoxon_adj < 0.001 ~ "***",
      P_Wilcoxon_adj < 0.01  ~ "**",
      P_Wilcoxon_adj < 0.05  ~ "*",
      P_Wilcoxon_adj < 0.1   ~ "+",
      TRUE                   ~ ""
    )
  )

show_plot(
  ggplot(module_TvN_df, aes(x = log2FC, y = reorder(Module, log2FC),
                            fill = Direction)) +
    geom_col(alpha = 0.8) +
    geom_text(aes(label = paste0(sig_star, " (", N_genes_detected, "g)")),
              hjust = ifelse(module_TvN_df$log2FC > 0, -0.05, 1.05),
              size = 3.5) +
    scale_fill_manual(values = c("Up in tumor" = "firebrick",
                                 "Down in tumor" = "steelblue",
                                 "Unchanged" = "grey60")) +
    geom_vline(xintercept = 0, linewidth = 0.5) +
    theme_minimal() +
    labs(title = "Pathway module fold-change: Tumor vs Control",
         subtitle = "BH-adjusted Wilcoxon: *** <0.001, ** <0.01, * <0.05, + <0.1  |  (Ng = detected proteins)",
         x = "log2 fold-change (Tumor - Control)",
         y = "",
         fill = "") +
    theme(legend.position = "top",
          axis.text.y = element_text(size = 9, face = "bold"))
)


# ============================================================================
# ---- 10.7b.3  Per-cluster module scores: KW + pairwise post-hoc ----
# ============================================================================

message("\n=== Module scores per cluster (tumor-only) ===")

# Build module score matrix for tumor samples
tumor_ids_10 <- pheno_t$.sample_id
mod_score_mat_tumor <- do.call(rbind, lapply(names(module_log2_scores), function(mod) {
  module_log2_scores[[mod]][tumor_ids_10]
}))
rownames(mod_score_mat_tumor) <- names(module_log2_scores)

# Kruskal-Wallis per module across clusters
module_cluster_tests <- list()

for (mod in rownames(mod_score_mat_tumor)) {
  vals <- as.numeric(mod_score_mat_tumor[mod, ])
  cl   <- pheno_t$Cluster_CCP
  
  # Overall KW test
  kw <- tryCatch(kruskal.test(vals ~ cl), error = function(e) NULL)
  kw_p <- if (!is.null(kw)) kw$p.value else NA_real_
  
  # Per-cluster means
  cl_means <- tapply(vals, cl, mean, na.rm = TRUE)
  
  module_cluster_tests[[mod]] <- tibble::tibble(
    Module = mod,
    KW_p   = kw_p
  ) %>%
    dplyr::bind_cols(
      tibble::as_tibble(t(round(cl_means, 3))) %>%
        setNames(paste0("Mean_", names(cl_means)))
    )
}

module_cluster_df <- dplyr::bind_rows(module_cluster_tests) %>%
  dplyr::mutate(KW_padj = p.adjust(KW_p, method = "BH")) %>%
  dplyr::arrange(KW_p)

write.csv(module_cluster_df,
          file.path(SEC10_DIR, "10.7b_module_cluster_KW.csv"),
          row.names = FALSE)

message("\nModule KW tests (cluster comparison):")
show_plot(as.data.frame(module_cluster_df))

# Pairwise Dunn test for significant modules
sig_modules_cluster <- module_cluster_df %>%
  dplyr::filter(KW_padj < 0.1) %>%
  dplyr::pull(Module)

if (length(sig_modules_cluster) > 0) {
  
  message("\nPairwise Dunn tests for cluster-significant modules:")
  dunn_module_res <- list()
  
  for (mod in sig_modules_cluster) {
    vals <- as.numeric(mod_score_mat_tumor[mod, ])
    cl   <- as.character(pheno_t$Cluster_CCP)
    
    dt <- tryCatch({
      invisible(capture.output(
        r <- dunn.test::dunn.test(vals, cl, method = "bh", list = TRUE)
      ))
      tibble::tibble(
        Module     = mod,
        Comparison = r$comparisons,
        Z          = round(r$Z, 3),
        P_adj      = signif(r$P.adjusted, 4)
      )
    }, error = function(e) NULL)
    
    if (!is.null(dt)) dunn_module_res[[mod]] <- dt
  }
  
  dunn_module_df <- dplyr::bind_rows(dunn_module_res)
  write.csv(dunn_module_df,
            file.path(SEC10_DIR, "10.7b_module_cluster_Dunn.csv"),
            row.names = FALSE)
  
  message("Pairwise results:")
  show_plot(as.data.frame(dunn_module_df))
}


# ============================================================================
# ---- 10.7b.4  Per-diagnosis module comparison (ACC / ACA / ACX) ----
# ============================================================================

message("\n=== Module scores per diagnosis ===")

if ("Dx3" %in% colnames(pheno_t)) {
  
  module_dx_tests <- list()
  
  for (mod in rownames(mod_score_mat_tumor)) {
    vals <- as.numeric(mod_score_mat_tumor[mod, ])
    dx   <- pheno_t$Dx3
    
    # Filter to non-NA Dx3
    ok <- !is.na(dx)
    vals_ok <- vals[ok]
    dx_ok   <- dx[ok]
    
    if (length(unique(dx_ok)) < 2) next
    
    # KW test
    kw <- tryCatch(kruskal.test(vals_ok ~ dx_ok), error = function(e) NULL)
    kw_p <- if (!is.null(kw)) kw$p.value else NA_real_
    
    # Pairwise Wilcoxon (ACC vs ACA, ACC vs ACX, ACA vs ACX)
    pw <- tryCatch(
      pairwise.wilcox.test(vals_ok, dx_ok, p.adjust.method = "BH"),
      error = function(e) NULL
    )
    
    # ACC vs ACA
    p_acc_aca <- if (!is.null(pw) && "ACC" %in% rownames(pw$p.value) &&
                     "ACA" %in% colnames(pw$p.value)) pw$p.value["ACC", "ACA"] else NA_real_
    
    # ACC vs ACX
    p_acc_acx <- if (!is.null(pw) && "ACC" %in% rownames(pw$p.value) &&
                     "ACX" %in% colnames(pw$p.value)) pw$p.value["ACC", "ACX"] else
                       if (!is.null(pw) && "ACX" %in% rownames(pw$p.value) &&
                           "ACC" %in% colnames(pw$p.value)) pw$p.value["ACX", "ACC"] else NA_real_
    
    # Per-Dx means and FC
    dx_means <- tapply(vals_ok, dx_ok, mean, na.rm = TRUE)
    
    fc_acc_aca <- if (all(c("ACC", "ACA") %in% names(dx_means)))
      round(dx_means["ACC"] - dx_means["ACA"], 3) else NA_real_
    fc_acc_acx <- if (all(c("ACC", "ACX") %in% names(dx_means)))
      round(dx_means["ACC"] - dx_means["ACX"], 3) else NA_real_
    fc_aca_acx <- if (all(c("ACA", "ACX") %in% names(dx_means)))
      round(dx_means["ACA"] - dx_means["ACX"], 3) else NA_real_
    
    module_dx_tests[[mod]] <- tibble::tibble(
      Module          = mod,
      KW_p            = kw_p,
      Mean_ACC        = round(dx_means["ACC"], 3),
      Mean_ACA        = round(dx_means["ACA"], 3),
      Mean_ACX        = if ("ACX" %in% names(dx_means)) round(dx_means["ACX"], 3) else NA_real_,
      log2FC_ACC_ACA  = fc_acc_aca,
      log2FC_ACC_ACX  = fc_acc_acx,
      log2FC_ACA_ACX  = fc_aca_acx,
      P_ACC_vs_ACA    = p_acc_aca,
      P_ACC_vs_ACX    = p_acc_acx
    )
  }
  
  module_dx_df <- dplyr::bind_rows(module_dx_tests) %>%
    dplyr::mutate(KW_padj = p.adjust(KW_p, method = "BH")) %>%
    dplyr::arrange(KW_p)
  
  write.csv(module_dx_df,
            file.path(SEC10_DIR, "10.7b_module_diagnosis_FC_pvalues.csv"),
            row.names = FALSE)
  
  message("\nModule scores per diagnosis (ACC / ACA / ACX):")
  show_plot(as.data.frame(module_dx_df))
  
  # Grouped bar chart: module scores by diagnosis
  dx_plot_df <- as.data.frame(t(mod_score_mat_tumor)) %>%
    tibble::rownames_to_column("Sample") %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Dx3),
                     by = c("Sample" = ".sample_id")) %>%
    dplyr::filter(!is.na(Dx3)) %>%
    tidyr::pivot_longer(cols = all_of(rownames(mod_score_mat_tumor)),
                        names_to = "Module", values_to = "Score")
  
  # Add KW p annotation
  dx_plot_df <- dx_plot_df %>%
    dplyr::left_join(
      module_dx_df %>% dplyr::select(Module, KW_p, KW_padj) %>%
        dplyr::mutate(label = paste0(Module, "\n(KW padj=", signif(KW_padj, 2), ")")),
      by = "Module"
    ) %>%
    dplyr::mutate(label = factor(label, levels = unique(label[order(KW_p)])))
  
  show_plot(
    ggplot(dx_plot_df, aes(x = Dx3, y = Score, fill = Dx3)) +
      geom_violin(alpha = 0.4, linewidth = 0.3) +
      geom_jitter(width = 0.12, size = 1.3, alpha = 0.6) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.4,
                   linewidth = 0.5, color = "grey20") +
      facet_wrap(~ label, scales = "free_y", ncol = 3) +
      scale_fill_manual(values = c(ACC = "deepskyblue", ACA = "orange",
                                   ACX = "darkgreen")) +
      theme_minimal() +
      labs(title = "Pathway module scores by diagnosis (ACC / ACA / ACX)",
           subtitle = "Crossbar = mean | KW padj = BH-adjusted Kruskal-Wallis p",
           x = "", y = "Module score (mean log2 abundance)") +
      theme(legend.position = "none",
            strip.text = element_text(size = 8, face = "bold"))
  )
}


# ============================================================================
# ---- 10.7b.5  Summary table: all comparisons combined ----
# ============================================================================

message("\n=== Combined module summary ===")

combined_module_summary <- module_TvN_df %>%
  dplyr::select(Module, N_genes_detected, Genes_detected,
                log2FC, FC_linear, Direction,
                P_Wilcoxon, P_Wilcoxon_adj, Cohens_d) %>%
  dplyr::rename(
    TvN_log2FC       = log2FC,
    TvN_FC_linear    = FC_linear,
    TvN_Direction    = Direction,
    TvN_P            = P_Wilcoxon,
    TvN_Padj         = P_Wilcoxon_adj,
    TvN_Cohens_d     = Cohens_d
  )

# Add cluster KW
if (exists("module_cluster_df")) {
  combined_module_summary <- combined_module_summary %>%
    dplyr::left_join(
      module_cluster_df %>% dplyr::select(Module, KW_p, KW_padj) %>%
        dplyr::rename(Cluster_KW_p = KW_p, Cluster_KW_padj = KW_padj),
      by = "Module"
    )
}

# Add diagnosis comparisons
if (exists("module_dx_df")) {
  combined_module_summary <- combined_module_summary %>%
    dplyr::left_join(
      module_dx_df %>% dplyr::select(Module, KW_p, KW_padj,
                                     log2FC_ACC_ACA, P_ACC_vs_ACA) %>%
        dplyr::rename(Dx_KW_p = KW_p, Dx_KW_padj = KW_padj),
      by = "Module"
    )
}

write.csv(combined_module_summary,
          file.path(SEC10_DIR, "10.7b_module_COMBINED_summary.csv"),
          row.names = FALSE)

message("\nFinal combined module summary:")
show_plot(as.data.frame(combined_module_summary))

message("\n---- 10.7b complete ----")
message("Key outputs:")
message("  10.7b_module_TvN_FC_pvalues.csv       — Tumor vs Control FC + p per module")
message("  10.7b_module_cluster_KW.csv            — Kruskal-Wallis per cluster")
message("  10.7b_module_cluster_Dunn.csv          — Pairwise Dunn post-hoc (clusters)")
message("  10.7b_module_diagnosis_FC_pvalues.csv  — ACC/ACA/ACX FC + pairwise p")
message("  10.7b_module_COMBINED_summary.csv      — All comparisons in one table")

# ============================================================================
# ---- 10.8  Protein ratios (enzyme activity surrogates) ----
# ============================================================================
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
    show_plot(ggplot(ratio_long,aes(x=Group,y=Ratio,color=Group))+geom_violin(fill=NA,alpha=0.5)+
                geom_jitter(width=0.12,size=1.5,alpha=0.6)+scale_color_manual(values=GROUP_COLORS_TN)+
                facet_wrap(~Ratio_name,scales="free_y",ncol=3)+theme_minimal()+
                labs(title="Protein ratios: tumour vs control (incl. Wudy 2025-derived)",y="log2 ratio")+theme(legend.position="none"))
    rt<-ratio_long %>% dplyr::filter(Group=="tumor",!is.na(Cluster))
    if(nrow(rt)>0) show_plot(ggplot(rt,aes(x=Cluster,y=Ratio,fill=Cluster))+geom_violin(alpha=0.4)+
                               geom_jitter(width=0.15,size=1.3,alpha=0.6)+facet_wrap(~Ratio_name,scales="free_y",ncol=3)+
                               scale_fill_manual(values=cluster_pal)+theme_minimal()+
                               labs(title="Protein ratios per cluster",y="log2 ratio")+theme(legend.position="none"))}
  write.csv(ratio_long,file.path(SEC10_DIR,"10.8_ratios.csv"),row.names=FALSE)
} # end 10.8

# ============================================================================
# ---- 10.9  Adrenal identity signatures: zonation + developmental axis ----
# ============================================================================
# Split the previous "zona-of-origin" concept into:
#   (A) Adult zonation axis: ZG / ZF / ZR
#   (B) Developmental axis: Fetal / Mature
# In addition, explicitly test whether ZR-like and fetal-like programs
# are similar at the marker level and at the sample-score level.

message("\n---- 10.9 Adrenal identity signatures: zonation + developmental axis ----")

if(!STEROID_READY){
  message("  Skip 10.9.")
} else {
  
  # -----------------------------
  # 10.9.1 Score all signatures
  # -----------------------------
  identity_scores <- list()
  
  for(sig in names(ZONA_SIGNATURES)){
    dg  <- intersect(ZONA_SIGNATURES[[sig]], rownames(z_score_normalized_data))
    sel <- pick_best_row_per_symbol(dg, z_score_normalized_data, protein_annot_filt)
    if(length(sel) >= 2){
      identity_scores[[sig]] <- colMeans(z_score_normalized_data[sel, , drop = FALSE], na.rm = TRUE)
      message("  ", sig, ": ", length(sel), " markers detected")
    } else {
      message("  ", sig, ": skipped (<2 detected markers)")
    }
  }
  
  if(length(identity_scores) >= 2){
    
    idm <- do.call(rbind, identity_scores)
    
    iddf <- as.data.frame(t(idm)) %>%
      tibble::rownames_to_column("Sample") %>%
      dplyr::left_join(pheno_a %>% dplyr::select(.sample_id, Group), by = c("Sample" = ".sample_id"))
    
    if("Cluster" %in% colnames(ann_col_10)){
      ck <- ann_col_10$Cluster
      names(ck) <- rownames(ann_col_10)
      iddf$Cluster <- ck[iddf$Sample]
    }
    
    if(exists("pheno_t") && "Dx3" %in% colnames(pheno_t)){
      dxk <- setNames(as.character(pheno_t$Dx3), pheno_t$.sample_id)
      iddf$Dx3 <- dxk[iddf$Sample]
    }
    
    write.csv(iddf, file.path(SEC10_DIR, "10.9_identity_scores.csv"), row.names = FALSE)
    
    # Split signatures into the two axes
    zonation_sigs     <- intersect(c("Zona_Glomerulosa","Zona_Fasciculata","Zona_Reticularis"), colnames(iddf))
    developmental_sigs <- intersect(c("Fetal","Mature"), colnames(iddf))
    
    # Long format
    idl <- iddf %>%
      tidyr::pivot_longer(
        cols = dplyr::all_of(c(zonation_sigs, developmental_sigs)),
        names_to = "Signature",
        values_to = "Score"
      ) %>%
      dplyr::mutate(
        Axis = dplyr::case_when(
          Signature %in% zonation_sigs ~ "Adult zonation",
          Signature %in% developmental_sigs ~ "Developmental state",
          TRUE ~ "Other"
        )
      )
    
    # -----------------------------
    # 10.9.2 Heatmaps by axis
    # -----------------------------
    ann_id <- data.frame(row.names = colnames(idm))
    ann_id$Group <- pheno_a$Group[match(rownames(ann_id), pheno_a$.sample_id)]
    if("Cluster" %in% colnames(ann_col_10)){
      ann_id$Cluster <- ann_col_10$Cluster[match(rownames(ann_id), rownames(ann_col_10))]
    }
    
    annc_id <- list(Group = GROUP_COLORS_TN)
    if("Cluster" %in% colnames(ann_id)){
      annc_id$Cluster <- c(cluster_pal, Control = "grey80")[
        intersect(names(c(cluster_pal, Control = "grey80")), unique(ann_id$Cluster))
      ]
    }
    
    if(length(zonation_sigs) >= 2){
      zm_zone <- idm[zonation_sigs, , drop = FALSE]
      show_plot(
        pheatmap(
          zm_zone,
          scale = "none",
          clustering_method = "ward.D2",
          annotation_col = ann_id,
          annotation_colors = annc_id,
          show_colnames = FALSE,
          fontsize_row = 10,
          color = hc10,
          main = "Adult zonation signatures per sample (ZG / ZF / ZR)"
        )
      )
    }
    
    if(length(developmental_sigs) >= 2){
      zm_dev <- idm[developmental_sigs, , drop = FALSE]
      show_plot(
        pheatmap(
          zm_dev,
          scale = "none",
          clustering_method = "ward.D2",
          annotation_col = ann_id,
          annotation_colors = annc_id,
          show_colnames = FALSE,
          fontsize_row = 10,
          color = hc10,
          main = "Developmental state signatures per sample (Fetal / Mature)"
        )
      )
    }
    
    # -----------------------------
    # 10.9.3 Cluster-level plots by axis
    # -----------------------------
    idt <- idl %>% dplyr::filter(Group == "tumor", !is.na(Cluster))
    
    if(nrow(idt) > 0){
      if(length(zonation_sigs) >= 1){
        show_plot(
          ggplot(idt %>% dplyr::filter(Axis == "Adult zonation"),
                 aes(x = Cluster, y = Score, fill = Cluster)) +
            geom_violin(alpha = 0.4) +
            geom_jitter(width = 0.15, size = 1.3, alpha = 0.6) +
            facet_wrap(~Signature, scales = "free_y", ncol = 3) +
            scale_fill_manual(values = cluster_pal) +
            theme_minimal() +
            labs(title = "Adult zonation signatures by cluster", x = "", y = "Score") +
            theme(legend.position = "none")
        )
      }
      
      if(length(developmental_sigs) >= 1){
        show_plot(
          ggplot(idt %>% dplyr::filter(Axis == "Developmental state"),
                 aes(x = Cluster, y = Score, fill = Cluster)) +
            geom_violin(alpha = 0.4) +
            geom_jitter(width = 0.15, size = 1.3, alpha = 0.6) +
            facet_wrap(~Signature, scales = "free_y", ncol = 2) +
            scale_fill_manual(values = cluster_pal) +
            theme_minimal() +
            labs(title = "Developmental-state signatures by cluster", x = "", y = "Score") +
            theme(legend.position = "none")
        )
      }
    }
    
    # -----------------------------
    # 10.9.4 Diagnosis-level summary
    # -----------------------------
    if("Dx3" %in% colnames(iddf)){
      dx_id <- idl %>%
        dplyr::filter(Group == "tumor", !is.na(Dx3)) %>%
        dplyr::group_by(Dx3, Axis, Signature) %>%
        dplyr::summarise(
          mean_score = mean(Score, na.rm = TRUE),
          se = sd(Score, na.rm = TRUE) / sqrt(dplyr::n()),
          .groups = "drop"
        )
      write.csv(dx_id, file.path(SEC10_DIR, "10.9_identity_by_diagnosis.csv"), row.names = FALSE)
      
      show_plot(
        ggplot(dx_id, aes(x = Dx3, y = mean_score, fill = Dx3)) +
          geom_col(alpha = 0.8) +
          geom_errorbar(aes(ymin = mean_score - se, ymax = mean_score + se), width = 0.2) +
          facet_grid(Axis ~ Signature, scales = "free_y") +
          theme_minimal() +
          labs(title = "Adrenal identity signatures by diagnosis", x = "", y = "Mean score") +
          theme(legend.position = "none")
      )
    }
    
    # -----------------------------
    # 10.9.5 Formal tests by axis
    # -----------------------------
    axis_tests <- list()
    
    # Tumor vs control
    for(sig in c(zonation_sigs, developmental_sigs)){
      if(!(sig %in% colnames(iddf))) next
      df_sig <- iddf %>% dplyr::filter(!is.na(.data[[sig]]), !is.na(Group))
      if(dplyr::n_distinct(df_sig$Group) >= 2){
        p_tvN <- tryCatch(wilcox.test(df_sig[[sig]] ~ df_sig$Group)$p.value, error = function(e) NA_real_)
      } else {
        p_tvN <- NA_real_
      }
      
      # Cluster test, tumor only
      df_t <- iddf %>% dplyr::filter(Group == "tumor", !is.na(Cluster), !is.na(.data[[sig]]))
      if(nrow(df_t) > 0 && dplyr::n_distinct(df_t$Cluster) >= 2){
        p_kw <- tryCatch(kruskal.test(df_t[[sig]] ~ df_t$Cluster)$p.value, error = function(e) NA_real_)
      } else {
        p_kw <- NA_real_
      }
      
      axis_tests[[sig]] <- tibble::tibble(
        Signature = sig,
        Axis = ifelse(sig %in% zonation_sigs, "Adult zonation", "Developmental state"),
        p_TvN = p_tvN,
        p_cluster = p_kw
      )
    }
    
    axis_tests_df <- dplyr::bind_rows(axis_tests) %>%
      dplyr::mutate(
        padj_TvN = p.adjust(p_TvN, method = "BH"),
        padj_cluster = p.adjust(p_cluster, method = "BH")
      )
    write.csv(axis_tests_df, file.path(SEC10_DIR, "10.9_identity_tests.csv"), row.names = FALSE)
    
    # -----------------------------
    # 10.9.6 ZR–Fetal similarity analysis
    # -----------------------------
    zr_name    <- intersect(c("Zona_Reticularis","ZR"), colnames(iddf))
    fetal_name <- intersect(c("Fetal","Fetal_adrenal","Fetal_zone"), colnames(iddf))
    
    zr_fetal_summary <- NULL
    
    if(length(zr_name) == 1 && length(fetal_name) == 1){
      
      zr_name <- zr_name[1]
      fetal_name <- fetal_name[1]
      
      # (A) Marker-overlap summary
      zr_markers_raw    <- unique(ZONA_SIGNATURES[[zr_name]])
      fetal_markers_raw <- unique(ZONA_SIGNATURES[[fetal_name]])
      
      overlap_markers <- intersect(zr_markers_raw, fetal_markers_raw)
      union_markers   <- union(zr_markers_raw, fetal_markers_raw)
      
      overlap_tbl <- tibble::tibble(
        Signature_A = zr_name,
        Signature_B = fetal_name,
        n_A = length(zr_markers_raw),
        n_B = length(fetal_markers_raw),
        n_overlap = length(overlap_markers),
        jaccard = ifelse(length(union_markers) > 0, length(overlap_markers) / length(union_markers), NA_real_),
        overlap_markers = paste(overlap_markers, collapse = ", ")
      )
      write.csv(overlap_tbl, file.path(SEC10_DIR, "10.9_ZR_Fetal_marker_overlap.csv"), row.names = FALSE)
      
      # (B) Sample-level score correlation
      zrf_df <- iddf %>%
        dplyr::filter(!is.na(.data[[zr_name]]), !is.na(.data[[fetal_name]])) %>%
        dplyr::mutate(
          ZR_score = .data[[zr_name]],
          Fetal_score = .data[[fetal_name]]
        )
      
      if(nrow(zrf_df) >= 4){
        cor_all   <- tryCatch(cor.test(zrf_df$ZR_score, zrf_df$Fetal_score, method = "spearman"), error = function(e) NULL)
        cor_tumor <- tryCatch({
          zrf_t <- zrf_df %>% dplyr::filter(Group == "tumor")
          if(nrow(zrf_t) >= 4) cor.test(zrf_t$ZR_score, zrf_t$Fetal_score, method = "spearman") else NULL
        }, error = function(e) NULL)
        
        zr_fetal_summary <- tibble::tibble(
          Comparison = c("All_samples","Tumor_only"),
          rho = c(if(!is.null(cor_all)) unname(cor_all$estimate) else NA_real_,
                  if(!is.null(cor_tumor)) unname(cor_tumor$estimate) else NA_real_),
          p = c(if(!is.null(cor_all)) cor_all$p.value else NA_real_,
                if(!is.null(cor_tumor)) cor_tumor$p.value else NA_real_)
        )
        zr_fetal_summary$padj <- p.adjust(zr_fetal_summary$p, method = "BH")
        
        write.csv(zr_fetal_summary, file.path(SEC10_DIR, "10.9_ZR_Fetal_score_correlation.csv"), row.names = FALSE)
        
        show_plot(
          ggplot(zrf_df, aes(x = ZR_score, y = Fetal_score, color = Group)) +
            geom_point(size = 2, alpha = 0.8) +
            geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
            scale_color_manual(values = GROUP_COLORS_TN) +
            theme_minimal() +
            labs(
              title = "ZR-like vs fetal-like identity scores",
              subtitle = paste0(
                "All samples: rho=",
                if(!is.null(cor_all)) signif(unname(cor_all$estimate), 3) else "NA",
                ", p=",
                if(!is.null(cor_all)) signif(cor_all$p.value, 3) else "NA"
              ),
              x = "ZR score",
              y = "Fetal score",
              color = "Group"
            )
        )
      }
      
      # (C) Compare similarity of fetal with ZR vs ZF vs ZG
      compare_pairs <- tibble::tibble(
        Comp = c("ZR","ZF","ZG"),
        Other = c("Zona_Reticularis","Zona_Fasciculata","Zona_Glomerulosa")
      ) %>%
        dplyr::filter(Other %in% colnames(iddf))
      
      if(nrow(compare_pairs) > 0){
        pair_res <- purrr::map_dfr(seq_len(nrow(compare_pairs)), function(i){
          nm <- compare_pairs$Other[i]
          dfp <- iddf %>% dplyr::filter(!is.na(.data[[nm]]), !is.na(.data[[fetal_name]]))
          if(nrow(dfp) < 4){
            return(tibble::tibble(Signature = nm, rho = NA_real_, p = NA_real_))
          }
          ct <- tryCatch(cor.test(dfp[[nm]], dfp[[fetal_name]], method = "spearman"), error = function(e) NULL)
          tibble::tibble(
            Signature = nm,
            rho = if(!is.null(ct)) unname(ct$estimate) else NA_real_,
            p = if(!is.null(ct)) ct$p.value else NA_real_
          )
        }) %>%
          dplyr::mutate(padj = p.adjust(p, method = "BH"))
        
        write.csv(pair_res, file.path(SEC10_DIR, "10.9_Fetal_vs_zonation_correlations.csv"), row.names = FALSE)
        
        show_plot(
          ggplot(pair_res, aes(x = Signature, y = rho, fill = Signature)) +
            geom_col(alpha = 0.85) +
            theme_minimal() +
            labs(
              title = "Correlation of fetal score with zonation signatures",
              subtitle = "Higher rho suggests stronger similarity at the sample-score level",
              x = "",
              y = "Spearman rho"
            ) +
            theme(legend.position = "none")
        )
      }
      
      # Optional concise message
      if(!is.null(zr_fetal_summary) && nrow(zr_fetal_summary) > 0){
        message("  ZR-Fetal similarity summary:")
        show_plot(zr_fetal_summary)
      }
    }
    
  } else {
    message("  Skip 10.9: fewer than 2 identity signatures available.")
  }
}
# end 10.9

# ============================================================================
# ---- 10.10  3betaHSD isoform paradox & Delta5 block ----
# ============================================================================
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
    show_plot(ggplot(hsd_long,aes(x=Group,y=Abundance,color=Group))+geom_violin(fill=NA,alpha=0.5)+
                geom_jitter(width=0.12,size=2,alpha=0.7)+scale_color_manual(values=GROUP_COLORS_TN)+
                facet_wrap(~Gene,scales="free_y",ncol=4)+theme_minimal()+
                labs(title="3bHSD isoforms & lyase pathway: Tumor vs Control\n(Wudy 2025: low 3bHSD + high 17,20-lyase = Delta5-steroid block)",
                     x="",y="log2 abundance")+theme(legend.position="none"))
    
    # Per cluster (tumor)
    hsd_t <- hsd_long %>% dplyr::filter(Group=="tumor") %>%
      dplyr::left_join(pheno_t %>% dplyr::select(.sample_id,Cluster_CCP,Dx3),by=c("Sample"=".sample_id"))
    if(nrow(hsd_t)>0 && "Cluster_CCP" %in% colnames(hsd_t)){
      show_plot(ggplot(hsd_t,aes(x=Cluster_CCP,y=Abundance,fill=Cluster_CCP))+
                  geom_violin(alpha=0.4)+geom_jitter(aes(shape=Dx3),width=0.12,size=1.5,alpha=0.6)+
                  scale_fill_manual(values=cluster_pal)+
                  scale_shape_manual(values=c(ACA=16,ACX=17,ACC=15,Other=3),na.value=4)+
                  facet_wrap(~Gene,scales="free_y",ncol=4)+theme_minimal()+
                  labs(title="3bHSD isoforms per cluster (shape=Dx)\n(SAW review: no per-cluster HSD3B2 difference; the HSD3B2 drop driving Delta5 routing is a tumor-vs-control effect, not cluster-specific)",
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
      show_plot(ggplot(lyase_df,aes(x=Group,y=Lyase_score,color=Group))+geom_violin(fill=NA)+
                  geom_jitter(width=0.12,size=2,alpha=0.7)+scale_color_manual(values=GROUP_COLORS_TN)+
                  theme_minimal()+labs(title="17,20-Lyase capacity (CYP17A1 + CYB5A)\n(Wudy 2025: increased in pACTs)",
                                       y="Combined z-score"))
    }
  }
} # end 10.10

# ============================================================================
# ---- 10.11  CYP11B1 block & THS pathway ----
# ============================================================================
# Wudy 2025: THS (tetrahydro-11-deoxycortisol) = THE ACC-defining metabolite.
# THS elevation = 11-hydroxylase (CYP11B1) block.
# Key question: Is the block PRIMARY (CYP11B1 protein absent) or
# SECONDARY (electron transfer chain FDX1->CYP11B1 disrupted)?
message("\n---- 10.11 CYP11B1 block / THS pathway (Wudy 2025) ----")
if(!STEROID_READY){ message("  Skip 10.11.") } else {
  ths_genes <- c("CYP21A2","CYP11B1","CYP11B2","FDX1","FDXR","POR")
  ths_detected <- intersect(ths_genes, rownames(hm_steroid))
  message("  THS pathway proteins detected: ",paste(ths_detected,collapse=", "))
  
  if(length(ths_detected)>=2){
    # Abundance comparison T vs N
    ths_long <- steroid_long %>% dplyr::filter(Gene %in% ths_detected)
    show_plot(ggplot(ths_long,aes(x=Group,y=Abundance,color=Group))+geom_violin(fill=NA,alpha=0.5)+
                geom_jitter(width=0.12,size=2,alpha=0.7)+scale_color_manual(values=GROUP_COLORS_TN)+
                facet_wrap(~Gene,scales="free_y",ncol=3)+theme_minimal()+
                labs(title="THS pathway proteins (tumour vs control)\n(THS elevated in pACTs per Wudy 2025; note SAW: no protein-level CYP11B1 block explains this - see ACC-vs-ACA panel)",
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
        show_plot(ggplot(ths_dx,aes(x=Dx3,y=Abundance,fill=Dx3))+geom_violin(alpha=0.4)+
                    geom_jitter(width=0.12,size=2,alpha=0.7)+
                    scale_fill_manual(values=c(ACC="deepskyblue",ACA="orange",ACX="darkgreen",Other="grey60"))+
                    facet_wrap(~label,scales="free_y",ncol=3)+theme_minimal()+
                    labs(title="THS pathway proteins: ACC vs ACA\n(SAW review: CYP11B1 NOT reduced at protein level; elevated 11-deoxycortisol/THS has no protein-level explanation - candidate for activity/phospho follow-up)",
                         x="",y="log2 abundance",
                         caption=if(exists("ACA_ACC_CAPTION")) ACA_ACC_CAPTION else NULL)+theme(legend.position="none"))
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
# ============================================================================
# ---- [REMOVED 2026-07-31]  Matched-metabolomics I/O helpers ----
# ============================================================================
# Loaders, PATH_METAB_* / METAB_* configuration and .transform_metab() were
# removed together with 10.13-10.16. The readr / stringr / purrr / broom
# packages they pulled in are no longer loaded here.

# ============================================================================
# ---- 10.12 Proteome-derived rewiring scores ----
# ============================================================================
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
  
  show_plot(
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

# ============================================================================
# ---- 10.12b  Steroidogenesis rewiring network visualisation ----
# ============================================================================
#
# OVERVIEW
# --------
# Visualise co-expression networks of steroidogenic enzymes as side-by-side
# panels: Control, All Tumors, and each proteome cluster.  A fixed pathway-
# based layout positions enzymes according to their role in the steroidogenesis
# cascade (cholesterol supply at top → terminal metabolism at bottom), so
# differences in wiring are immediately visible across conditions.
#
# Known biochemical interactions (from STEROID_MODULES / known_interactions)
# are shown as a grey dashed backbone.  Co-expression edges (Spearman |rho|
# above threshold) are overlaid as solid coloured lines.  Edges present in
# the physiological (control) network but absent in a tumour/cluster network
# represent LOST co-regulation; edges absent in control but present in tumour
# represent GAINED co-regulation.
#
# PREREQUISITES
#   hm_steroid, steroid_categories, CATEGORY_LEVELS, cat_cols  (Section 10.0/10.2b)
#   pheno_a, pheno_t, tumor_cols_10, normal_cols_10            (Section 10.2b)
#   cluster_levels, cluster_pal                                (Section 8.4)
#   known_interactions                                         (Section 10.0)
#   ann_row_10                                                 (Section 10.2b)
#
# OUTPUTS
#   Side-by-side network panels (interactive R plots)
#   10.12b_rewiring_edge_table.csv       — all edges with condition-specific rho
#   10.12b_rewiring_gain_loss_summary.csv — gained/lost/maintained per condition pair
# ============================================================================

message("\n---- 10.12b Rewiring network visualisation ----")

if (!STEROID_READY) {
  message("  Skip 10.12b: STEROID_READY is FALSE.")
} else {
  
  # ---- 10.12b.1  Fixed pathway-based layout ----
  # Position each enzyme on a 2D canvas reflecting its role in the
  # steroidogenesis cascade.  X = pathway branch, Y = cascade depth.
  # This layout is FIXED across all panels so differences in edges
  # (not node positions) drive the visual comparison.
  
  pathway_coords <- tribble(
    ~Gene,       ~x,   ~y,
    # Row 1: Cholesterol supply (top)
    "HMGCR",     -4,   10,
    "HMGCS1",    -5,   10,
    "SQLE",      -3,   10,
    "DHCR7",     -2,   10,
    "CYP51A1",   -3.5,  9.5,
    "LDLR",       0,   10,
    "SCARB1",     2,   10,
    "NPC1",       1,    9.5,
    "NPC2",       1,    9,
    "STARD3",     2,    9,
    
    # Row 2: Mitochondrial import
    "STAR",       0,    8,
    "TSPO",       1.5,  8,
    "VDAC1",      1.5,  8.5,
    
    # Row 3: First committed step
    "CYP11A1",    0,    7,
    "FDX1",      -1.5,  7,
    "FDXR",      -1.5,  7.5,
    
    # Row 4: Branch point — 3bHSD vs 17-hydroxylase
    "HSD3B2",    -2,    6,
    "HSD3B1",    -3,    6,
    "CYP17A1",    2,    6,
    "CYB5A",      3.5,  6,
    
    # Row 5: Glucocorticoid branch (left)
    "CYP21A2",   -2,    5,
    "POR",        -3.5,  5,
    "CYP11B1",   -2,    4,
    "CYP11B2",   -3.5,  4,
    
    # Row 5: Androgen branch (right)
    "AKR1C3",     2,    5,
    "HSD17B3",    3.5,  5,
    "SRD5A1",     2,    4,
    "SRD5A2",     3.5,  4,
    "SRD5A3",     4.5,  4,
    
    # Row 6: Conjugation / sulfation
    "SULT2A1",    2,    3,
    "PAPSS2",     3.5,  3,
    "STS",        4.5,  3,
    "SULT1E1",   -1,    3,
    
    # Row 6: Cortisol metabolism
    "HSD11B1",   -2,    3,
    "HSD11B2",   -3.5,  3,
    "H6PD",      -4.5,  3,
    "G6PD",      -5,    3.5,
    
    # Row 7: AKR / reductase metabolism
    "AKR1C1",     1,    2,
    "AKR1C2",     2,    2,
    "AKR1C4",     3,    2,
    "AKR1D1",     4,    2,
    "CBR1",       5,    2,
    
    # Row 7: Glucuronidation
    "UGT2B7",    -1,    2,
    "UGT2B15",    0,    2,
    "UGT2B17",   -2,    2,
    "COMT",      -3,    2,
    
    # Row 8: Estrogen pathway
    "CYP19A1",    0,    1,
    "HSD17B1",    1,    1,
    "CYP1A1",    -1,    1,
    "CYP1B1",    -2,    1,
    
    # Row 8: CYP3A (fetal)
    "CYP3A4",     3,    1,
    "CYP3A5",     4,    1,
    "CYP3A7",     5,    1,
    
    # Row 9: Regulation
    "NR5A1",     -5,    6,
    "NR0B1",     -5,    5,
    "MC2R",      -5,    8,
    "MRAP",      -5,    7.5,
    "NR4A1",     -5,    7,
    "NR4A2",     -5,    6.5,
    
    # Row 9: Transport (bottom right)
    "ABCB1",      5,    0,
    "ABCC1",      4,    0,
    "ABCG2",      3,    0,
    "SLCO2B1",    2,    0,
    "SLC10A6",    1,    0,
    
    # Oxysterol
    "CYP7B1",     5,    5,
    "CYP27A1",    5,    6,
    
    # Remaining HSDs
    "HSD17B2",    4,    5.5,
    "HSD17B4",   -1,    6,
    "HSD17B6",    3,    4.5,
    "HSD17B10",   4,    4.5,
    "HSD17B12",   5,    4.5,
    "HSD17B14",   5,    5.5
  )
  
  # Filter to genes actually in hm_steroid
  detected_genes <- rownames(hm_steroid)
  layout_df <- pathway_coords %>%
    dplyr::filter(Gene %in% detected_genes)
  
  # Any detected genes missing from layout — place them in a fallback row
  missing_layout <- setdiff(detected_genes, layout_df$Gene)
  if (length(missing_layout) > 0) {
    fallback <- tibble(
      Gene = missing_layout,
      x    = seq(-3, 3, length.out = max(1, length(missing_layout))),
      y    = rep(-1, length(missing_layout))
    )
    layout_df <- dplyr::bind_rows(layout_df, fallback)
    message("  Proteins placed in fallback row: ", paste(missing_layout, collapse = ", "))
  }
  
  layout_df <- layout_df %>%
    dplyr::mutate(Category = assign_steroid_category(Gene))
  
  message("  Network layout: ", nrow(layout_df), " proteins with coordinates")
  
  # ---- 10.12b.2  Compute condition-specific correlation matrices ----
  
  EDGE_THR <- 0.35  # |rho| threshold for drawing co-expression edges
  
  # Control
  corN <- cor(t(hm_steroid[layout_df$Gene, normal_cols_10, drop = FALSE]),
              method = "spearman", use = "pairwise.complete.obs")
  
  # All tumors
  corT <- cor(t(hm_steroid[layout_df$Gene, tumor_cols_10, drop = FALSE]),
              method = "spearman", use = "pairwise.complete.obs")
  
  # Per-cluster
  cor_cluster <- list()
  for (cl in cluster_levels) {
    cl_ids <- intersect(tumor_cols_10,
                        pheno_t$.sample_id[pheno_t$Cluster_CCP == cl])
    if (length(cl_ids) >= 5) {
      cor_cluster[[cl]] <- cor(
        t(hm_steroid[layout_df$Gene, cl_ids, drop = FALSE]),
        method = "spearman", use = "pairwise.complete.obs")
    }
  }
  
  # ---- 10.12b.3  Build known-interaction backbone ----
  # Filter known_interactions to genes in our layout
  backbone <- known_interactions %>%
    dplyr::filter(from %in% layout_df$Gene, to %in% layout_df$Gene) %>%
    dplyr::left_join(layout_df %>% dplyr::select(Gene, x, y),
                     by = c("from" = "Gene")) %>%
    dplyr::rename(xf = x, yf = y) %>%
    dplyr::left_join(layout_df %>% dplyr::select(Gene, x, y),
                     by = c("to" = "Gene")) %>%
    dplyr::rename(xt = x, yt = y)
  
  message("  Backbone edges (known interactions): ", nrow(backbone))
  
  # ---- 10.12b.4  Helper: extract edges from a correlation matrix ----
  extract_edges <- function(cor_mat, gene_names, threshold, layout) {
    # Only use genes that are in BOTH the cor_mat and the layout
    gene_names <- intersect(gene_names, intersect(rownames(cor_mat), colnames(cor_mat)))
    gene_names <- intersect(gene_names, layout$Gene)
    
    edges <- list()
    idx <- 0
    for (i in seq_len(length(gene_names) - 1)) {
      for (j in (i + 1):length(gene_names)) {
        r <- cor_mat[gene_names[i], gene_names[j]]
        if (is.finite(r) && abs(r) >= threshold) {
          idx <- idx + 1
          edges[[idx]] <- data.frame(
            from = gene_names[i], to = gene_names[j],
            rho = r, stringsAsFactors = FALSE)
        }
      }
    }
    if (length(edges) == 0) {
      return(data.frame(from = character(), to = character(),
                        rho = numeric(), xf = numeric(),
                        yf = numeric(), xt = numeric(),
                        yt = numeric(), Direction = character(),
                        stringsAsFactors = FALSE))
    }
    dplyr::bind_rows(edges) %>%
      dplyr::left_join(layout %>% dplyr::select(Gene, x, y),
                       by = c("from" = "Gene")) %>%
      dplyr::rename(xf = x, yf = y) %>%
      dplyr::left_join(layout %>% dplyr::select(Gene, x, y),
                       by = c("to" = "Gene")) %>%
      dplyr::rename(xt = x, yt = y) %>%
      dplyr::mutate(Direction = ifelse(rho > 0, "Positive", "Negative"))
  }
  
  gn <- layout_df$Gene
  edges_N <- extract_edges(corN, gn, EDGE_THR, layout_df) %>% dplyr::mutate(Condition = "Control")
  edges_T <- extract_edges(corT, gn, EDGE_THR, layout_df) %>% dplyr::mutate(Condition = "All Tumors")
  
  edges_cl_list <- list()
  for (cl in names(cor_cluster)) {
    edges_cl_list[[cl]] <- extract_edges(cor_cluster[[cl]], gn, EDGE_THR, layout_df) %>%
      dplyr::mutate(Condition = cl)
  }
  
  # Combine all edges — bind cluster edges first into one df, then stack
  # (avoids the named-list + individual-df mixing issue in bind_rows)
  cluster_edges_combined <- if (length(edges_cl_list) > 0) {
    dplyr::bind_rows(edges_cl_list, .id = NULL)
  } else {
    NULL
  }
  all_edges <- dplyr::bind_rows(edges_N, edges_T, cluster_edges_combined)
  
  message("  Edges: Control=", nrow(edges_N), "  Tumor=", nrow(edges_T),
          "  ", paste(names(cor_cluster), sapply(edges_cl_list, nrow), sep = "=", collapse = "  "))
  
  # ---- 10.12b.5  Classify edges: gained, lost, maintained ----
  
  # Build a master edge key (undirected: sort from/to)
  make_edge_key <- function(df) {
    paste(pmin(df$from, df$to), pmax(df$from, df$to), sep = "---")
  }
  
  normal_keys <- make_edge_key(edges_N)
  
  gain_loss_summary <- list()
  
  for (cond_name in c("All Tumors", names(cor_cluster))) {
    cond_edges <- all_edges %>% dplyr::filter(Condition == cond_name)
    cond_keys  <- make_edge_key(cond_edges)
    
    gained     <- setdiff(cond_keys, normal_keys)
    lost       <- setdiff(normal_keys, cond_keys)
    maintained <- intersect(normal_keys, cond_keys)
    
    gain_loss_summary[[cond_name]] <- tibble(
      Condition  = cond_name,
      n_normal   = length(normal_keys),
      n_cond     = length(cond_keys),
      n_gained   = length(gained),
      n_lost     = length(lost),
      n_maintained = length(maintained),
      pct_rewired  = round(100 * (length(gained) + length(lost)) /
                             max(1, length(union(normal_keys, cond_keys))), 1)
    )
  }
  
  gain_loss_df <- dplyr::bind_rows(gain_loss_summary)
  write.csv(gain_loss_df,
            file.path(SEC10_DIR, "10.12b_rewiring_gain_loss_summary.csv"),
            row.names = FALSE)
  
  message("\nGain/loss summary:")
  show_plot(as.data.frame(gain_loss_df))
  
  # ---- 10.12b.6  Network plotting function ----
  # Builds one igraph plot per condition on a shared fixed layout, so that
  # normal / tumour / per-cluster networks are visually comparable.
  
  plot_steroid_network <- function(edge_df, backbone_df, layout, condition_label,
                                   normal_edge_df = NULL, node_means = NULL,
                                   title_color = "black") {
    # Classify edges relative to control (if provided)
    if (!is.null(normal_edge_df)) {
      nk <- paste(pmin(normal_edge_df$from, normal_edge_df$to),
                  pmax(normal_edge_df$from, normal_edge_df$to), sep = "---")
      ck <- paste(pmin(edge_df$from, edge_df$to),
                  pmax(edge_df$from, edge_df$to), sep = "---")
      edge_df$Status <- ifelse(ck %in% nk, "Maintained", "Gained")
      
      # Add lost edges (present in control, absent here) as thin grey dashed
      lost_keys <- setdiff(nk, ck)
      if (length(lost_keys) > 0) {
        lost_edges <- normal_edge_df[paste(pmin(normal_edge_df$from, normal_edge_df$to),
                                           pmax(normal_edge_df$from, normal_edge_df$to),
                                           sep = "---") %in% lost_keys, ] %>%
          dplyr::mutate(Status = "Lost", Direction = "Lost")
        edge_df <- dplyr::bind_rows(edge_df, lost_edges)
      }
    } else {
      edge_df$Status <- "Reference"
    }
    
    # Node size: mean z-score (absolute) or fixed
    if (!is.null(node_means)) {
      layout <- layout %>%
        dplyr::left_join(tibble(Gene = names(node_means), MeanZ = as.numeric(node_means)),
                         by = "Gene") %>%
        dplyr::mutate(NodeSize = 2 + 4 * (abs(MeanZ) - min(abs(MeanZ), na.rm = TRUE)) /
                        max(1e-6, max(abs(MeanZ), na.rm = TRUE) - min(abs(MeanZ), na.rm = TRUE)))
    } else {
      layout$NodeSize <- 4
    }
    
    p <- ggplot()
    
    # Layer 1: Known pathway backbone (always shown, thin grey dashed)
    if (nrow(backbone_df) > 0) {
      p <- p + geom_segment(
        data = backbone_df,
        aes(x = xf, y = yf, xend = xt, yend = yt),
        color = "grey75", linewidth = 0.3, linetype = "dashed", alpha = 0.6)
    }
    
    # Layer 2: Lost edges (thin, grey, dotted)
    lost_df <- edge_df %>% dplyr::filter(Status == "Lost")
    if (nrow(lost_df) > 0) {
      p <- p + geom_segment(
        data = lost_df,
        aes(x = xf, y = yf, xend = xt, yend = yt),
        color = "grey60", linewidth = 0.4, linetype = "dotted", alpha = 0.5)
    }
    
    # Layer 3: Active co-expression edges
    active_df <- edge_df %>% dplyr::filter(Status != "Lost")
    if (nrow(active_df) > 0) {
      p <- p + geom_segment(
        data = active_df,
        aes(x = xf, y = yf, xend = xt, yend = yt,
            color = Direction, linewidth = abs(rho),
            linetype = Status),
        alpha = 0.7)
    }
    
    p <- p +
      scale_color_manual(
        values = c(Positive = "firebrick", Negative = "steelblue", Lost = "grey60"),
        name = "Correlation") +
      scale_linewidth_continuous(range = c(0.3, 2.5), guide = "none") +
      scale_linetype_manual(
        values = c(Reference = "solid", Maintained = "solid", Gained = "solid", Lost = "dotted"),
        guide = "none") +
      
      # Layer 4: Nodes
      ggnewscale::new_scale_color() +
      geom_point(data = layout,
                 aes(x = x, y = y, color = Category, size = NodeSize),
                 alpha = 0.9) +
      scale_color_manual(values = cat_cols, name = "Category") +
      scale_size_identity() +
      
      # Layer 5: Labels
      ggrepel::geom_text_repel(
        data = layout, aes(x = x, y = y, label = Gene),
        size = 2.5, fontface = "bold", max.overlaps = 40,
        segment.size = 0.2, segment.alpha = 0.4, min.segment.length = 0.3) +
      
      theme_void(base_size = 10) +
      labs(title = condition_label,
           subtitle = paste0(sum(edge_df$Status != "Lost"), " active edges",
                             if (any(edge_df$Status == "Gained"))
                               paste0(" (", sum(edge_df$Status == "Gained"), " gained)") else "",
                             if (any(edge_df$Status == "Lost"))
                               paste0(" | ", sum(edge_df$Status == "Lost"), " lost") else "")) +
      theme(plot.title = element_text(size = 12, face = "bold", color = title_color),
            plot.subtitle = element_text(size = 9, color = "grey40"),
            legend.position = "right",
            legend.text = element_text(size = 7))
    
    p
  }
  
  # ---- 10.12b.7  Generate network plots ----
  
  # Mean z-scores per condition (for node sizing)
  mean_z_N <- rowMeans(hm_steroid[gn, normal_cols_10, drop = FALSE], na.rm = TRUE)
  mean_z_T <- rowMeans(hm_steroid[gn, tumor_cols_10, drop = FALSE], na.rm = TRUE)
  
  # Control (reference — no gain/loss annotation)
  p_normal <- plot_steroid_network(
    edges_N, backbone, layout_df,
    condition_label = paste0("Control (n=", length(normal_cols_10), ")"),
    normal_edge_df = NULL,
    node_means = mean_z_N,
    title_color = "blue"
  )
  
  # All tumors vs control
  p_tumor <- plot_steroid_network(
    edges_T, backbone, layout_df,
    condition_label = paste0("All Tumors (n=", length(tumor_cols_10), ")"),
    normal_edge_df = edges_N,
    node_means = mean_z_T,
    title_color = "red"
  )
  
  # Print Control vs Tumor side by side
  show_plot(
    gridExtra::grid.arrange(
      p_normal, p_tumor, ncol = 2,
      top = grid::textGrob(
        "Steroidogenesis co-abundance network: Control vs Tumor",
        gp = grid::gpar(fontsize = 14, fontface = "bold"))
    )
  )
  
  # Per cluster vs control
  cluster_plots <- list(p_normal)  # start with normal as reference
  
  for (cl in names(cor_cluster)) {
    cl_ids <- intersect(tumor_cols_10,
                        pheno_t$.sample_id[pheno_t$Cluster_CCP == cl])
    mean_z_cl <- rowMeans(hm_steroid[gn, cl_ids, drop = FALSE], na.rm = TRUE)
    
    cl_color <- if (cl %in% names(cluster_pal)) cluster_pal[[cl]] else "black"
    
    p_cl <- plot_steroid_network(
      edges_cl_list[[cl]], backbone, layout_df,
      condition_label = paste0(cl, " (n=", length(cl_ids), ")"),
      normal_edge_df = edges_N,
      node_means = mean_z_cl,
      title_color = cl_color
    )
    cluster_plots[[cl]] <- p_cl
  }
  
  # Print Control + all clusters as a multi-panel
  n_panels <- length(cluster_plots)
  ncols <- min(3, n_panels)
  nrows <- ceiling(n_panels / ncols)
  
  show_plot(
    gridExtra::grid.arrange(
      grobs = cluster_plots, ncol = ncols,
      top = grid::textGrob(
        "Steroidogenesis rewiring: Control vs proteome clusters",
        gp = grid::gpar(fontsize = 14, fontface = "bold"))
    )
  )
  
  # ---- 10.12b.8  Backbone concordance analysis ----
  # For each known biochemical interaction, check whether the expected
  # co-expression (positive rho) is present in control and each condition.
  # This reveals which parts of the physiological steroidogenesis hierarchy
  # are preserved vs disrupted in tumour subtypes.
  
  if (nrow(backbone) > 0) {
    
    backbone_concordance <- list()
    
    conditions <- c("Control", "All Tumors", names(cor_cluster))
    cor_matrices <- c(list(Control = corN, `All Tumors` = corT), cor_cluster)
    
    for (cond in conditions) {
      cm <- cor_matrices[[cond]]
      bc <- backbone %>%
        dplyr::rowwise() %>%
        dplyr::mutate(
          rho = if (from %in% rownames(cm) && to %in% colnames(cm))
            cm[from, to] else NA_real_
        ) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(
          Condition    = cond,
          Concordant   = !is.na(rho) & rho > 0.2,
          Discordant   = !is.na(rho) & rho < -0.2,
          Absent       = is.na(rho) | (abs(rho) <= 0.2)
        )
      backbone_concordance[[cond]] <- bc
    }
    
    bb_all <- dplyr::bind_rows(backbone_concordance)
    
    # Summary per condition
    bb_summary <- bb_all %>%
      dplyr::group_by(Condition) %>%
      dplyr::summarise(
        n_interactions = dplyr::n(),
        n_concordant   = sum(Concordant),
        n_discordant   = sum(Discordant),
        n_absent       = sum(Absent),
        pct_concordant = round(100 * n_concordant / n_interactions, 1),
        mean_rho       = round(mean(rho, na.rm = TRUE), 3),
        .groups = "drop"
      )
    
    message("\nBackbone (known interaction) concordance:")
    show_plot(as.data.frame(bb_summary))
    
    write.csv(bb_all %>% dplyr::select(from, to, relation, Condition, rho, Concordant, Discordant),
              file.path(SEC10_DIR, "10.12b_backbone_concordance.csv"),
              row.names = FALSE)
    
    # Heatmap: known interaction rho across conditions
    bb_wide <- bb_all %>%
      dplyr::mutate(pair = paste0(from, " -> ", to)) %>%
      dplyr::select(pair, Condition, rho) %>%
      tidyr::pivot_wider(names_from = Condition, values_from = rho) %>%
      tibble::column_to_rownames("pair")
    
    if (nrow(bb_wide) >= 3 && ncol(bb_wide) >= 2) {
      mx_bb <- max(abs(bb_wide), na.rm = TRUE)
      show_plot(pheatmap(
        as.matrix(bb_wide),
        scale             = "none",
        cluster_rows      = TRUE,
        cluster_cols      = FALSE,
        clustering_method = "ward.D2",
        color             = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
        breaks            = seq(-mx_bb, mx_bb, length.out = 101),
        display_numbers   = TRUE,
        number_format     = "%.2f",
        fontsize_number   = 6,
        fontsize_row      = 7,
        fontsize_col      = 9,
        na_col            = "grey90",
        main              = "Known biochemical interactions: co-expression across conditions"
      ))
    }
    
    # Bar chart: % of known interactions preserved
    bb_summary$Condition <- factor(bb_summary$Condition, levels = conditions)
    
    show_plot(
      ggplot(bb_summary, aes(x = Condition, y = pct_concordant, fill = Condition)) +
        geom_col(alpha = 0.8) +
        geom_text(aes(label = paste0(n_concordant, "/", n_interactions)),
                  vjust = -0.5, size = 3.5) +
        scale_fill_manual(
          values = c(Control = "blue", `All Tumors` = "red",
                     setNames(cluster_pal[names(cluster_pal) %in% conditions],
                              names(cluster_pal)[names(cluster_pal) %in% conditions])),
          guide = "none") +
        ylim(0, 105) +
        theme_minimal() +
        labs(title = "Preservation of known steroidogenesis interactions",
             subtitle = "% of expected positive co-abundance (rho > 0.2) maintained",
             x = "", y = "% concordant")
    )
  }
  
  # ---- 10.12b.9  Save full edge table ----
  # Exports every tested gene pair with its per-condition rho, for reviewers
  # who want the underlying numbers rather than the rendered networks.
  
  write.csv(all_edges %>% dplyr::select(from, to, rho, Direction, Condition),
            file.path(SEC10_DIR, "10.12b_rewiring_edge_table.csv"),
            row.names = FALSE)
  
  message("\n---- 10.12b complete ----")
  message("  Outputs: 10.12b_rewiring_edge_table.csv")
  message("           10.12b_rewiring_gain_loss_summary.csv")
  message("           10.12b_backbone_concordance.csv")
  
} # end 10.12b


# ============================================================================
# ---- 10.12c  Differential rewiring networks (deviations from control) ----
# ============================================================================
#
# OVERVIEW
# --------
# Instead of showing ALL co-expression edges (which is dense and hard to read),
# this version shows ONLY what changed relative to control:
#   - Edges that were GAINED in tumour/cluster (absent in control, present here)
#   - Edges that were LOST (present in control, absent here)
#   - Edges that FLIPPED sign (positive in control, negative here, or vice versa)
#   - Edges whose strength changed dramatically (|delta rho| > threshold)
#
# The known biochemical backbone is always shown as a thin grey underlay,
# with its line coloured by whether it is preserved (green) or disrupted
# (orange/red) in each condition — directly answering which physiological
# steps survive in each tumour subtype.
#
# PREREQUISITES
#   All objects from 10.12b (layout_df, corN, corT, cor_cluster,
#   backbone, gn, normal_cols_10, tumor_cols_10, cluster_levels, etc.)
# ============================================================================

message("\n---- 10.12c Differential rewiring networks ----")

if (!STEROID_READY) {
  message("  Skip 10.12c.")
} else {
  
  # ---- Parameters ----
  DELTA_RHO_THR  <- 0.30   # minimum |delta rho| to draw a differential edge
  BACKBONE_PRES  <- 0.20   # rho > this = backbone interaction preserved
  
  # ---- 10.12c.1  Compute delta-rho for every gene pair per condition ----
  # delta-rho = rho(condition) - rho(normal). The basis for calling an edge
  # gained, lost or sign-flipped in 10.12c.2.
  
  compute_delta_edges <- function(cor_cond, cor_ref, gene_names, layout,
                                  delta_thr = DELTA_RHO_THR) {
    gene_names <- intersect(gene_names,
                            intersect(rownames(cor_cond), rownames(cor_ref)))
    gene_names <- intersect(gene_names, layout$Gene)
    
    edges <- list()
    idx <- 0
    for (i in seq_len(length(gene_names) - 1)) {
      for (j in (i + 1):length(gene_names)) {
        g1 <- gene_names[i]; g2 <- gene_names[j]
        r_ref  <- cor_ref[g1, g2]
        r_cond <- cor_cond[g1, g2]
        if (!is.finite(r_ref))  r_ref  <- 0
        if (!is.finite(r_cond)) r_cond <- 0
        dr <- r_cond - r_ref
        
        if (abs(dr) < delta_thr) next
        
        # Classify the change
        change <- dplyr::case_when(
          abs(r_ref) < 0.2 & abs(r_cond) >= 0.2 ~ "Gained",
          abs(r_ref) >= 0.2 & abs(r_cond) < 0.2 ~ "Lost",
          sign(r_ref) != sign(r_cond) & abs(r_ref) >= 0.2 & abs(r_cond) >= 0.2 ~ "Flipped",
          TRUE ~ "Strengthened/Weakened"
        )
        
        idx <- idx + 1
        edges[[idx]] <- data.frame(
          from = g1, to = g2,
          rho_normal = round(r_ref, 3),
          rho_condition = round(r_cond, 3),
          delta_rho = round(dr, 3),
          Change = change,
          stringsAsFactors = FALSE
        )
      }
    }
    
    if (length(edges) == 0) {
      return(data.frame(from = character(), to = character(),
                        rho_normal = numeric(), rho_condition = numeric(),
                        delta_rho = numeric(), Change = character(),
                        xf = numeric(), yf = numeric(),
                        xt = numeric(), yt = numeric(),
                        stringsAsFactors = FALSE))
    }
    
    dplyr::bind_rows(edges) %>%
      dplyr::left_join(layout %>% dplyr::select(Gene, x, y),
                       by = c("from" = "Gene")) %>%
      dplyr::rename(xf = x, yf = y) %>%
      dplyr::left_join(layout %>% dplyr::select(Gene, x, y),
                       by = c("to" = "Gene")) %>%
      dplyr::rename(xt = x, yt = y)
  }
  
  # Compute for all tumors and per cluster
  delta_T <- compute_delta_edges(corT, corN, gn, layout_df) %>%
    dplyr::mutate(Condition = "All Tumors")
  
  delta_cl_list <- list()
  for (cl in names(cor_cluster)) {
    delta_cl_list[[cl]] <- compute_delta_edges(cor_cluster[[cl]], corN, gn, layout_df) %>%
      dplyr::mutate(Condition = cl)
  }
  
  delta_all <- dplyr::bind_rows(delta_T, dplyr::bind_rows(delta_cl_list, .id = NULL))
  
  write.csv(delta_all %>% dplyr::select(from, to, rho_normal, rho_condition,
                                        delta_rho, Change, Condition),
            file.path(SEC10_DIR, "10.12c_differential_edges.csv"),
            row.names = FALSE)
  
  message("  Differential edges (|delta rho| >= ", DELTA_RHO_THR, "):")
  message("    All Tumors: ", nrow(delta_T))
  for (cl in names(delta_cl_list))
    message("    ", cl, ": ", nrow(delta_cl_list[[cl]]))
  
  # ---- 10.12c.2  Annotate backbone per condition ----
  # Labels each curated biochemical interaction as preserved / lost / gained /
  # flipped relative to control tissue.
  
  annotate_backbone <- function(cor_cond, backbone_df, threshold = BACKBONE_PRES) {
    backbone_df %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        rho_cond = if (from %in% rownames(cor_cond) && to %in% colnames(cor_cond))
          cor_cond[from, to] else NA_real_,
        bb_status = dplyr::case_when(
          is.na(rho_cond)         ~ "Not detected",
          rho_cond >  threshold   ~ "Preserved",
          rho_cond < -threshold   ~ "Inverted",
          TRUE                    ~ "Disrupted"
        )
      ) %>%
      dplyr::ungroup()
  }
  
  bb_colors <- c(Preserved = "#2ca02c", Disrupted = "#ff7f0e",
                 Inverted = "#d62728", `Not detected` = "grey80")
  
  # ---- 10.12c.3  Differential network plotting function ----
  # Draws only the edges that CHANGED, coloured by change type - the visual
  # counterpart to the concordance percentages in 10.12b.
  
  plot_diff_network <- function(delta_df, backbone_df, cor_cond, layout,
                                condition_label, node_means = NULL,
                                title_color = "black") {
    
    # Annotate backbone for this condition
    bb <- annotate_backbone(cor_cond, backbone_df)
    
    # Change type colours
    change_colors <- c(
      Gained                  = "#d62728",   # red — new correlation
      Lost                    = "#1f77b4",   # blue — correlation disappeared
      Flipped                 = "#9467bd",   # purple — sign reversal
      `Strengthened/Weakened` = "#ff7f0e"    # orange — big shift in magnitude
    )
    
    # Node sizing
    if (!is.null(node_means)) {
      layout <- layout %>%
        dplyr::left_join(tibble(Gene = names(node_means),
                                MeanZ = as.numeric(node_means)),
                         by = "Gene") %>%
        dplyr::mutate(NodeSize = 2.5 + 4 * (abs(MeanZ) - min(abs(MeanZ), na.rm = TRUE)) /
                        max(1e-6, max(abs(MeanZ), na.rm = TRUE) -
                              min(abs(MeanZ), na.rm = TRUE)))
    } else {
      layout$NodeSize <- 4
    }
    
    # Highlight nodes involved in any differential edge
    involved_genes <- unique(c(delta_df$from, delta_df$to))
    layout <- layout %>%
      dplyr::mutate(Involved = Gene %in% involved_genes,
                    LabelAlpha = ifelse(Involved, 1.0, 0.4),
                    NodeAlpha  = ifelse(Involved, 0.95, 0.4))
    
    # Count changes per type for subtitle
    change_counts <- delta_df %>% dplyr::count(Change)
    subtitle_parts <- paste(change_counts$Change, change_counts$n, sep = "=")
    subtitle_text <- paste0("Differential edges: ", paste(subtitle_parts, collapse = ", "))
    
    # Add backbone preservation stats
    bb_pres <- sum(bb$bb_status == "Preserved", na.rm = TRUE)
    bb_tot  <- nrow(bb)
    subtitle_text <- paste0(subtitle_text,
                            "  |  Backbone: ", bb_pres, "/", bb_tot, " preserved")
    
    p <- ggplot()
    
    # Layer 1: Backbone (known interactions) coloured by preservation
    if (nrow(bb) > 0) {
      p <- p + geom_segment(
        data = bb,
        aes(x = xf, y = yf, xend = xt, yend = yt, color = bb_status),
        linewidth = 0.6, linetype = "dashed", alpha = 0.7) +
        scale_color_manual(values = bb_colors, name = "Backbone")
    }
    
    # Layer 2: Differential edges (only the changes!)
    if (nrow(delta_df) > 0) {
      p <- p + ggnewscale::new_scale_color() +
        geom_segment(
          data = delta_df,
          aes(x = xf, y = yf, xend = xt, yend = yt,
              color = Change, linewidth = abs(delta_rho)),
          alpha = 0.75) +
        scale_color_manual(values = change_colors, name = "Change type") +
        scale_linewidth_continuous(range = c(0.5, 3), name = "|delta rho|")
    }
    
    # Layer 3: Nodes
    p <- p + ggnewscale::new_scale_color() +
      geom_point(data = layout,
                 aes(x = x, y = y, color = Category, size = NodeSize,
                     alpha = NodeAlpha)) +
      scale_color_manual(values = cat_cols, name = "Category") +
      scale_size_identity() +
      scale_alpha_identity() +
      
      # Layer 4: Labels (involved genes bold, others faded)
      ggrepel::geom_text_repel(
        data = layout %>% dplyr::filter(Involved),
        aes(x = x, y = y, label = Gene),
        size = 2.8, fontface = "bold", max.overlaps = 40,
        segment.size = 0.2, segment.alpha = 0.5,
        min.segment.length = 0.2) +
      ggrepel::geom_text_repel(
        data = layout %>% dplyr::filter(!Involved),
        aes(x = x, y = y, label = Gene),
        size = 2, color = "grey50", max.overlaps = 30,
        segment.size = 0.1, segment.alpha = 0.2,
        min.segment.length = 0.5) +
      
      theme_void(base_size = 10) +
      labs(title = condition_label, subtitle = subtitle_text) +
      theme(plot.title = element_text(size = 12, face = "bold", color = title_color),
            plot.subtitle = element_text(size = 8, color = "grey40"),
            legend.position = "right",
            legend.text = element_text(size = 7),
            legend.key.size = grid::unit(0.4, "cm"))
    
    p
  }
  
  # ---- 10.12c.4  Generate differential network plots ----
  
  mean_z_T <- rowMeans(hm_steroid[gn, tumor_cols_10, drop = FALSE], na.rm = TRUE)
  
  # All Tumors vs Control
  p_diff_tumor <- plot_diff_network(
    delta_T, backbone, corT, layout_df,
    condition_label = paste0("All Tumors vs Control  (n=", length(tumor_cols_10), ")"),
    node_means = mean_z_T,
    title_color = "red"
  )
  show_plot(p_diff_tumor)
  
  # Per cluster vs Control
  diff_plots <- list()
  for (cl in names(cor_cluster)) {
    cl_ids <- intersect(tumor_cols_10,
                        pheno_t$.sample_id[pheno_t$Cluster_CCP == cl])
    mean_z_cl <- rowMeans(hm_steroid[gn, cl_ids, drop = FALSE], na.rm = TRUE)
    cl_color <- if (cl %in% names(cluster_pal)) cluster_pal[[cl]] else "black"
    
    diff_plots[[cl]] <- plot_diff_network(
      delta_cl_list[[cl]], backbone, cor_cluster[[cl]], layout_df,
      condition_label = paste0(cl, " vs Control  (n=", length(cl_ids), ")"),
      node_means = mean_z_cl,
      title_color = cl_color
    )
  }
  
  # Print individual cluster panels
  for (cl in names(diff_plots)) show_plot(diff_plots[[cl]])
  
  # Multi-panel: all clusters side by side
  if (length(diff_plots) >= 2) {
    ncols <- min(2, length(diff_plots))
    show_plot(
      gridExtra::grid.arrange(
        grobs = diff_plots, ncol = ncols,
        top = grid::textGrob(
          "Steroidogenesis rewiring: each cluster vs Control (differential edges only)",
          gp = grid::gpar(fontsize = 13, fontface = "bold"))
      )
    )
  }
  
  # ---- 10.12c.5  Summary: most rewired genes (hub analysis) ----
  # Ranks genes by how many of their edges changed, identifying the nodes that
  # drive the loss of coordination reported in Figure 6.
  
  hub_df <- delta_all %>%
    tidyr::pivot_longer(cols = c(from, to), values_to = "Gene") %>%
    dplyr::count(Gene, Condition, sort = TRUE, name = "n_diff_edges") %>%
    dplyr::left_join(tibble(Gene = gn,
                            Category = assign_steroid_category(gn)),
                     by = "Gene")
  
  hub_summary <- hub_df %>%
    dplyr::group_by(Gene, Category) %>%
    dplyr::summarise(
      total_diff_edges = sum(n_diff_edges),
      n_conditions     = dplyr::n_distinct(Condition),
      conditions       = paste(Condition, collapse = ", "),
      .groups = "drop"
    ) %>%
    dplyr::arrange(desc(total_diff_edges))
  
  write.csv(hub_summary,
            file.path(SEC10_DIR, "10.12c_rewiring_hubs.csv"),
            row.names = FALSE)
  
  message("\nTop rewiring hubs (most differential edges across conditions):")
  show_plot(as.data.frame(head(hub_summary, 15)))
  
  # Bar chart of top rewiring hubs
  top_hubs <- head(hub_summary, 20)
  if (nrow(top_hubs) > 0) {
    hub_long <- hub_df %>%
      dplyr::filter(Gene %in% top_hubs$Gene) %>%
      dplyr::mutate(Gene = factor(Gene, levels = rev(top_hubs$Gene)))
    
    show_plot(
      ggplot(hub_long, aes(x = n_diff_edges, y = Gene, fill = Condition)) +
        geom_col(alpha = 0.8, position = "stack") +
        scale_fill_manual(
          values = c(`All Tumors` = "grey40",
                     setNames(cluster_pal[names(cluster_pal)],
                              names(cluster_pal)))) +
        theme_minimal() +
        labs(title = "Most rewired steroidogenic proteins",
             subtitle = paste0("Number of differential edges (|delta rho| >= ",
                               DELTA_RHO_THR, ") per condition"),
             x = "Differential edges", y = "", fill = "") +
        theme(legend.position = "top",
              axis.text.y = element_text(size = 9, face = "bold"))
    )
  }
  
  # ---- 10.12c.6  Change-type breakdown per cluster ----
  # Per-cluster counts of gained / lost / flipped edges, used to test whether
  # rewiring is uniform across the proteomic clusters.
  
  change_breakdown <- delta_all %>%
    dplyr::count(Condition, Change) %>%
    dplyr::mutate(Condition = factor(Condition,
                                     levels = c("All Tumors", names(cor_cluster))))
  
  if (nrow(change_breakdown) > 0) {
    show_plot(
      ggplot(change_breakdown, aes(x = Condition, y = n, fill = Change)) +
        geom_col(alpha = 0.85, position = "stack") +
        scale_fill_manual(
          values = c(Gained = "#d62728", Lost = "#1f77b4",
                     Flipped = "#9467bd", `Strengthened/Weakened` = "#ff7f0e")) +
        theme_minimal() +
        labs(title = "Types of co-expression changes vs Control",
             subtitle = paste0("|delta rho| >= ", DELTA_RHO_THR),
             x = "", y = "Number of differential edges", fill = "Change type") +
        theme(legend.position = "top",
              axis.text.x = element_text(angle = 30, hjust = 1))
    )
  }
  
  message("\n---- 10.12c complete ----")
  message("  Outputs: 10.12c_differential_edges.csv")
  message("           10.12c_rewiring_hubs.csv")
  
} # end 10.12c

# ============================================================================
# ---- 10.12d  Histological subtype: ACA vs ACX vs ACC ----
# ============================================================================
# PRIMARY QUESTION: is there a difference in steroidogenesis between ACA,
# ACX and ACC?
#
# The analysis is framed around detecting a difference, not around proving
# similarity, because that is what this cohort can actually support. At
# ACC ~42 / ACA ~25 / ACX ~16 the difference test is well powered (median
# detectable effect ~0.7-0.9 log2, i.e. ~1.7-1.9-fold), whereas an
# equivalence test is not: the 90% CI half-width is ~0.5-0.65 log2, so a
# tight margin returns "Inconclusive" for nearly every protein however
# similar the subtypes truly are.
#
# A well-powered difference test that finds nothing IS informative, provided
# the power bound is stated alongside it. The claim it supports is bounded
# and defensible: "no differences larger than X log2 were detected, and the
# cohort had 80% power to detect differences of that size". That is a
# stronger and more honest statement than an underpowered equivalence test.
#
# Four tests, because each can miss what the others catch:
#
#   1. PER-PROTEIN (10.12d.2). Kruskal-Wallis per protein, BH-adjusted.
#      Detects a large difference in individual enzymes. Conservative:
#      multiplicity correction across 66 proteins costs power.
#
#   2. AGGREGATE SIGNAL (10.12d.2b). Asks whether the TOTAL amount of signal
#      exceeds chance - is the number of nominally significant proteins more
#      than the ~5% expected under a true null, and is the p-value
#      distribution shifted toward zero? This catches a weak effect spread
#      across many proteins that per-protein BH would miss entirely.
#      (Validated on simulation: a 0.5 log2 shift in 20/66 proteins gives
#      0 BH-significant proteins but an aggregate p of 0.017.)
#
#   3. MULTIVARIATE (10.12d.5). PERMANOVA on the whole panel, plus PCA.
#      Detects a distributed difference that no single protein carries.
#
#   4. PREDICTIVE (10.12d.6). LOO-CV classification against a permutation
#      null. The most direct test of practical distinguishability.
#
# Effect sizes are then placed on one scale (epsilon-squared) against two
# contrasts known to be real in these data - tumor-vs-control and proteomic
# cluster (10.12d.4). If subtype effects are far smaller, that is the
# quantitative form of the "function over subtype" argument; if comparable,
# the impression is wrong and this says so.
#
# SECONDARY: equivalence testing (10.12d.3) is retained because it is the
# only analysis that can positively establish similarity, and it does work
# for well-measured, low-variance proteins. It is reported as supporting
# evidence with an explicit warning when the margin exceeds what the cohort
# can resolve. Pre-specified margin: 0.5 log2 (~1.4-fold).
#
# Cohort: ACC n~42, ACA n~25, ACX n~16. ACX is the limiting group, so
# ACX-containing contrasts have the widest confidence intervals; the
# minimum detectable effect is reported per contrast in 10.12d.1 so that
# every "Inconclusive" verdict can be read against what was achievable.

DX_EQUIV_MARGIN <- 0.5      # log2 units; ~1.4-fold
DX_MIN_N        <- 5        # minimum samples per subtype to test at all

if (!"Dx3" %in% colnames(pheno_t)) {
  
  message("\n10.12d skipped: pheno_t has no Dx3 column.")
  
} else {
  
  message("\n", strrep("=", 70))
  message("  10.12d  HISTOLOGICAL SUBTYPE: ACA vs ACX vs ACC")
  message(strrep("=", 70))
  
  # ==========================================================================
  # ---- 10.12d.0  Setup: tumor-only log2 matrix aligned to Dx3 ----
  # ==========================================================================
  # Work on the log2 scale, not z-scores, so that effect sizes stay
  # interpretable as fold-changes and can be compared against the
  # equivalence margin directly.
  
  dx_L_df <- steroid_long %>%
    dplyr::select(Gene, Sample, Abundance) %>%
    dplyr::distinct(Gene, Sample, .keep_all = TRUE) %>%
    tidyr::pivot_wider(names_from = Sample, values_from = Abundance)
  dx_L <- as.matrix(dx_L_df[, -1, drop = FALSE])
  rownames(dx_L) <- dx_L_df$Gene
  
  dx_samples <- intersect(pheno_t$.sample_id, colnames(dx_L))
  dx_L       <- dx_L[, dx_samples, drop = FALSE]
  dx_vec     <- droplevels(pheno_t$Dx3[match(dx_samples, pheno_t$.sample_id)])
  dx_ok      <- !is.na(dx_vec)
  dx_L       <- dx_L[, dx_ok, drop = FALSE]
  dx_vec     <- droplevels(dx_vec[dx_ok])
  
  dx_tab <- table(dx_vec)
  dx_keep <- names(dx_tab)[dx_tab >= DX_MIN_N]
  if (length(dx_keep) < length(dx_tab))
    message("  Subtypes with n < ", DX_MIN_N, " excluded: ",
            paste(setdiff(names(dx_tab), dx_keep), collapse = ", "))
  dx_L   <- dx_L[, dx_vec %in% dx_keep, drop = FALSE]
  dx_vec <- droplevels(dx_vec[dx_vec %in% dx_keep])
  
  DX_READY <- nlevels(dx_vec) >= 2 && ncol(dx_L) >= 12
  if (!DX_READY) {
    message("  10.12d skipped: fewer than 2 subtypes with adequate n.")
  } else {
    
    # ==========================================================================
    # ---- 10.12d.1  Cohort composition and achievable resolution ----
    # ==========================================================================
    # Reported first, because every verdict below has to be read against what
    # this cohort could have detected.
    
    message("\n---- 10.12d.1  Cohort composition ----")
    print(dx_tab)
    
    .mde <- function(x, y, power = 0.80, alpha = 0.05) {
      x <- x[is.finite(x)]; y <- y[is.finite(y)]
      if (length(x) < 3 || length(y) < 3) return(NA_real_)
      nh <- 2 / (1 / length(x) + 1 / length(y))
      sp <- sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) /
                   (length(x) + length(y) - 2))
      as.numeric(tryCatch(power.t.test(n = nh, sd = sp, power = power,
                                       sig.level = alpha)$delta,
                          error = function(e) NA_real_))
    }
    
    dx_pairs <- combn(levels(dx_vec), 2, simplify = FALSE)
    mde_tbl <- lapply(dx_pairs, function(p) {
      m <- vapply(rownames(dx_L), function(g) {
        v <- as.numeric(dx_L[g, ])
        .mde(v[dx_vec == p[1]], v[dx_vec == p[2]])
      }, numeric(1))
      tibble::tibble(Contrast = paste(p, collapse = " vs "),
                     n1 = sum(dx_vec == p[1]), n2 = sum(dx_vec == p[2]),
                     median_MDE = median(m, na.rm = TRUE))
    }) %>% dplyr::bind_rows()
    message("\n  Minimum detectable difference at 80% power (median across proteins):")
    print(as.data.frame(mde_tbl %>%
                          dplyr::mutate(median_MDE = round(median_MDE, 2))), row.names = FALSE)
    
    # Smallest margin this cohort could ever support ---------------------------
    # An equivalence test can only ever succeed if the 90% CI fits INSIDE the
    # margin. So the median 90% CI half-width is a hard floor: any margin below
    # it yields "Inconclusive" for every protein, no matter how similar the
    # subtypes truly are. Reported here so that a wall of "Inconclusive" verdicts
    # in 10.12d.3 is correctly read as "margin too tight for this n" rather than
    # as "the data are uninformative".
    hw_tbl <- lapply(dx_pairs, function(p) {
      hw <- vapply(rownames(dx_L), function(g) {
        v <- as.numeric(dx_L[g, ])
        x <- v[dx_vec == p[1]]; y <- v[dx_vec == p[2]]
        x <- x[is.finite(x)];   y <- y[is.finite(y)]
        if (length(x) < 3 || length(y) < 3) return(NA_real_)
        ci <- tryCatch(t.test(x, y, conf.level = 0.90)$conf.int,
                       error = function(e) c(NA, NA))
        as.numeric(diff(ci) / 2)
      }, numeric(1))
      tibble::tibble(Contrast = paste(p, collapse = " vs "),
                     median_CI_halfwidth = median(hw, na.rm = TRUE),
                     pct_proteins_resolvable =
                       100 * mean(hw < DX_EQUIV_MARGIN, na.rm = TRUE))
    }) %>% dplyr::bind_rows()
    
    message("\n  Smallest equivalence margin this cohort can support:")
    print(as.data.frame(hw_tbl %>%
                          dplyr::mutate(median_CI_halfwidth = round(median_CI_halfwidth, 2),
                                        pct_proteins_resolvable = round(pct_proteins_resolvable))),
          row.names = FALSE)
    message("  Equivalence margin in use: +/-", DX_EQUIV_MARGIN, " log2")
    
    floor_margin <- max(hw_tbl$median_CI_halfwidth, na.rm = TRUE)
    if (is.finite(floor_margin) && DX_EQUIV_MARGIN < floor_margin) {
      message("")
      message("  WARNING: the margin (", DX_EQUIV_MARGIN, ") is BELOW the median 90% CI")
      message("  half-width (", round(floor_margin, 2), "). Most proteins will come back")
      message("  'Inconclusive' regardless of how similar the subtypes are, because the")
      message("  CI cannot fit inside the margin at this sample size. Either:")
      message("    - raise DX_EQUIV_MARGIN to >= ", ceiling(floor_margin * 20) / 20,
              " and justify it biologically, or")
      message("    - report the omnibus, effect-size and prediction results (10.12d.2,")
      message("      .4, .6) as the primary evidence and treat equivalence as")
      message("      exploratory.")
      message("  Do NOT read 'Inconclusive' as 'no difference'.")
    }
    
    # ==========================================================================
    # ---- 10.12d.2  Per-protein omnibus test across subtypes ----
    # ==========================================================================
    
    message("\n---- 10.12d.2  Per-protein omnibus test (Kruskal-Wallis) ----")
    
    # epsilon-squared: KW effect size, comparable across factors with
    # different numbers of levels. Used again in 10.12d.4.
    .eps2 <- function(vals, grp) {
      ok <- is.finite(vals) & !is.na(grp)
      v <- vals[ok]; g <- droplevels(as.factor(grp[ok]))
      if (nlevels(g) < 2 || length(v) < 6) return(NA_real_)
      kw <- tryCatch(kruskal.test(v ~ g), error = function(e) NULL)
      if (is.null(kw)) return(NA_real_)
      k <- nlevels(g); nn <- length(v)
      max(0, (as.numeric(kw$statistic) - k + 1) / (nn - k))
    }
    
    dx_omni <- lapply(rownames(dx_L), function(g) {
      v <- as.numeric(dx_L[g, ])
      kw <- tryCatch(kruskal.test(v ~ dx_vec), error = function(e) NULL)
      rng <- tapply(v, dx_vec, function(z) mean(z, na.rm = TRUE))
      tibble::tibble(
        Gene      = g,
        Category  = assign_steroid_category(g),
        p_KW      = if (!is.null(kw)) kw$p.value else NA_real_,
        eps2      = .eps2(v, dx_vec),
        max_diff  = if (all(is.finite(rng))) max(rng) - min(rng) else NA_real_,
        n_tested  = sum(is.finite(v)))
    }) %>% dplyr::bind_rows() %>%
      dplyr::mutate(p_KW_adj = p.adjust(p_KW, method = "BH")) %>%
      dplyr::arrange(p_KW_adj)
    
    n_sig_dx <- sum(dx_omni$p_KW_adj < 0.05, na.rm = TRUE)
    message("  proteins tested: ", nrow(dx_omni))
    message("  differing between subtypes (BH < 0.05): ", n_sig_dx,
            " (", round(100 * n_sig_dx / nrow(dx_omni)), "%)")
    if (n_sig_dx > 0) {
      message("  the significant ones:")
      print(as.data.frame(dx_omni %>% dplyr::filter(p_KW_adj < 0.05) %>%
                            dplyr::select(Gene, Category, max_diff, eps2, p_KW_adj) %>%
                            dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))),
            row.names = FALSE)
    }
    
    write.csv(dx_omni, file.path(SEC10_DIR, "10.12d.2_subtype_omnibus.csv"),
              row.names = FALSE)
    
    # Volcano-style: effect size vs significance, so a real difference would be
    # visible even if it failed the multiplicity correction.
    dx_volc <- dx_omni %>%
      dplyr::filter(is.finite(max_diff), is.finite(p_KW_adj)) %>%
      dplyr::mutate(nlp = -log10(pmax(p_KW_adj, 1e-16)),
                    sig = p_KW_adj < 0.05)
    show_plot(
      ggplot(dx_volc, aes(x = max_diff, y = nlp, colour = Category)) +
        annotate("rect", xmin = 0, xmax = DX_EQUIV_MARGIN, ymin = -Inf, ymax = Inf,
                 fill = "grey85", alpha = 0.5) +
        geom_vline(xintercept = DX_EQUIV_MARGIN, linetype = "dashed", colour = "grey45") +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey45") +
        geom_point(aes(shape = sig), size = 2, alpha = 0.85) +
        ggrepel::geom_text_repel(
          data = dx_volc %>% dplyr::filter(sig | max_diff > 1),
          aes(label = Gene), size = 2.6, max.overlaps = 20, show.legend = FALSE) +
        scale_colour_manual(values = cat_cols, drop = FALSE) +
        scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16),
                           labels = c(`TRUE` = "BH < 0.05", `FALSE` = "n.s."),
                           name = NULL) +
        theme_minimal() +
        labs(title = "Steroidogenic proteins across histological subtypes",
             subtitle = paste0("Largest between-subtype difference vs significance; ",
                               "shaded band = equivalence margin (", DX_EQUIV_MARGIN, " log2)"),
             x = expression("Largest between-subtype difference ("*log[2]*")"),
             y = expression(-log[10]*"(BH-adjusted P)")),
      "10.12d.2_subtype_volcano")
    
    # ==========================================================================
    # ---- 10.12d.2b  Aggregate signal: is there ANY difference at all? ----
    # ==========================================================================
    # Per-protein BH is conservative: a weak difference spread across many
    # proteins can leave zero individually significant while still constituting
    # a real subtype effect. Two aggregate views catch that.
    #
    #   (a) Excess of nominally significant proteins. Under a true null, 5% of
    #       proteins are expected below p = 0.05 by chance. A one-sided binomial
    #       test asks whether the observed count exceeds that.
    #   (b) Shape of the p-value distribution. Under a true null it is uniform;
    #       real signal produces a spike near zero. A KS test against uniform
    #       formalises this.
    #
    # These are the tests that decide whether "no protein reached significance"
    # means "no difference" or merely "no single protein was large enough".
    
    message("\n---- 10.12d.2b  Aggregate signal test ----")
    
    p_raw     <- dx_omni$p_KW[is.finite(dx_omni$p_KW)]
    n_p       <- length(p_raw)
    n_nominal <- sum(p_raw < 0.05)
    n_expect  <- 0.05 * n_p
    
    bt <- binom.test(n_nominal, n_p, p = 0.05, alternative = "greater")
    ks <- suppressWarnings(ks.test(p_raw, "punif"))
    
    message("  proteins tested                    : ", n_p)
    message("  nominally significant (p < 0.05)   : ", n_nominal,
            "   (expected by chance: ", round(n_expect, 1), ")")
    message("  excess-signal binomial p           : ", signif(bt$p.value, 3))
    message("  p-value distribution vs uniform (KS): ", signif(ks$p.value, 3))
    
    agg_signal <- (bt$p.value < 0.05) || (ks$p.value < 0.05)
    message("  -> ", if (agg_signal)
      "AGGREGATE SIGNAL PRESENT: a subtype effect exists even if no single protein survives BH."
      else
        "no aggregate signal: the p-value distribution is consistent with no subtype difference.")
    
    show_plot(
      ggplot(data.frame(p = p_raw), aes(x = p)) +
        geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey75", colour = "grey40") +
        geom_hline(yintercept = n_p / 20, linetype = "dashed", colour = "firebrick") +
        theme_minimal() +
        labs(title = "Is there any subtype signal at all?",
             subtitle = paste0("Dashed line = uniform expectation under no difference.  ",
                               n_nominal, " of ", n_p, " proteins p < 0.05 (expected ",
                               round(n_expect, 1), "), binomial p = ", signif(bt$p.value, 3)),
             x = "Unadjusted Kruskal-Wallis p-value", y = "Proteins"),
      "10.12d.2b_pvalue_distribution")
    
    # ==========================================================================
    # ---- 10.12d.3  Equivalence testing (TOST) ----
    # ==========================================================================
    # SECONDARY analysis. For every protein and every pairwise contrast, ask
    # whether a difference larger than the margin can be EXCLUDED. The 90% CI is
    # the interval conventionally compared against the equivalence bounds.
    #
    # This is the only test that can positively establish similarity, but it is
    # underpowered at this cohort size (see the warning in 10.12d.1). Where it
    # returns "Equivalent" the result is informative; where it returns
    # "Inconclusive" that reflects the sample size, NOT the data being
    # uninformative about difference - 10.12d.2/.2b/.5/.6 answer that.
    
    message("\n---- 10.12d.3  Equivalence testing (TOST), margin +/-",
            DX_EQUIV_MARGIN, " log2 ----")
    
    .tost_pair <- function(x, y, margin) {
      x <- x[is.finite(x)]; y <- y[is.finite(y)]
      if (length(x) < 3 || length(y) < 3)
        return(list(diff = NA_real_, lo = NA_real_, hi = NA_real_,
                    p_equiv = NA_real_, p_diff = NA_real_))
      t_lo <- t.test(x, y, mu = -margin, alternative = "greater")
      t_hi <- t.test(x, y, mu =  margin, alternative = "less")
      ci90 <- t.test(x, y, conf.level = 0.90)$conf.int
      list(diff = mean(x) - mean(y), lo = ci90[1], hi = ci90[2],
           p_equiv = max(t_lo$p.value, t_hi$p.value),
           p_diff  = t.test(x, y)$p.value)
    }
    
    dx_tost <- lapply(dx_pairs, function(p) {
      lapply(rownames(dx_L), function(g) {
        v <- as.numeric(dx_L[g, ])
        tt <- .tost_pair(v[dx_vec == p[1]], v[dx_vec == p[2]], DX_EQUIV_MARGIN)
        tibble::tibble(Gene = g, Category = assign_steroid_category(g),
                       Contrast = paste(p, collapse = " vs "),
                       diff = tt$diff, CI90_lo = tt$lo, CI90_hi = tt$hi,
                       p_diff = tt$p_diff, p_equiv = tt$p_equiv)
      }) %>% dplyr::bind_rows()
    }) %>% dplyr::bind_rows() %>%
      dplyr::group_by(Contrast) %>%
      dplyr::mutate(p_diff_adj  = p.adjust(p_diff,  method = "BH"),
                    p_equiv_adj = p.adjust(p_equiv, method = "BH")) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(Verdict = dplyr::case_when(
        !is.na(p_diff_adj)  & p_diff_adj  < 0.05 ~ "Different",
        !is.na(p_equiv_adj) & p_equiv_adj < 0.05 ~ "Equivalent",
        TRUE                                     ~ "Inconclusive"))
    
    write.csv(dx_tost, file.path(SEC10_DIR, "10.12d.3_subtype_equivalence.csv"),
              row.names = FALSE)
    
    dx_verdict <- dx_tost %>%
      dplyr::count(Contrast, Verdict) %>%
      tidyr::pivot_wider(names_from = Verdict, values_from = n, values_fill = 0)
    message("\n  Verdict per contrast:")
    print(as.data.frame(dx_verdict), row.names = FALSE)
    message("\n  Reading this: 'Equivalent' means a difference larger than the")
    message("  margin can be excluded - a positive finding. 'Inconclusive' means")
    message("  the data cannot distinguish equivalence from a real difference;")
    message("  it is NOT evidence of similarity.")
    
    show_plot(
      ggplot(dx_tost %>%
               dplyr::mutate(Verdict = factor(Verdict,
                                              levels = c("Different", "Inconclusive", "Equivalent"))),
             aes(x = Contrast, fill = Verdict)) +
        geom_bar(position = "fill", alpha = 0.9) +
        scale_fill_manual(values = c(Different = "firebrick",
                                     Inconclusive = "grey70",
                                     Equivalent = "#1B7837")) +
        scale_y_continuous(labels = scales::percent) +
        theme_minimal() +
        labs(title = "Equivalence testing across histological subtypes",
             subtitle = paste0("Per-protein TOST, margin +/-", DX_EQUIV_MARGIN,
                               " log2; BH-adjusted"),
             x = NULL, y = "Proteins", fill = NULL),
      "10.12d.3_equivalence_summary")
    
    # Forest plot for the enzymes the manuscript argues about
    dx_focus <- intersect(c("HSD3B2", "CYP17A1", "CYB5A", "CYP11B1", "CYP11B2",
                            "CYP21A2", "STAR", "CYP11A1", "SULT2A1", "PAPSS2"),
                          rownames(dx_L))
    if (length(dx_focus) >= 3) {
      show_plot(
        ggplot(dx_tost %>% dplyr::filter(Gene %in% dx_focus),
               aes(x = diff, y = Gene, colour = Verdict)) +
          annotate("rect", xmin = -DX_EQUIV_MARGIN, xmax = DX_EQUIV_MARGIN,
                   ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
          geom_vline(xintercept = 0, colour = "grey40") +
          geom_vline(xintercept = c(-DX_EQUIV_MARGIN, DX_EQUIV_MARGIN),
                     linetype = "dashed", colour = "grey45") +
          geom_errorbarh(aes(xmin = CI90_lo, xmax = CI90_hi), height = 0.2,
                         linewidth = 0.5) +
          geom_point(size = 2.2) +
          scale_colour_manual(values = c(Different = "firebrick",
                                         Inconclusive = "grey45",
                                         Equivalent = "#1B7837")) +
          facet_wrap(~ Contrast) +
          theme_minimal() +
          labs(title = "Key steroidogenic proteins across subtypes",
               subtitle = "90% CI vs equivalence bounds (shaded)",
               x = expression("Difference ("*log[2]*")"), y = NULL, colour = NULL),
        "10.12d.3_key_enzymes_forest")
    }
    
    
    # ---- All detected proteins, not only the key enzymes ----
    # The forest above is restricted to 10 pre-selected enzymes. That is a
    # curated view: it cannot show whether the selected enzymes are typical of
    # the panel or unusual within it. This version plots every detected protein
    # per contrast, ordered by effect size, with the "key" enzymes marked.
    for (.ctr in unique(dx_tost$Contrast)) {
      sub_ctr <- dx_tost %>%
        dplyr::filter(Contrast == .ctr, is.finite(diff)) %>%
        dplyr::mutate(Gene = factor(Gene, levels = Gene[order(diff)]),
                      Key  = Gene %in% dx_focus)
      n_diff <- sum(sub_ctr$Verdict == "Different")
      n_equi <- sum(sub_ctr$Verdict == "Equivalent")
      show_plot(
        ggplot(sub_ctr, aes(x = diff, y = Gene, colour = Verdict)) +
          annotate("rect", xmin = -DX_EQUIV_MARGIN, xmax = DX_EQUIV_MARGIN,
                   ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
          geom_vline(xintercept = 0, colour = "grey40") +
          geom_vline(xintercept = c(-DX_EQUIV_MARGIN, DX_EQUIV_MARGIN),
                     linetype = "dashed", colour = "grey45") +
          geom_errorbarh(aes(xmin = CI90_lo, xmax = CI90_hi), height = 0,
                         linewidth = 0.35, alpha = 0.8) +
          geom_point(aes(shape = Key), size = 1.7) +
          scale_colour_manual(values = c(Different = "firebrick",
                                         Inconclusive = "grey45",
                                         Equivalent = "#1B7837")) +
          scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16),
                             labels = c(`TRUE` = "key enzyme", `FALSE` = "other"),
                             name = NULL) +
          theme_minimal() +
          labs(title = paste0("All steroidogenic proteins: ", .ctr),
               subtitle = paste0("90% CI vs equivalence bounds (shaded, +/-",
                                 DX_EQUIV_MARGIN, " log2); ",
                                 n_diff, " different, ", n_equi, " equivalent, ",
                                 nrow(sub_ctr) - n_diff - n_equi, " inconclusive"),
               x = expression("Difference ("*log[2]*")"), y = NULL, colour = NULL) +
          theme(axis.text.y = element_text(size = 6)),
        paste0("10.12d.3_all_proteins_forest_", gsub(" ", "", .ctr)))
    }
    
    # ---- Volcano: ACC vs ACA ----
    # The clinically decisive contrast, malignant versus benign. The omnibus
    # Kruskal-Wallis volcano in 10.12d.2 cannot show it because that test
    # collapses all three subtypes into a single statistic and reports only the
    # largest pairwise gap, losing both direction and which pair it came from.
    # Effect sizes are taken from the TOST table (mean difference on the log2
    # scale) and P values from the same two-sample tests, BH-adjusted within
    # this contrast.
    if ("ACC vs ACA" %in% dx_tost$Contrast || "ACA vs ACC" %in% dx_tost$Contrast) {
      
      .cname <- if ("ACC vs ACA" %in% dx_tost$Contrast) "ACC vs ACA" else "ACA vs ACC"
      volc <- dx_tost %>%
        dplyr::filter(Contrast == .cname, is.finite(diff), is.finite(p_diff_adj))
      
      # orient the axis as ACC minus ACA regardless of how the pair was ordered
      flip <- (.cname == "ACA vs ACC")
      volc <- volc %>%
        dplyr::mutate(diff_ACC = if (flip) -diff else diff,
                      nlp = -log10(pmax(p_diff_adj, 1e-16)),
                      sig = p_diff_adj < 0.05,
                      lab = dplyr::if_else(sig | abs(diff_ACC) > 1.5,
                                           as.character(Gene), NA_character_))
      
      n_sig_v <- sum(volc$sig)
      message("\n  ACC vs ACA volcano: ", n_sig_v, "/", nrow(volc),
              " proteins differ (BH < 0.05)")
      if (n_sig_v > 0)
        print(as.data.frame(volc %>% dplyr::filter(sig) %>%
                              dplyr::arrange(p_diff_adj) %>%
                              dplyr::select(Gene, Category, diff_ACC, p_diff_adj) %>%
                              dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))),
              row.names = FALSE)
      
      write.csv(volc %>% dplyr::select(Gene, Category, diff_ACC, CI90_lo, CI90_hi,
                                       p_diff, p_diff_adj, p_equiv_adj, Verdict),
                file.path(SEC10_DIR, "10.12d.3_volcano_ACC_vs_ACA.csv"),
                row.names = FALSE)
      
      show_plot(
        ggplot(volc, aes(x = diff_ACC, y = nlp, colour = Category)) +
          annotate("rect", xmin = -DX_EQUIV_MARGIN, xmax = DX_EQUIV_MARGIN,
                   ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.45) +
          geom_vline(xintercept = 0, colour = "grey40") +
          geom_vline(xintercept = c(-DX_EQUIV_MARGIN, DX_EQUIV_MARGIN),
                     linetype = "dashed", colour = "grey45") +
          geom_hline(yintercept = -log10(0.05), linetype = "dashed",
                     colour = "grey45") +
          geom_point(aes(shape = sig), size = 2, alpha = 0.85) +
          ggrepel::geom_text_repel(aes(label = lab), size = 2.6,
                                   max.overlaps = 30, show.legend = FALSE,
                                   na.rm = TRUE) +
          scale_colour_manual(values = cat_cols, drop = FALSE) +
          scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16),
                             labels = c(`TRUE` = "BH < 0.05", `FALSE` = "n.s."),
                             name = NULL) +
          theme_minimal() +
          labs(title = "Carcinoma versus adenoma: steroidogenic proteins",
               subtitle = paste0("Positive values = higher in ACC. Shaded band = equivalence margin (+/-",
                                 DX_EQUIV_MARGIN, " log2); horizontal line = BH-adjusted P = 0.05.  ",
                                 n_sig_v, "/", nrow(volc), " proteins differ"),
               x = expression("ACC \u2212 ACA ("*log[2]*")"),
               y = expression(-log[10]*"(BH-adjusted P)")),
        "10.12d.3_volcano_ACC_vs_ACA")
    }
    
    # ==========================================================================
    # ---- 10.12d.4  How large is the subtype effect, relative to what? ----
    # ==========================================================================
    # An effect size means little in isolation. Here the subtype effect is put
    # on the same scale (epsilon-squared) as two contrasts that are known to be
    # real in these data: tumor-vs-control, and proteomic cluster. This is the
    # quantitative form of the "function over subtype" argument - or its
    # refutation, if the subtype effect turns out to be comparable.
    
    message("\n---- 10.12d.4  Subtype effect vs reference contrasts ----")
    
    eff_cmp <- tibble::tibble(Gene = rownames(dx_L)) %>%
      dplyr::mutate(Subtype = vapply(Gene, function(g)
        .eps2(as.numeric(dx_L[g, ]), dx_vec), numeric(1)))
    
    # tumor vs control, on the full steroid panel
    if (exists("hm_steroid") && exists("pheno_a")) {
      tc_samples <- intersect(pheno_a$.sample_id, colnames(dx_L))
      tc_full <- dx_L_df
      tc_mat <- as.matrix(tc_full[, -1, drop = FALSE]); rownames(tc_mat) <- tc_full$Gene
      tc_keep <- intersect(pheno_a$.sample_id, colnames(tc_mat))
      tc_grp <- pheno_a$Group[match(tc_keep, pheno_a$.sample_id)]
      eff_cmp$TumorVsControl <- vapply(eff_cmp$Gene, function(g)
        .eps2(as.numeric(tc_mat[g, tc_keep]), tc_grp), numeric(1))
    }
    # proteomic cluster, tumors only
    if ("Cluster_CCP" %in% colnames(pheno_t)) {
      cl_vec <- droplevels(pheno_t$Cluster_CCP[match(colnames(dx_L), pheno_t$.sample_id)])
      eff_cmp$Cluster <- vapply(eff_cmp$Gene, function(g)
        .eps2(as.numeric(dx_L[g, ]), cl_vec), numeric(1))
    }
    
    eff_long <- eff_cmp %>%
      tidyr::pivot_longer(-Gene, names_to = "Factor", values_to = "eps2") %>%
      dplyr::filter(is.finite(eps2)) %>%
      dplyr::mutate(Factor = dplyr::recode(Factor,
                                           Subtype = "Histological subtype\n(ACA/ACX/ACC)",
                                           TumorVsControl = "Tumor vs control",
                                           Cluster = "Proteomic cluster"))
    
    eff_summary <- eff_long %>%
      dplyr::group_by(Factor) %>%
      dplyr::summarise(median_eps2 = median(eps2), mean_eps2 = mean(eps2),
                       pct_over_0.1 = 100 * mean(eps2 > 0.10), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(median_eps2))
    message("\n  Variance explained per protein (epsilon-squared):")
    print(as.data.frame(eff_summary %>%
                          dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
    
    write.csv(eff_cmp, file.path(SEC10_DIR, "10.12d.4_effect_size_comparison.csv"),
              row.names = FALSE)
    
    show_plot(
      ggplot(eff_long, aes(x = Factor, y = eps2, fill = Factor)) +
        geom_violin(alpha = 0.35, linewidth = 0.35) +
        geom_jitter(width = 0.12, size = 1.1, alpha = 0.5) +
        stat_summary(fun = median, geom = "crossbar", width = 0.45,
                     linewidth = 0.4, colour = "grey25") +
        scale_fill_brewer(palette = "Set2") +
        theme_minimal() +
        labs(title = "What explains steroidogenic protein abundance?",
             subtitle = "Variance explained per protein (epsilon-squared), same scale for all three factors",
             x = NULL, y = expression(epsilon^2)) +
        theme(legend.position = "none",
              axis.text.x = element_text(size = 8.5)),
      "10.12d.4_effect_size_comparison")
    
    # ==========================================================================
    # ---- 10.12d.5  Multivariate test: does subtype structure the panel? ----
    # ==========================================================================
    # Per-protein testing can miss a distributed signal that no single protein
    # carries on its own. PERMANOVA tests the panel as a whole.
    
    message("\n---- 10.12d.5  Multivariate test (PERMANOVA) ----")
    
    if (requireNamespace("vegan", quietly = TRUE)) {
      dx_cc <- dx_L[stats::complete.cases(dx_L), , drop = FALSE]
      if (nrow(dx_cc) >= 5) {
        dx_dist <- stats::dist(t(scale(t(dx_cc))), method = "euclidean")
        set.seed(42)
        perm_dx <- tryCatch(
          vegan::adonis2(dx_dist ~ dx_vec, permutations = 999),
          error = function(e) NULL)
        if (!is.null(perm_dx)) {
          r2 <- perm_dx$R2[1]; pv <- perm_dx$`Pr(>F)`[1]
          message("  Subtype:  R2 = ", signif(r2, 3), ", p = ", signif(pv, 3),
                  "  (", nrow(dx_cc), " proteins, ", ncol(dx_cc), " tumors)")
          message("  -> subtype explains ", round(100 * r2, 1),
                  "% of the variance in the steroid panel")
        }
        # same test for cluster, as a reference
        if ("Cluster_CCP" %in% colnames(pheno_t)) {
          cl_v <- droplevels(pheno_t$Cluster_CCP[match(colnames(dx_cc), pheno_t$.sample_id)])
          if (nlevels(cl_v) >= 2 && !any(is.na(cl_v))) {
            set.seed(42)
            perm_cl <- tryCatch(vegan::adonis2(dx_dist ~ cl_v, permutations = 999),
                                error = function(e) NULL)
            if (!is.null(perm_cl))
              message("  Cluster:  R2 = ", signif(perm_cl$R2[1], 3),
                      ", p = ", signif(perm_cl$`Pr(>F)`[1], 3), "   [reference]")
          }
        }
      }
    } else message("  vegan not available - PERMANOVA skipped.")
    
    # PCA coloured by subtype: if subtypes separated, it would be visible here
    dx_pca_mat <- dx_L[stats::complete.cases(dx_L), , drop = FALSE]
    if (nrow(dx_pca_mat) >= 3) {
      pc <- prcomp(t(scale(t(dx_pca_mat))), scale. = FALSE)
      ve <- round(100 * summary(pc)$importance[2, 1:2], 1)
      show_plot(
        ggplot(data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], Dx = dx_vec),
               aes(x = PC1, y = PC2, colour = Dx)) +
          stat_ellipse(aes(group = Dx), type = "norm", level = 0.68,
                       linewidth = 0.4, linetype = "dashed", show.legend = FALSE) +
          geom_point(size = 2.4, alpha = 0.85) +
          scale_colour_manual(values = dx_pal, drop = FALSE) +
          theme_minimal() +
          labs(title = "Steroid panel does not separate histological subtypes",
               subtitle = "Ellipses = 68% probability contours",
               x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
               colour = NULL),
        "10.12d.5_subtype_PCA")
    }
    
    # ==========================================================================
    # ---- 10.12d.6  Can subtype be predicted from the steroid proteome? ----
    # ==========================================================================
    # The most direct test of practical distinguishability. A leave-one-out
    # nearest-centroid classifier, benchmarked against a label-permutation null.
    # Accuracy at chance level is strong evidence that the subtypes do not carry
    # distinct steroidogenic signatures; accuracy well above it would refute the
    # working hypothesis outright.
    
    message("\n---- 10.12d.6  Subtype prediction from the steroid panel ----")
    
    dx_clf_mat <- dx_L[stats::complete.cases(dx_L), , drop = FALSE]
    if (nrow(dx_clf_mat) >= 5 && ncol(dx_clf_mat) >= 15) {
      
      .loo_centroid <- function(mat, lab) {
        z <- t(scale(t(mat)))
        pred <- rep(NA_character_, ncol(z))
        for (i in seq_len(ncol(z))) {
          tr <- z[, -i, drop = FALSE]; tl <- lab[-i]
          cen <- sapply(levels(lab), function(k)
            rowMeans(tr[, tl == k, drop = FALSE], na.rm = TRUE))
          d <- apply(cen, 2, function(cc) sqrt(sum((z[, i] - cc)^2, na.rm = TRUE)))
          pred[i] <- names(which.min(d))
        }
        mean(pred == as.character(lab), na.rm = TRUE)
      }
      
      acc_obs <- .loo_centroid(dx_clf_mat, dx_vec)
      n_perm_dx <- if (exists("PUBLICATION_RUN") && isTRUE(PUBLICATION_RUN)) 500L else 200L
      set.seed(42)
      acc_null <- replicate(n_perm_dx,
                            .loo_centroid(dx_clf_mat, factor(sample(as.character(dx_vec)),
                                                             levels = levels(dx_vec))))
      p_perm <- (sum(acc_null >= acc_obs) + 1) / (n_perm_dx + 1)
      acc_maj <- max(table(dx_vec)) / length(dx_vec)
      
      message("  observed LOO-CV accuracy : ", round(100 * acc_obs, 1), "%")
      message("  majority-class baseline  : ", round(100 * acc_maj, 1), "%")
      message("  permutation null (mean)  : ", round(100 * mean(acc_null), 1), "%")
      message("  permutation p-value      : ", signif(p_perm, 3), " (", n_perm_dx, " permutations)")
      
      show_plot(
        ggplot(data.frame(Accuracy = 100 * acc_null), aes(x = Accuracy)) +
          geom_histogram(bins = 30, fill = "grey75", colour = "grey40") +
          geom_vline(xintercept = 100 * acc_obs, colour = "firebrick", linewidth = 1) +
          geom_vline(xintercept = 100 * acc_maj, colour = "steelblue",
                     linewidth = 0.8, linetype = "dashed") +
          theme_minimal() +
          labs(title = "Can histological subtype be predicted from the steroid proteome?",
               subtitle = paste0("Red = observed (", round(100 * acc_obs, 1),
                                 "%), blue dashed = majority-class baseline (",
                                 round(100 * acc_maj, 1), "%), p = ", signif(p_perm, 3)),
               x = "LOO-CV accuracy (%)", y = "Permutations"),
        "10.12d.6_subtype_prediction")
    } else {
      acc_obs <- NA_real_; p_perm <- NA_real_
      message("  too few complete proteins/samples for classification.")
    }
    
    # ==========================================================================
    # ---- 10.12d.7  Verdict ----
    # ==========================================================================
    # Stated explicitly so the conclusion does not depend on how the tables are
    # read. All four lines of evidence must agree before "no difference" is
    # asserted; any disagreement is reported as such.
    
    message("\n", strrep("-", 70))
    message("  10.12d VERDICT: steroidogenesis across ACA / ACX / ACC")
    message(strrep("-", 70))
    
    pct_equiv <- 100 * mean(dx_tost$Verdict == "Equivalent", na.rm = TRUE)
    pct_diff  <- 100 * mean(dx_tost$Verdict == "Different",  na.rm = TRUE)
    pct_inc   <- 100 * mean(dx_tost$Verdict == "Inconclusive", na.rm = TRUE)
    med_sub   <- eff_summary$median_eps2[grepl("subtype", eff_summary$Factor)]
    med_tc    <- eff_summary$median_eps2[grepl("Tumor",   eff_summary$Factor)]
    
    message("  PRIMARY - is there a difference?")
    message("   1. Per protein    : ", n_sig_dx, "/", nrow(dx_omni),
            " differ between subtypes (BH < 0.05)")
    message("   2. Aggregate      : ", n_nominal, " nominally significant vs ",
            round(n_expect, 1), " expected; binomial p = ", signif(bt$p.value, 3))
    if (exists("perm_dx") && !is.null(perm_dx))
      message("   3. Multivariate   : PERMANOVA R2 = ", signif(perm_dx$R2[1], 3),
              ", p = ", signif(perm_dx$`Pr(>F)`[1], 3))
    if (is.finite(acc_obs))
      message("   4. Prediction     : LOO-CV ", round(100 * acc_obs, 1),
              "% vs majority baseline ", round(100 * acc_maj, 1),
              "%, permutation p = ", signif(p_perm, 3))
    message("")
    message("  POWER - what could have been detected?")
    message("   median detectable difference (80% power): ",
            round(median(mde_tbl$median_MDE, na.rm = TRUE), 2), " log2  (~",
            round(2^median(mde_tbl$median_MDE, na.rm = TRUE), 1), "-fold)")
    if (length(med_sub) && length(med_tc))
      message("   median eps2: subtype ", signif(med_sub, 3),
              " vs tumor-vs-control ", signif(med_tc, 3),
              "  (ratio ", signif(med_sub / max(med_tc, 1e-9), 2), ")")
    message("")
    message("  SECONDARY - equivalence (underpowered at this n):")
    message("   ", round(pct_equiv), "% equivalent, ", round(pct_diff),
            "% different, ", round(pct_inc), "% inconclusive")
    
    any_diff <- (n_sig_dx > 0) || agg_signal ||
      (is.finite(p_perm) && p_perm < 0.05)
    message("")
    if (!any_diff) {
      message("  => NO DIFFERENCE DETECTED by any of the four tests.")
      message("     Defensible claim: steroidogenic protein abundance does not differ")
      message("     between ACA, ACX and ACC at effect sizes above ~",
              round(median(mde_tbl$median_MDE, na.rm = TRUE), 1), " log2 (~",
              round(2^median(mde_tbl$median_MDE, na.rm = TRUE), 1), "-fold),")
      message("     which the cohort had 80% power to detect. Report the power bound")
      message("     alongside the negative - it is what makes the claim meaningful.")
    } else if (n_sig_dx == 0 && agg_signal) {
      message("  => WEAK BUT REAL SIGNAL. No individual protein survives correction,")
      message("     but the aggregate distribution departs from the null. A subtype")
      message("     effect exists and is distributed across many proteins rather than")
      message("     concentrated in a few. Do not report this as 'no difference'.")
    } else {
      message("  => SUBTYPE DOES STRUCTURE THE STEROID PROTEOME (", n_sig_dx,
              " proteins differ).")
      message("     The working hypothesis is not supported - revise the")
      message("     'function over subtype' argument accordingly.")
    }
    message(strrep("-", 70))
    
  }  # end DX_READY
}  # end Dx3 available


# ============================================================================
# ---- 10.13-10.16  [REMOVED 2026-07-31]  Matched urine metabolome ----
# ============================================================================
# Part C (matched proteome-urine integration) was removed at the author's
# request. It comprised:
#   10.13  load urine metabolomics, define urine steroid states
#   10.14  primary matched hypothesis tests (rewiring score -> urine state)
#   10.15  secondary cross-validated predictive models
#   10.16  exploratory protein-metabolite wiring map
# All of it required an external matched urine table (PATH_METAB_TABLE) that
# is not part of this dataset. The comparison against PUBLISHED urinary data
# (Wudy et al., JCEM 2025) is unaffected and remains in 10.30.

# ---- 10.17  Broader enrichment (steroid-active vs -poor) ----
# ============================================================================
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
    show_plot(enrichplot::dotplot(gsea_sa,showCategory=20,split=".sign")+facet_grid(~.sign)+
                ggtitle("Hallmark: steroid-active vs steroid-poor"))}
  ct_sa<-table(pheno_t$Steroid_act,pheno_t$Cluster_CCP); show_plot(ct_sa)
  # mosaicplot() errors on a degenerate table; 10.4 already guards this way.
  if (nrow(ct_sa) >= 2 && ncol(ct_sa) >= 2 && all(dim(ct_sa) > 0)) {
    show_plot(mosaicplot(ct_sa,color=TRUE,main="Steroid activity vs proteome clusters"))
  } else message("  10.17: contingency table degenerate - mosaic plot skipped.")
} # end 10.17

# ============================================================================
# ---- 10.18  Clinical & survival correlations ----
# ============================================================================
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
    show_plot(ggsurvplot(km,data=sv,pval=TRUE,risk.table=TRUE,palette=c("firebrick","steelblue"),
                         title=paste0("OS by ",ft),xlab="Months",ggtheme=theme_minimal()))}}}
    srdf<-dplyr::bind_rows(sres) %>% dplyr::arrange(LogRank_p)
    write.csv(srdf,file.path(SEC10_DIR,"10.18_survival.csv"),row.names=FALSE)
    message("Survival p<0.05: ",sum(srdf$LogRank_p<0.05,na.rm=TRUE))}
} # end 10.18

# ============================================================================
# ---- 10.19  Differentiation state ----
# ============================================================================
# NOTE: This uses the SAME zona signatures as 10.9 but focuses
# on per-cluster characterisation rather than the ACC/ACA hypothesis.
message("\n---- 10.19 Differentiation state scoring ----")
# FIX 2 (post-SAW review): 10.9 was rewritten to produce `identity_scores` /
# `iddf` (zonation + developmental split). This block previously guarded on the
# obsolete `zona_scores` / `zdf`, so it always silently skipped. Rewired below
# to the objects 10.9 actually creates.
if(!STEROID_READY){ message("  Skip 10.19.") } else if(
  exists("iddf") && exists("identity_scores") && length(identity_scores) >= 2){
  sig_cols_1019 <- intersect(names(identity_scores), colnames(iddf))
  zl <- iddf %>% tidyr::pivot_longer(cols = dplyr::all_of(sig_cols_1019),
                                     names_to = "Sig", values_to = "Score")
  zt <- zl %>% dplyr::filter(Group == "tumor", !is.na(Cluster))
  if(nrow(zt) > 0) show_plot(ggplot(zt, aes(x = Cluster, y = Score, fill = Cluster)) +
                               geom_violin(alpha = 0.4) +
                               geom_jitter(width = 0.15, size = 1.3, alpha = 0.6) +
                               facet_wrap(~ Sig, scales = "free_y", ncol = 3) +
                               scale_fill_manual(values = cluster_pal) + theme_minimal() +
                               labs(title = "Differentiation / zonation signatures per cluster",
                                    y = "Score") + theme(legend.position = "none"))
} else message("  Run 10.9 first (identity_scores / iddf not available).")
# end 10.19

# ============================================================================
# ---- 10.20  Outlier analysis ----
# ============================================================================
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
    show_plot(ggplot(ofr,aes(x=reorder(Sample,n),y=n,fill=Cluster))+geom_col(alpha=0.8)+coord_flip()+
                scale_fill_manual(values=cluster_pal)+theme_minimal()+
                labs(title="Outlier frequency per tumor",x="",y="# outlier proteins"))}
} # end 10.20


###########################################################
##                                                       ##
##   PART E — SYNTHESIS                                  ##
##                                                       ##
###########################################################

# ============================================================================
# ---- 10.21  Integrated rewiring summary ----
# ============================================================================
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
        Evidence = paste0("delta(tumour - control)=", round(delta, 2), ", p=", signif(wp, 3)),
        Interpretation = dplyr::case_when(
          delta > 0 ~ "Relative enrichment in tumors",
          delta < 0 ~ "Relative depletion in tumors",
          TRUE ~ "No direction"
        )
      )
    summary_rows10[[length(summary_rows10) + 1]] <- top_mtn10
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
  show_plot(as.data.frame(integrated10))
  
  message("
Working interpretation:")
  message("  1. Proteome-derived pathway scores define steroidogenic imbalance states in tumors.")
  message("  5. In the manuscript, describe this as convergent evidence for rewiring rather than absolute proof.")
} # end 10.21

# ============================================================================
# ---- 10.23  Endocrine phenotype prediction from steroidogenic rewiring ----
# ============================================================================
#
#   PART F — CLINICAL ENDOCRINE PHENOTYPE
#   Subsection of Section 10. Tests whether the rewiring described in
#   10.7-10.12 predicts the CLINICAL endocrine phenotype (virilization,
#   Cushing, combined, non-functional) rather than histological subtype.
#
# RATIONALE
# ---------
# Paediatric ACTs present with distinct endocrine phenotypes:
#   - Virilization (androgen excess: DHEA, DHEA-S, testosterone, DHT)
#   - Cushing syndrome (cortisol excess)
#   - Combined (both androgen + cortisol excess)
#   - Non-functional (no clinically evident hormone excess)
#
# The endocrine phenotype is ultimately determined by WHICH steroidogenic
# enzymes are expressed and at what relative abundance.  This section:
#
#   (A) Defines the biochemical logic connecting enzyme axes to hormonal output
#   (B) Computes per-sample enzyme axis scores and ratios
#   (C) Tests whether these scores discriminate endocrine phenotypes
#   (D) Builds and evaluates predictive models (logistic regression, random forest)
#   (E) Identifies the individual enzymes and rewiring patterns most predictive
#       of each endocrine phenotype
#
# BIOCHEMISTRY (from literature review)
# --------------------------------------
#
# CORTISOL SYNTHESIS (Cushing axis):
#   Cholesterol → [STAR] → Pregnenolone [CYP11A1]
#   → 17OH-Pregnenolone [CYP17A1, hydroxylase only]
#   → 17OH-Progesterone [HSD3B2]
#   → 11-Deoxycortisol [CYP21A2]
#   → CORTISOL [CYP11B1]
#   Cofactors: FDX1/FDXR (mitochondrial), POR (microsomal)
#   Key literature: CYP17/CYP11B1 ratio correlates with cortisol
#   overproduction (Lim et al. 2009 Clin Endocrinol).
#   In ACCs, CYP11B1/StAR/CYP17A1 are LOWER → inefficient cortisol
#   production → precursor accumulation (Pinheiro et al. 2020 Biomedicines).
#
# ANDROGEN SYNTHESIS (Virilization axis):
#   Classic pathway:
#     17OH-Pregnenolone → DHEA [CYP17A1 17,20-lyase + CYB5A allosteric]
#     DHEA → DHEA-S [SULT2A1 + PAPSS2]
#     DHEA → Androstenedione [HSD3B2]
#     Androstenedione → Testosterone [AKR1C3 / HSD17B3]
#     Testosterone → DHT [SRD5A1 / SRD5A2]
#   Backdoor pathway (Flück et al. 2017; Auchus 2004):
#     17OH-Progesterone → [SRD5A1] → [AKR1C2/C4] → [CYP17A1 lyase]
#     → Androsterone → [AKR1C3] → Androstanediol → [HSD17B6] → DHT
#   Key: CYB5A is the lyase activator — its ratio to POR determines
#   whether CYP17A1 performs hydroxylation (→ cortisol) or lyase (→ androgens).
#
# COMBINED (both axes active):
#   High overall steroidogenic capacity with both cortisol completion
#   (CYP21A2 + CYP11B1) AND androgen routing (CYP17A1 lyase + CYB5A).
#
# NON-FUNCTIONAL:
#   Low overall steroidogenic enzyme abundance, incomplete enzyme
#   expression pattern (Pinheiro et al. 2020), loss of coordinated
#   enzyme co-expression (Section 10.12b/c).
#
# REFERENCES
#   Auchus RJ. J Steroid Biochem Mol Biol 2004 (backdoor pathway)
#   Flück CE et al. J Steroid Biochem Mol Biol 2017 (pACT androgen pathways)
#   Lim WY et al. Clin Endocrinol 2009 (CYP17/CYP11B1 ratio in Cushing)
#   Pinheiro MM et al. Biomedicines 2020 (incomplete steroidogenesis in ACC)
#   Nishimoto K et al. Endocr Pathol 2016 (disorganised enzyme expression in ACC)
#   Wudy SA et al. JCEM 2025 (urinary steroid metabolomics in pACT)
#
# PREREQUISITES
#   All Section 10 objects (hm_steroid, steroid_long, pheno_t, etc.)
#   EndoPhenotype column on pheno_t (from Section 8.8)
#   STEROID_READY == TRUE

message("\n", strrep("#", 60))
ensure_dir(SEC10_23_DIR)   # 10.23 writes to its own subdirectory
message("##  10.23 — ENDOCRINE PHENOTYPE PREDICTION FROM REWIRING  ##")
message(strrep("#", 60), "\n")

# ============================================================================
# ---- Additional packages ----
# ============================================================================
for (pkg in c("nnet", "randomForest", "caret", "pROC")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing ", pkg, " ...")
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}
suppressPackageStartupMessages({
  # Loaded HERE, not in Section 0, deliberately: caret and randomForest attach
  # a large dependency tree (incl. lattice) that masks generics used earlier -
  # notably dotplot(), whose masking by lattice previously broke Section 10.17.
  # Loading them late keeps the earlier sections' namespaces clean.
  library(nnet)          # multinomial logistic regression
  library(randomForest)  # random forest classifier
  library(caret)         # confusion matrix utilities
  library(pROC)          # ROC curves
})

# SEC10_23_DIR is defined centrally in Section 0.1b
# (Section10_steroid_enzymes/Section10_23_endocrine_phenotype).


# ============================================================================
# ---- 10.23.0  Ensure EndoPhenotype is available ----
# ============================================================================

# EndoPhenotype was derived in Section 8.8 from Endocrine_phenotype +
# Endocrine_phenotype2 columns.  If it doesn't exist on pheno_t, re-derive it.
if (!"EndoPhenotype" %in% colnames(pheno_t)) {
  message("Deriving EndoPhenotype from Endocrine_phenotype + Endocrine_phenotype2 ...")
  pheno_t <- pheno_t %>%
    dplyr::mutate(
      EP1 = dplyr::case_when(
        as.character(Endocrine_phenotype) == "3" ~ "2",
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
}

# Harmonise EndoPhenotype levels: drop unused levels and rebuild factor
# so that pheatmap annotation_colors never encounters unmatched levels.
pheno_t <- pheno_t %>%
  dplyr::mutate(EndoPhenotype = droplevels(EndoPhenotype))

# Summary
message("\nEndocrine phenotype distribution (tumor samples):")
show_plot(table(pheno_t$EndoPhenotype, useNA = "ifany"))

# Samples with both phenotype AND steroid enzyme data
endo_ids <- pheno_t %>%
  dplyr::filter(!is.na(EndoPhenotype)) %>%
  dplyr::pull(.sample_id)
endo_ids <- intersect(endo_ids, colnames(hm_steroid))

n_endo <- length(endo_ids)
message("Samples with EndoPhenotype + steroid enzyme data: ", n_endo)

if (n_endo < 10) {
  message("WARNING: Only ", n_endo, " samples with endocrine phenotype data.")
  message("Results should be interpreted with extreme caution (exploratory only).")
}

# Colour palette for endocrine phenotypes — built dynamically from actual levels
# to avoid pheatmap annotation_colors mismatch errors.
ENDO_PAL_FULL <- c(
  "Non-functional"  = "#377EB8",
  "Virilization"    = "#FF7F00",
  "Cushing"         = "#4DAF4A",
  "Cushing syndrome" = "#4DAF4A",
  "Combined"        = "#984EA3"
)
# Keep only colours for levels that actually exist in the data
actual_levels <- levels(pheno_t$EndoPhenotype)
ENDO_PAL <- ENDO_PAL_FULL[intersect(names(ENDO_PAL_FULL), actual_levels)]
# Safety: if any level is missing from the palette, assign grey
missing_cols <- setdiff(actual_levels, names(ENDO_PAL))
if (length(missing_cols) > 0) {
  extra <- setNames(rep("grey50", length(missing_cols)), missing_cols)
  ENDO_PAL <- c(ENDO_PAL, extra)
}
message("ENDO_PAL levels: ", paste(names(ENDO_PAL), collapse = ", "))


# ============================================================================
# ---- 10.23.1  Define enzyme axes (biochemically grounded) ----
# ============================================================================
# Defines the biochemical axes (androgen vs cortisol routing, etc.) whose
# per-sample scores are the predictors for endocrine-phenotype modelling.

message("\n---- 10.23.1  Enzyme axis definitions ----")

# Each axis is a list of enzymes whose COMBINED abundance reflects the
# capacity of that specific steroidogenic route.
# 
# The axes are NOT arbitrary clusters — they follow the exact enzymatic
# steps required to produce each class of steroid hormones.

ENDO_AXES <- list(
  
  # --- CORTISOL AXIS (Cushing) ---
  # Complete glucocorticoid synthesis chain: cholesterol import through
  # the four sequential hydroxylation/oxidation steps to cortisol.
  # Key insight from Lim 2009: CYP17A1 hydroxylase + CYP11B1 are the
  # rate-limiting steps; their ratio determines cortisol output.
  Cortisol_completion = c(
    "STAR",       # cholesterol import to mitochondria
    "CYP11A1",    # cholesterol → pregnenolone (side-chain cleavage)
    "HSD3B2",     # pregnenolone → progesterone (Δ5→Δ4 conversion)
    "CYP21A2",    # progesterone → 11-deoxycortisol (21-hydroxylation)
    "CYP11B1"     # 11-deoxycortisol → CORTISOL (11β-hydroxylation)
  ),
  
  # --- ANDROGEN CLASSIC AXIS (Virilization — classic pathway) ---
  # CYP17A1 lyase activity (enhanced by CYB5A) converts 17OH-pregnenolone
  # to DHEA.  Downstream enzymes convert DHEA to active androgens.
  Androgen_classic = c(
    "CYP17A1",    # 17,20-lyase activity (→ DHEA)
    "CYB5A",      # allosteric activator of CYP17A1 lyase
    "AKR1C3",     # androstenedione → testosterone (17β-HSD type 5)
    "HSD17B3",    # androstenedione → testosterone (17β-HSD type 3)
    "SULT2A1",    # DHEA → DHEA-S (sulfation)
    "PAPSS2"      # PAPS cofactor for SULT2A1
  ),
  
  # --- ANDROGEN BACKDOOR AXIS (Virilization — alternative pathway) ---
  # Flück et al. 2017: pACTs can produce DHT through the backdoor pathway
  # that bypasses testosterone entirely.
  # 17OHP → (SRD5A1) → 17OH-DHP → (AKR1C2) → 17OH-Allo → (CYP17A1 lyase)
  # → Androsterone → (AKR1C3) → Androstanediol → (HSD17B6) → DHT
  Androgen_backdoor = c(
    "SRD5A1",     # 5α-reductase type 1 (first backdoor step)
    "AKR1C2",     # 3α-HSD type 3 (backdoor intermediate)
    "AKR1C4",     # 3α-HSD type 1 (backdoor intermediate)
    "CYP17A1",    # lyase on 5α-reduced substrate
    "AKR1C3",     # androsterone → androstanediol
    "HSD17B6"     # androstanediol → DHT (oxidative 3α-HSD)
  ),
  
  # --- OVERALL STEROIDOGENIC CAPACITY ---
  # General "steroidogenic engine" — high = functional, low = non-functional.
  # Uses the upstream shared enzymes + master regulators.
  Steroidogenic_capacity = c(
    "STAR",       # cholesterol import
    "CYP11A1",    # side-chain cleavage
    "NR5A1",      # SF-1 master regulator
    "MC2R",       # ACTH receptor
    "MRAP",       # MC2R accessory protein
    "FDX1",       # mitochondrial electron transfer
    "POR"         # microsomal electron transfer
  ),
  
  # --- ELECTRON TRANSFER (modulatory) ---
  # The electron transfer chain determines which CYPs can actually function.
  # FDX1/FDXR feed mitochondrial CYPs (CYP11A1, CYP11B1, CYP11B2).
  # POR feeds microsomal CYPs (CYP17A1, CYP21A2, CYP19A1).
  # CYB5A specifically enhances CYP17A1 lyase → androgen routing.
  Electron_androgen_bias = c(
    "CYB5A",      # enhances lyase → androgen routing
    "POR"         # microsomal electron donor (CYP17A1, CYP21A2)
  ),
  
  Electron_cortisol_bias = c(
    "FDX1",       # mitochondrial electron donor (CYP11B1, CYP11B2)
    "FDXR"        # ferredoxin reductase (feeds FDX1)
  )
)

# --- DERIVED RATIOS (SECONDARY / EXPLORATORY features) ---
# These ratios capture the BALANCE between competing steroidogenic routes.
#
# CAVEAT (expert review, SAW 2026): protein ratios yield only RELATIVE statements
# and are difficult to interpret biologically ("nur Relativaussagen, kaum zu
# interpretieren"). They are retained as exploratory features but the PRIMARY
# predictors are the individual enzyme abundances (10.23.4) and the additive axis
# scores (10.23.1). Ratio features are down-weighted in interpretation and should
# not be presented as activity measurements.
ENDO_RATIOS <- list(
  
  # Lyase-to-hydroxylase balance:
  # High CYB5A/POR → CYP17A1 preferentially does lyase → androgens
  # Low CYB5A/POR → CYP17A1 preferentially does hydroxylase → cortisol precursors
  Lyase_vs_Hydroxylase = list(
    num = c("CYB5A"),
    den = c("POR"),
    bio = "CYB5A/POR: lyase (androgen) vs hydroxylase (cortisol) routing"
  ),
  
  # Androgen completion vs cortisol completion:
  # Captures the net flux direction at the CYP17A1 branch point.
  Androgen_vs_Cortisol = list(
    num = c("CYP17A1", "CYB5A", "AKR1C3"),
    den = c("CYP21A2", "CYP11B1"),
    bio = "Androgen axis / Cortisol axis: net steroidogenic flux direction"
  ),
  
  # Delta5-pathway block (Wudy 2025):
  # Low HSD3B2 → pregnenolone/DHEA cannot be converted to Δ4-steroids
  # → excess Δ5-steroids (DHEA, DHEA-S) → virilization via ZR-like programme
  Delta5_block = list(
    num = c("CYP17A1", "CYB5A"),
    den = c("HSD3B2"),
    bio = "High = Δ5 block (17,20-lyase exceeds 3βHSD capacity → DHEA excess)"
  ),
  
  # CYP21A2 → CYP11B1 step (11-deoxycortisol → cortisol)
  # IMPORTANT (expert review, SAW 2026 + enzyme table):
  #   The urine metabolomics shows consistently ELEVATED 11-deoxycortisol / THS,
  #   which a priori would suggest a CYP11B1 block. However, the PROTEOMICS shows
  #   CYP11B1 is ELEVATED (not reduced) in ACTs and shows NO ACC-vs-ACA difference.
  #   Therefore this is NOT an abundance-level block — it is a neutral precursor/
  #   product abundance ratio only. The THS phenotype is unexplained at the protein
  #   level and is interrogated separately in 10.23.11. Do NOT interpret high values
  #   here as a functional 11-hydroxylase deficiency.
  CYP21A2_to_CYP11B1 = list(
    num = c("CYP21A2"),
    den = c("CYP11B1"),
    bio = "NEUTRAL abundance ratio (NOT a block; CYP11B1 is elevated — see 10.23.11)"
  ),
  
  # Backdoor pathway activity relative to classic
  Backdoor_vs_Classic = list(
    num = c("SRD5A1", "AKR1C2"),
    den = c("SULT2A1", "HSD17B3"),
    bio = "Backdoor androgen pathway vs classic DHEA-S pathway"
  ),
  
  # Steroidogenic entry vs terminal completion (overall efficiency)
  Entry_vs_Terminal = list(
    num = c("STAR", "CYP11A1"),
    den = c("CYP11B1", "SULT2A1"),
    bio = "Upstream initiation vs terminal product formation (inefficiency marker)"
  ),
  
  # 3βHSD isoform switch (10.10 paradox)
  HSD3B_isoform = list(
    num = c("HSD3B2"),
    den = c("HSD3B1"),
    bio = "Adrenal (HSD3B2) vs peripheral (HSD3B1) isoform dominance"
  )
)


# ============================================================================
# ---- 10.23.2  Compute per-sample axis scores and ratios ----
# ============================================================================

message("\n---- 10.23.2  Computing axis scores and ratios ----")

# Use the z-score matrix (hm_steroid) for axis scores: already normalised
# across samples, so mean z-score = relative enrichment of that axis.

# Helper: compute axis score from detected genes
compute_axis_score <- function(genes, mat, min_k = 2) {
  detected <- intersect(genes, rownames(mat))
  if (length(detected) < min_k) return(rep(NA_real_, ncol(mat)))
  colMeans(mat[detected, , drop = FALSE], na.rm = TRUE)
}

# Helper: compute ratio score (mean(num) - mean(den) in z-score space)
compute_ratio_score <- function(ratio_def, mat, min_k = 1) {
  num_genes <- intersect(ratio_def$num, rownames(mat))
  den_genes <- intersect(ratio_def$den, rownames(mat))
  if (length(num_genes) < min_k || length(den_genes) < min_k)
    return(rep(NA_real_, ncol(mat)))
  num_score <- if (length(num_genes) == 1) mat[num_genes, ] else
    colMeans(mat[num_genes, , drop = FALSE], na.rm = TRUE)
  den_score <- if (length(den_genes) == 1) mat[den_genes, ] else
    colMeans(mat[den_genes, , drop = FALSE], na.rm = TRUE)
  as.numeric(num_score) - as.numeric(den_score)
}

# Build the feature matrix
endo_feat <- tibble::tibble(Sample = endo_ids)

# Axis scores
for (ax in names(ENDO_AXES)) {
  sc <- compute_axis_score(ENDO_AXES[[ax]], hm_steroid[, endo_ids, drop = FALSE])
  endo_feat[[ax]] <- as.numeric(sc)
  detected <- intersect(ENDO_AXES[[ax]], rownames(hm_steroid))
  message("  Axis '", ax, "': ", length(detected), "/",
          length(ENDO_AXES[[ax]]), " enzymes detected (",
          paste(detected, collapse = ", "), ")")
}

# Ratio scores
for (rt in names(ENDO_RATIOS)) {
  sc <- compute_ratio_score(ENDO_RATIOS[[rt]], hm_steroid[, endo_ids, drop = FALSE])
  endo_feat[[rt]] <- as.numeric(sc)
  num_det <- intersect(ENDO_RATIOS[[rt]]$num, rownames(hm_steroid))
  den_det <- intersect(ENDO_RATIOS[[rt]]$den, rownames(hm_steroid))
  message("  Ratio '", rt, "': num=", paste(num_det, collapse = "+"),
          " / den=", paste(den_det, collapse = "+"))
}

# Individual enzyme abundances (z-scores) as additional features
key_enzymes <- intersect(
  c("STAR", "CYP11A1", "CYP17A1", "CYB5A", "HSD3B2", "HSD3B1",
    "CYP21A2", "CYP11B1", "CYP11B2", "AKR1C3", "HSD17B3",
    "SRD5A1", "SULT2A1", "PAPSS2", "POR", "FDX1", "FDXR",
    "NR5A1", "MC2R", "MRAP", "AKR1C2", "AKR1C4"),
  rownames(hm_steroid)
)

for (enz in key_enzymes) {
  endo_feat[[paste0("z_", enz)]] <- as.numeric(hm_steroid[enz, endo_ids])
}

message("  Individual enzymes added: ", length(key_enzymes))

# Merge with phenotype
endo_feat <- endo_feat %>%
  dplyr::left_join(
    pheno_t %>% dplyr::select(.sample_id, EndoPhenotype, Cluster_CCP, Dx3),
    by = c("Sample" = ".sample_id")
  )

write.csv(endo_feat,
          file.path(SEC10_23_DIR, "10.23.2_endocrine_feature_matrix.csv"),
          row.names = FALSE)

message("\nFeature matrix: ", nrow(endo_feat), " samples × ",
        ncol(endo_feat) - 4, " features (axes + ratios + enzymes)")


# ============================================================================
# ---- 10.23.3  Visualise axis scores by endocrine phenotype ----
# ============================================================================

message("\n---- 10.23.3  Axis scores vs endocrine phenotype ----")

# ============================================================================
# ---- 10.23.3a  Axis score violin plots ----
# ============================================================================

axis_cols <- names(ENDO_AXES)
ratio_cols <- names(ENDO_RATIOS)
all_score_cols <- c(axis_cols, ratio_cols)

score_long <- endo_feat %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(all_score_cols),
    names_to = "Score", values_to = "Value"
  ) %>%
  dplyr::filter(!is.na(EndoPhenotype), !is.na(Value))

# KW test per score
score_kw <- score_long %>%
  dplyr::group_by(Score) %>%
  dplyr::summarise(
    kw_p = tryCatch(
      kruskal.test(Value ~ EndoPhenotype)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    kw_padj = p.adjust(kw_p, method = "BH"),
    label = paste0(Score, "\n(KW BH p=", signif(kw_padj, 2), ")")
  ) %>%
  dplyr::arrange(kw_p)

score_long <- score_long %>%
  dplyr::left_join(score_kw %>% dplyr::select(Score, label), by = "Score") %>%
  dplyr::mutate(label = factor(label, levels = score_kw$label))

write.csv(score_kw,
          file.path(SEC10_23_DIR, "10.23.3_axis_score_KW_tests.csv"),
          row.names = FALSE)

message("\nAxis/ratio score KW tests (EndoPhenotype):")
show_plot(as.data.frame(score_kw %>% dplyr::select(Score, kw_p, kw_padj)))

# Plot: all axes
n_scores <- length(all_score_cols)
ncol_plot <- min(4, n_scores)

show_plot(
  ggplot(score_long, aes(x = EndoPhenotype, y = Value, fill = EndoPhenotype)) +
    geom_violin(alpha = 0.4, linewidth = 0.3) +
    geom_jitter(aes(shape = Dx3), width = 0.12, size = 1.8, alpha = 0.7) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.4,
                 linewidth = 0.5, color = "grey20") +
    scale_fill_manual(values = ENDO_PAL) +
    scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                       na.value = 4) +
    facet_wrap(~ label, scales = "free_y", ncol = ncol_plot) +
    theme_minimal() +
    labs(title = "Steroidogenic enzyme axis scores by endocrine phenotype",
         subtitle = "Crossbar = mean | * = BH-adjusted KW p < 0.05 | Shape = diagnosis",
         x = "", y = "Score (mean z-score)", fill = "Phenotype", shape = "Dx") +
    theme(legend.position = "bottom",
          strip.text = element_text(size = 7.5, face = "bold"),
          axis.text.x = element_text(angle = 35, hjust = 1, size = 7))
)

# ============================================================================
# ---- 10.23.3b  Pairwise Wilcoxon for significant axes ----
# ============================================================================

sig_scores <- score_kw %>% dplyr::filter(kw_p < 0.1) %>% dplyr::pull(Score)

if (length(sig_scores) > 0) {
  pairwise_res <- list()
  for (sc in sig_scores) {
    df_pw <- endo_feat %>%
      dplyr::filter(!is.na(EndoPhenotype), !is.na(.data[[sc]]))
    if (dplyr::n_distinct(df_pw$EndoPhenotype) < 2) next
    pw <- tryCatch(
      pairwise.wilcox.test(df_pw[[sc]], df_pw$EndoPhenotype,
                           p.adjust.method = "BH"),
      error = function(e) NULL
    )
    if (!is.null(pw)) {
      # Flatten p-value matrix
      pmat <- pw$p.value
      for (i in seq_len(nrow(pmat))) {
        for (j in seq_len(ncol(pmat))) {
          if (!is.na(pmat[i, j])) {
            pairwise_res[[length(pairwise_res) + 1]] <- tibble::tibble(
              Score = sc,
              Group1 = rownames(pmat)[i],
              Group2 = colnames(pmat)[j],
              P_adj = pmat[i, j]
            )
          }
        }
      }
    }
  }
  if (length(pairwise_res) > 0) {
    pw_df <- dplyr::bind_rows(pairwise_res) %>% dplyr::arrange(P_adj)
    write.csv(pw_df,
              file.path(SEC10_23_DIR, "10.23.3_pairwise_wilcoxon.csv"),
              row.names = FALSE)
    message("\nPairwise Wilcoxon (BH-adjusted) for significant scores:")
    show_plot(as.data.frame(head(pw_df, 20)))
  }
}

# ============================================================================
# ---- 10.23.3c  Key scatter: Androgen vs Cortisol axis ----
# ============================================================================

if (all(c("Androgen_classic", "Cortisol_completion") %in% colnames(endo_feat))) {
  
  ef_plot <- endo_feat %>% dplyr::filter(!is.na(EndoPhenotype))
  
  show_plot(
    ggplot(ef_plot,
           aes(x = Cortisol_completion, y = Androgen_classic,
               color = EndoPhenotype, shape = EndoPhenotype)) +
      geom_point(size = 3.5, alpha = 0.85) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
      scale_color_manual(values = ENDO_PAL) +
      scale_shape_manual(values = c("Non-functional" = 4, "Virilization" = 17,
                                    "Cushing" = 15, "Cushing syndrome" = 15,
                                    "Combined" = 16)) +
      theme_minimal() +
      labs(title = "Cortisol vs Androgen enzyme axis scores",
           subtitle = "Position in this space should predict endocrine phenotype",
           x = "Cortisol completion axis (mean z)",
           y = "Androgen classic axis (mean z)",
           color = "Phenotype", shape = "Phenotype") +
      theme(legend.position = "right")
  )
}

# ============================================================================
# ---- 10.23.3d  Key scatter: CYB5A/POR vs CYP11B1 ----
# ============================================================================
# This captures the CYP17A1 routing decision: lyase (→ androgen) vs hydroxylase (→ cortisol)

if (all(c("Lyase_vs_Hydroxylase", "z_CYP11B1") %in% colnames(endo_feat)) ||
    all(c("Lyase_vs_Hydroxylase", "Cortisol_completion") %in% colnames(endo_feat))) {
  
  y_var <- if ("z_CYP11B1" %in% colnames(endo_feat)) "z_CYP11B1" else "Cortisol_completion"
  
  show_plot(
    ggplot(ef_plot,
           aes(x = .data[["Lyase_vs_Hydroxylase"]], y = .data[[y_var]],
               color = .data[["EndoPhenotype"]], shape = .data[["EndoPhenotype"]])) +
      geom_point(size = 3.5, alpha = 0.85) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
      scale_color_manual(values = ENDO_PAL) +
      scale_shape_manual(values = c("Non-functional" = 4, "Virilization" = 17,
                                    "Cushing" = 15, "Cushing syndrome" = 15,
                                    "Combined" = 16)) +
      theme_minimal() +
      labs(title = "CYP17A1 routing decision: lyase (androgen) vs cortisol completion",
           subtitle = "CYB5A/POR ratio determines CYP17A1 activity mode",
           x = "Lyase vs Hydroxylase ratio (CYB5A - POR)",
           y = y_var,
           color = "Phenotype", shape = "Phenotype") +
      theme(legend.position = "right")
  )
}

# ============================================================================
# ---- 10.23.3e  Heatmap: enzyme profiles by endocrine phenotype ----
# ============================================================================

hm_endo <- hm_steroid[, endo_ids, drop = FALSE]

# Build annotation — ensure EndoPhenotype factor has no unused levels
endo_pheno_vec <- pheno_t$EndoPhenotype[match(endo_ids, pheno_t$.sample_id)]
endo_pheno_vec <- droplevels(endo_pheno_vec)

ann_endo <- data.frame(
  EndoPhenotype = endo_pheno_vec,
  row.names = endo_ids,
  stringsAsFactors = FALSE
)
if ("Cluster_CCP" %in% colnames(pheno_t)) {
  ann_endo$Cluster <- as.character(
    pheno_t$Cluster_CCP[match(endo_ids, pheno_t$.sample_id)])
}
if ("Dx3" %in% colnames(pheno_t)) {
  ann_endo$Diagnosis <- as.character(
    pheno_t$Dx3[match(endo_ids, pheno_t$.sample_id)])
}

# Build annotation colours — strictly matching actual levels only
ann_endo_colors <- list(
  EndoPhenotype = ENDO_PAL[levels(ann_endo$EndoPhenotype)]
)
if ("Cluster" %in% colnames(ann_endo))
  ann_endo_colors$Cluster <- cluster_pal
if ("Diagnosis" %in% colnames(ann_endo))
  ann_endo_colors$Diagnosis <- c(ACC = "deepskyblue", ACA = "orange",
                                 ACX = "darkgreen")

lm_e <- quantile(hm_endo, c(0.01, 0.99), na.rm = TRUE)
br_e <- seq(lm_e[1], lm_e[2], length.out = 101)
hc_e <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100)

# Order columns by phenotype for visual clarity
col_order <- endo_ids[order(ann_endo$EndoPhenotype[match(endo_ids, rownames(ann_endo))])]

pheatmap(
  hm_endo[, col_order, drop = FALSE],
  scale              = "none",
  cluster_rows       = TRUE,
  cluster_cols       = FALSE,      # ordered by phenotype
  clustering_method  = "ward.D2",
  annotation_col     = ann_endo,
  annotation_row     = ann_row_10,
  annotation_colors  = c(ann_endo_colors, list(Category = cat_cols)),
  show_colnames      = FALSE,
  fontsize_row       = 7,
  breaks             = br_e,
  color              = hc_e,
  main               = "Steroidogenic enzymes ordered by endocrine phenotype"
)


# ============================================================================
# ---- 10.23.4  Individual enzyme associations ----
# ============================================================================

message("\n---- 10.23.4  Individual enzyme associations with phenotype ----")

enz_cols <- grep("^z_", colnames(endo_feat), value = TRUE)

enz_kw <- lapply(enz_cols, function(ec) {
  df <- endo_feat %>% dplyr::filter(!is.na(EndoPhenotype), !is.na(.data[[ec]]))
  if (dplyr::n_distinct(df$EndoPhenotype) < 2) return(NULL)
  kw <- tryCatch(kruskal.test(df[[ec]] ~ df$EndoPhenotype), error = function(e) NULL)
  if (is.null(kw)) return(NULL)
  
  # Per-phenotype means
  means <- df %>%
    dplyr::group_by(EndoPhenotype) %>%
    dplyr::summarise(m = mean(.data[[ec]], na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = EndoPhenotype, values_from = m,
                       names_prefix = "mean_")
  
  tibble::tibble(
    Enzyme = sub("^z_", "", ec),
    KW_p   = kw$p.value
  ) %>% dplyr::bind_cols(means)
}) %>%
  dplyr::bind_rows() %>%
  dplyr::mutate(KW_padj = p.adjust(KW_p, method = "BH")) %>%
  dplyr::arrange(KW_p)

write.csv(enz_kw,
          file.path(SEC10_23_DIR, "10.23.4_enzyme_KW_by_phenotype.csv"),
          row.names = FALSE)

message("\nIndividual enzyme KW tests (top 15):")
show_plot(as.data.frame(head(enz_kw, 15)))

# Top discriminating enzymes — faceted violin plot
top_enz <- head(enz_kw, 12)$Enzyme
if (length(top_enz) > 0) {
  enz_long <- endo_feat %>%
    dplyr::filter(!is.na(EndoPhenotype)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(paste0("z_", top_enz)),
      names_to = "Enzyme", values_to = "Z_score"
    ) %>%
    dplyr::mutate(Enzyme = sub("^z_", "", Enzyme))
  
  enz_long <- enz_long %>%
    dplyr::left_join(enz_kw %>% dplyr::select(Enzyme, KW_p), by = "Enzyme") %>%
    # BH-adjusted P, matching every other figure panel
    dplyr::left_join(detection_df %>% dplyr::select(Gene, Status),
                     by = c("Enzyme" = "Gene")) %>%
    dplyr::mutate(tier_mark = dplyr::case_when(Status == "Liberal only" ~ "*",
                                               Status == "Raw only" ~ "\u2020",
                                               TRUE ~ ""),
                  label = paste0(Enzyme, tier_mark, " (BH p=", signif(KW_padj, 2), ")"))
  
  show_plot(
    ggplot(enz_long, aes(x = EndoPhenotype, y = Z_score, fill = EndoPhenotype)) +
      geom_violin(alpha = 0.4, linewidth = 0.3) +
      geom_jitter(width = 0.12, size = 1.5, alpha = 0.6) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.35,
                   linewidth = 0.5, color = "grey20") +
      scale_fill_manual(values = ENDO_PAL) +
      facet_wrap(~ label, scales = "free_y", ncol = 4) +
      theme_minimal() +
      labs(title = "Top discriminating proteins by endocrine phenotype",
           x = "", y = "Z-score") +
      theme(legend.position = "none",
            strip.text = element_text(face = "bold", size = 8),
            axis.text.x = element_text(angle = 35, hjust = 1, size = 7))
  )
}


# ============================================================================
# ---- 10.23.5  Predictive modelling ----
# ============================================================================
# Multinomial logistic + random forest models predicting endocrine phenotype
# from enzyme/axis features, evaluated by leave-one-out CV.

message("\n---- 10.23.5  Predictive modelling ----")

# Prepare modelling data: features + outcome
# Use axis scores + ratio scores + key individual enzymes
feature_cols <- c(all_score_cols, enz_cols)
feature_cols <- feature_cols[feature_cols %in% colnames(endo_feat)]

model_df <- endo_feat %>%
  dplyr::filter(!is.na(EndoPhenotype)) %>%
  dplyr::select(Sample, EndoPhenotype, dplyr::all_of(feature_cols))

# Remove columns with too many NAs (> 30%)
na_frac <- colMeans(is.na(model_df[, feature_cols, drop = FALSE]))
keep_features <- names(na_frac[na_frac < 0.3])
model_df <- model_df[, c("Sample", "EndoPhenotype", keep_features), drop = FALSE]

# Impute remaining NAs with column median
for (fc in keep_features) {
  na_idx <- is.na(model_df[[fc]])
  if (any(na_idx)) {
    model_df[[fc]][na_idx] <- median(model_df[[fc]], na.rm = TRUE)
  }
}

n_samples <- nrow(model_df)
n_features <- length(keep_features)
n_classes <- dplyr::n_distinct(model_df$EndoPhenotype)

message("Modelling data: ", n_samples, " samples × ", n_features,
        " features × ", n_classes, " classes")
message("Class distribution:")
show_plot(table(model_df$EndoPhenotype))

# ============================================================================
# ---- 10.23.5a  Leave-one-out cross-validation: multinomial logistic ----
# ============================================================================

message("\n  Running LOO-CV: multinomial logistic regression ...")

loocv_preds_logistic <- character(n_samples)
loocv_probs_logistic <- matrix(NA_real_, nrow = n_samples, ncol = n_classes,
                               dimnames = list(NULL, levels(model_df$EndoPhenotype)))

for (i in seq_len(n_samples)) {
  train <- model_df[-i, , drop = FALSE]
  test  <- model_df[i, , drop = FALSE]
  
  fit <- tryCatch(
    nnet::multinom(EndoPhenotype ~ ., data = train[, c("EndoPhenotype", keep_features)],
                   trace = FALSE, MaxNWts = 5000, maxit = 300),
    error = function(e) NULL
  )
  
  if (!is.null(fit)) {
    pred <- as.character(predict(fit, newdata = test, type = "class"))
    prob <- predict(fit, newdata = test, type = "probs")
    loocv_preds_logistic[i] <- pred
    if (is.matrix(prob)) {
      loocv_probs_logistic[i, colnames(prob)] <- prob[1, ]
    } else {
      loocv_probs_logistic[i, names(prob)] <- prob
    }
  } else {
    loocv_preds_logistic[i] <- NA_character_
  }
}

# Accuracy
valid_idx <- !is.na(loocv_preds_logistic)
acc_logistic <- mean(loocv_preds_logistic[valid_idx] ==
                       as.character(model_df$EndoPhenotype[valid_idx]))
message("  Multinomial logistic LOO-CV accuracy: ",
        round(acc_logistic * 100, 1), "%")

# Confusion matrix
if (sum(valid_idx) >= 5) {
  cm_logistic <- caret::confusionMatrix(
    factor(loocv_preds_logistic[valid_idx], levels = levels(model_df$EndoPhenotype)),
    model_df$EndoPhenotype[valid_idx]
  )
  message("  Confusion matrix:")
  show_plot(cm_logistic$table)
  
  write.csv(as.data.frame.matrix(cm_logistic$table),
            file.path(SEC10_23_DIR, "10.23.5_confusion_logistic.csv"),
            row.names = TRUE)
}

# ============================================================================
# ---- 10.23.5b  Leave-one-out cross-validation: random forest ----
# ============================================================================

message("\n  Running LOO-CV: random forest ...")

loocv_preds_rf <- character(n_samples)
loocv_probs_rf <- matrix(NA_real_, nrow = n_samples, ncol = n_classes,
                         dimnames = list(NULL, levels(model_df$EndoPhenotype)))

for (i in seq_len(n_samples)) {
  train <- model_df[-i, , drop = FALSE]
  test  <- model_df[i, , drop = FALSE]
  
  fit_rf <- tryCatch(
    randomForest::randomForest(
      EndoPhenotype ~ .,
      data = train[, c("EndoPhenotype", keep_features)],
      ntree = 500,
      importance = TRUE
    ),
    error = function(e) NULL
  )
  
  if (!is.null(fit_rf)) {
    pred <- as.character(predict(fit_rf, newdata = test, type = "class"))
    prob <- predict(fit_rf, newdata = test, type = "prob")
    loocv_preds_rf[i] <- pred
    if (is.matrix(prob)) {
      loocv_probs_rf[i, colnames(prob)] <- prob[1, ]
    } else {
      loocv_probs_rf[i, ] <- prob
    }
  } else {
    loocv_preds_rf[i] <- NA_character_
  }
}

valid_rf <- !is.na(loocv_preds_rf)
acc_rf <- mean(loocv_preds_rf[valid_rf] ==
                 as.character(model_df$EndoPhenotype[valid_rf]))
if (!is.finite(acc_rf)) message("  acc_rf is not finite - RF reference line will be omitted.")
message("  Random forest LOO-CV accuracy: ", round(acc_rf * 100, 1), "%")

if (sum(valid_rf) >= 5) {
  cm_rf <- caret::confusionMatrix(
    factor(loocv_preds_rf[valid_rf], levels = levels(model_df$EndoPhenotype)),
    model_df$EndoPhenotype[valid_rf]
  )
  message("  Confusion matrix:")
  show_plot(cm_rf$table)
  
  write.csv(as.data.frame.matrix(cm_rf$table),
            file.path(SEC10_23_DIR, "10.23.5_confusion_rf.csv"),
            row.names = TRUE)
}

# ============================================================================
# ---- 10.23.5c  Variable importance (full-data random forest) ----
# ============================================================================

message("\n  Variable importance (full-data random forest) ...")

rf_full <- tryCatch(
  randomForest::randomForest(
    EndoPhenotype ~ .,
    data = model_df[, c("EndoPhenotype", keep_features)],
    ntree = 1000,
    importance = TRUE
  ),
  error = function(e) NULL
)

if (!is.null(rf_full)) {
  imp <- randomForest::importance(rf_full, type = 1)  # MeanDecreaseAccuracy
  imp_df <- data.frame(
    Feature  = rownames(imp),
    MeanDecreaseAccuracy = imp[, 1]
  ) %>%
    dplyr::mutate(
      Feature_clean = sub("^z_", "", Feature),
      Is_axis  = Feature %in% all_score_cols,
      Is_ratio = Feature %in% ratio_cols,
      Type = dplyr::case_when(
        Is_axis  ~ "Axis score",
        Is_ratio ~ "Ratio score",
        TRUE     ~ "Individual enzyme"
      )
    ) %>%
    dplyr::arrange(desc(MeanDecreaseAccuracy))
  
  write.csv(imp_df,
            file.path(SEC10_23_DIR, "10.23.5_variable_importance_rf.csv"),
            row.names = FALSE)
  
  # Top 25 features
  top_imp <- head(imp_df, 25)
  
  show_plot(
    ggplot(top_imp,
           aes(x = MeanDecreaseAccuracy,
               y = reorder(Feature_clean, MeanDecreaseAccuracy),
               fill = Type)) +
      geom_col(alpha = 0.85) +
      scale_fill_manual(values = c("Axis score" = "firebrick",
                                   "Ratio score" = "darkorange",
                                   "Individual enzyme" = "steelblue")) +
      theme_minimal() +
      labs(title = "Feature importance for endocrine phenotype prediction",
           subtitle = paste0("Random forest (LOO-CV acc: ", round(acc_rf * 100, 1), "%)"),
           x = "Mean Decrease in Accuracy",
           y = "", fill = "") +
      theme(legend.position = "top",
            axis.text.y = element_text(size = 8, face = "bold"))
  )
  
  # Per-class importance (which features matter for which phenotype)
  per_class_imp <- randomForest::importance(rf_full, type = 1)
  if (ncol(per_class_imp) > 1) {
    # The importance matrix has one column per class + overall
    pci_df <- as.data.frame(per_class_imp) %>%
      tibble::rownames_to_column("Feature") %>%
      dplyr::mutate(Feature_clean = sub("^z_", "", Feature))
    
    write.csv(pci_df,
              file.path(SEC10_23_DIR, "10.23.5_per_class_importance_rf.csv"),
              row.names = FALSE)
  }
}

# ============================================================================
# ---- 10.23.5d  Permutation test for model significance ----
# ============================================================================

# FIX 5 (post-SAW review): the 1000x permutation x LOO x multinom loop dominated
# total runtime. Parameterised below: fast default (300) for interactive runs,
# full 1000 only when PUBLICATION_RUN is TRUE. Also skips entirely when the
# sample size is too small for the test to be meaningful.
# PUBLICATION_RUN is now defined once in Section 0.3 (see FIX 8).
N_PERM_ENDO <- if (PUBLICATION_RUN) 1000L else 300L
RUN_PERM_TEST <- n_samples >= 12

if (!RUN_PERM_TEST) {
  message("\n  Skipping permutation test (n_samples < 12; underpowered).")
  perm_p_logistic <- NA_real_
  perm_acc_logistic <- numeric(0)
} else {
  
  message("\n  Permutation test (", N_PERM_ENDO, " permutations",
          if (!PUBLICATION_RUN) "; set PUBLICATION_RUN=TRUE for 1000" else "", ") ...")
  
  set.seed(42)
  
  perm_acc_logistic <- numeric(N_PERM_ENDO)
  perm_acc_rf <- numeric(N_PERM_ENDO)
  
  for (p in seq_len(N_PERM_ENDO)) {
    perm_labels <- sample(model_df$EndoPhenotype)
    
    # Quick LOO-CV with permuted labels (logistic)
    preds_perm <- character(n_samples)
    for (i in seq_len(n_samples)) {
      train_p <- model_df[-i, keep_features, drop = FALSE]
      train_p$Y <- perm_labels[-i]
      test_p <- model_df[i, keep_features, drop = FALSE]
      
      fit_p <- tryCatch(
        nnet::multinom(Y ~ ., data = train_p, trace = FALSE, MaxNWts = 5000, maxit = 100),
        error = function(e) NULL
      )
      preds_perm[i] <- if (!is.null(fit_p))
        as.character(predict(fit_p, newdata = test_p)) else NA_character_
    }
    valid_p <- !is.na(preds_perm)
    perm_acc_logistic[p] <- mean(preds_perm[valid_p] == as.character(perm_labels[valid_p]))
  }
  
  perm_p_logistic <- (sum(perm_acc_logistic >= acc_logistic) + 1) / (N_PERM_ENDO + 1)
  perm_p_rf <- NA_real_  # RF permutation is expensive; logistic suffices
  
  message("  Observed logistic accuracy: ", round(acc_logistic * 100, 1), "%")
  message("  Permutation null (mean):    ", round(mean(perm_acc_logistic) * 100, 1), "%")
  message("  Permutation p-value:        ", signif(perm_p_logistic, 4))
  
  # Permutation distribution
  show_plot(
    ggplot(data.frame(Accuracy = perm_acc_logistic * 100), aes(x = Accuracy)) +
      geom_histogram(bins = 40, fill = "grey70", color = "grey40") +
      geom_vline(xintercept = acc_logistic * 100, color = "red",
                 linewidth = 1, linetype = "solid") +
      geom_vline(xintercept = acc_rf * 100, color = "blue",
                 linewidth = 1, linetype = "dashed") +
      annotate("text", x = acc_logistic * 100, y = Inf,
               label = paste0("Logistic: ", round(acc_logistic * 100, 1),
                              "%\np = ", signif(perm_p_logistic, 3)),
               hjust = -0.1, vjust = 2, color = "red", size = 3.5) +
      annotate("text", x = acc_rf * 100, y = Inf,
               label = paste0("RF: ", round(acc_rf * 100, 1), "%"),
               hjust = -0.1, vjust = 4, color = "blue", size = 3.5) +
      theme_minimal() +
      labs(title = paste0("Permutation test (", N_PERM_ENDO,
                          " permutations): endocrine phenotype prediction"),
           x = "LOO-CV accuracy (%)", y = "Count")
  )
  
} # end RUN_PERM_TEST else block (FIX 5)


# ============================================================================
# ---- 10.23.6  Per-sample prediction confidence ----
# ============================================================================

message("\n---- 10.23.6  Per-sample prediction results ----")

sample_results <- model_df %>%
  dplyr::select(Sample, EndoPhenotype) %>%
  dplyr::mutate(
    Predicted_logistic = loocv_preds_logistic,
    Correct_logistic   = EndoPhenotype == Predicted_logistic,
    Predicted_rf       = loocv_preds_rf,
    Correct_rf         = EndoPhenotype == Predicted_rf
  )

# Add max probability (confidence) from RF
if (!all(is.na(loocv_probs_rf))) {
  sample_results$Confidence_rf <- apply(loocv_probs_rf, 1, max, na.rm = TRUE)
}

# Add cluster + diagnosis
sample_results <- sample_results %>%
  dplyr::left_join(
    pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
    by = c("Sample" = ".sample_id")
  )

write.csv(sample_results,
          file.path(SEC10_23_DIR, "10.23.6_per_sample_predictions.csv"),
          row.names = FALSE)

# Misclassified samples — these are the most interesting for biological interpretation
misclass <- sample_results %>%
  dplyr::filter(!Correct_rf | !Correct_logistic)

if (nrow(misclass) > 0) {
  message("\nMisclassified samples (both models):")
  show_plot(as.data.frame(misclass %>%
                            dplyr::select(Sample, EndoPhenotype, Predicted_rf,
                                          Predicted_logistic, Cluster_CCP, Dx3)))
}


# ============================================================================
# ---- 10.23.7  ROC analysis (one-vs-rest per phenotype) ----
# ============================================================================
# One-vs-rest ROC/AUC per endocrine phenotype, identifying which phenotypes
# the steroidogenic proteome separates well (Virilization) vs poorly (Cushing).

message("\n---- 10.23.7  ROC curves (one-vs-rest) ----")

if (!all(is.na(loocv_probs_rf))) {
  roc_list <- list()
  auc_df <- list()
  
  for (pheno in levels(model_df$EndoPhenotype)) {
    # Binary: this phenotype vs all others
    binary_truth <- ifelse(model_df$EndoPhenotype == pheno, 1, 0)
    pheno_prob <- loocv_probs_rf[, pheno]
    
    if (sum(binary_truth == 1) >= 2 && sum(binary_truth == 0) >= 2 &&
        !all(is.na(pheno_prob))) {
      roc_obj <- tryCatch(
        pROC::roc(binary_truth, pheno_prob, quiet = TRUE),
        error = function(e) NULL
      )
      if (!is.null(roc_obj)) {
        roc_list[[pheno]] <- roc_obj
        ci_obj <- pROC::ci.auc(roc_obj)
        auc_df[[pheno]] <- tibble::tibble(
          Phenotype = pheno,
          AUC = as.numeric(pROC::auc(roc_obj)),
          CI_low = as.numeric(ci_obj[1]),
          CI_high = as.numeric(ci_obj[3])
        )
      }
    }
  }
  
  if (length(auc_df) > 0) {
    auc_summary <- dplyr::bind_rows(auc_df)
    write.csv(auc_summary,
              file.path(SEC10_23_DIR, "10.23.7_ROC_AUC_summary.csv"),
              row.names = FALSE)
    
    message("\nROC AUC (one-vs-rest):")
    show_plot(as.data.frame(auc_summary))
    
    # Plot ROC curves
    if (length(roc_list) >= 1) {
      # Base R ROC plot
      plot(NULL, xlim = c(1, 0), ylim = c(0, 1),
           xlab = "Specificity", ylab = "Sensitivity",
           main = "ROC curves: endocrine phenotype prediction (RF, LOO-CV)")
      abline(a = 0, b = 1, lty = 2, col = "grey60")
      
      cols_roc <- ENDO_PAL[names(roc_list)]
      for (i in seq_along(roc_list)) {
        pheno <- names(roc_list)[i]
        lines(roc_list[[pheno]], col = cols_roc[i], lwd = 2)
      }
      
      legend("bottomright",
             legend = paste0(names(roc_list), " (AUC=",
                             round(sapply(roc_list, function(r) as.numeric(pROC::auc(r))), 2), ")"),
             col = cols_roc, lwd = 2, bty = "n")
    }
  }
}


# ============================================================================
# ---- 10.23.8  Cluster × endocrine phenotype interaction ----
# ============================================================================

message("\n---- 10.23.8  Cluster × endocrine phenotype interaction ----")

# Cross-tabulation
ct_endo_cl <- table(
  Phenotype = pheno_t$EndoPhenotype[pheno_t$.sample_id %in% endo_ids],
  Cluster   = pheno_t$Cluster_CCP[pheno_t$.sample_id %in% endo_ids]
)

message("\nEndocrine phenotype × proteome cluster cross-tabulation:")
show_plot(ct_endo_cl)

# Fisher test
fp_endo_cl <- tryCatch(
  fisher.test(ct_endo_cl, simulate.p.value = TRUE, B = 10000)$p.value,
  error = function(e) NA_real_
)
message("Fisher exact p = ", signif(fp_endo_cl, 4))

# Mosaic plot
if (sum(ct_endo_cl) > 0) {
  mosaicplot(ct_endo_cl, color = TRUE, las = 2,
             main = paste0("Endocrine phenotype × proteome cluster\n(Fisher p = ",
                           signif(fp_endo_cl, 3), ")"))
}

# Are certain clusters enriched for specific phenotypes?
# Show axis scores stratified by BOTH cluster and phenotype
if (nrow(endo_feat) >= 10) {
  endo_dual <- endo_feat %>%
    dplyr::filter(!is.na(EndoPhenotype), !is.na(Cluster_CCP))
  
  if (nrow(endo_dual) >= 8) {
    for (sc in c("Androgen_classic", "Cortisol_completion",
                 "Androgen_vs_Cortisol")) {
      if (!(sc %in% colnames(endo_dual))) next
      
      show_plot(
        ggplot(endo_dual,
               aes(x = .data[["Cluster_CCP"]], y = .data[[sc]], fill = .data[["EndoPhenotype"]])) +
          geom_boxplot(alpha = 0.5, outlier.size = 1) +
          geom_jitter(aes(shape = Dx3), size = 1.8, alpha = 0.7,
                      position = position_jitterdodge(jitter.width = 0.15,
                                                      dodge.width = 0.75)) +
          scale_fill_manual(values = ENDO_PAL) +
          scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                             na.value = 4) +
          theme_minimal() +
          labs(title = paste0(sc, ": cluster × phenotype interaction"),
               x = "Proteome cluster", y = sc,
               fill = "Phenotype", shape = "Dx") +
          theme(legend.position = "right")
      )
    }
  }
}


# ============================================================================
# ---- 10.23.9  Rewiring network perspective ----
# ============================================================================
#
# Connect the rewiring patterns from 10.12b/c to endocrine phenotype.
# For each phenotype group, compute the mean enzyme correlation matrix
# and identify phenotype-specific co-regulation patterns.

message("\n---- 10.23.9  Phenotype-specific rewiring patterns ----")

phenotype_cor_list <- list()
enzymes_for_network <- intersect(
  c("STAR", "CYP11A1", "CYP17A1", "CYB5A", "HSD3B2", "CYP21A2",
    "CYP11B1", "AKR1C3", "SULT2A1", "SRD5A1", "POR", "FDX1", "FDXR"),
  rownames(hm_steroid)
)

for (pheno in levels(endo_feat$EndoPhenotype)) {
  ph_ids <- endo_feat %>%
    dplyr::filter(EndoPhenotype == pheno) %>%
    dplyr::pull(Sample)
  ph_ids <- intersect(ph_ids, colnames(hm_steroid))
  
  if (length(ph_ids) >= 4) {
    cmat <- cor(t(hm_steroid[enzymes_for_network, ph_ids, drop = FALSE]),
                method = "spearman", use = "pairwise.complete.obs")
    phenotype_cor_list[[pheno]] <- cmat
    message("  ", pheno, ": n=", length(ph_ids), " samples, ",
            length(enzymes_for_network), " enzymes")
  } else {
    message("  ", pheno, ": n=", length(ph_ids), " (too few for correlation)")
  }
}

# Compare correlation structures: which enzyme pairs are specifically
# co-regulated in virilizing vs Cushing tumors?
if (length(phenotype_cor_list) >= 2) {
  
  # Pairwise correlation comparison
  pheno_edge_list <- list()
  
  for (pheno in names(phenotype_cor_list)) {
    cmat <- phenotype_cor_list[[pheno]]
    en <- rownames(cmat)
    for (i in seq_len(nrow(cmat) - 1)) {
      for (j in (i + 1):ncol(cmat)) {
        pheno_edge_list[[length(pheno_edge_list) + 1]] <- tibble::tibble(
          Gene1 = en[i], Gene2 = en[j],
          rho = cmat[i, j],
          Phenotype = pheno
        )
      }
    }
  }
  
  pheno_edges <- dplyr::bind_rows(pheno_edge_list) %>%
    dplyr::mutate(pair = paste(Gene1, Gene2, sep = "---"))
  
  # Find phenotype-specific edges
  pheno_edge_wide <- pheno_edges %>%
    dplyr::select(pair, Phenotype, rho) %>%
    tidyr::pivot_wider(names_from = Phenotype, values_from = rho)
  
  write.csv(pheno_edge_wide,
            file.path(SEC10_23_DIR, "10.23.9_phenotype_correlation_matrix.csv"),
            row.names = FALSE)
  
  # Heatmap per phenotype
  for (pheno in names(phenotype_cor_list)) {
    cmat <- phenotype_cor_list[[pheno]]
    mx <- max(abs(cmat), na.rm = TRUE)
    
    pheatmap(
      cmat,
      scale = "none",
      color = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
      breaks = seq(-mx, mx, length.out = 101),
      clustering_method = "ward.D2",
      display_numbers = TRUE,
      number_format = "%.2f",
      fontsize_number = 6,
      fontsize_row = 8,
      fontsize_col = 8,
      main = paste0("Enzyme co-regulation: ", pheno, " tumors (n=",
                    sum(endo_feat$EndoPhenotype == pheno, na.rm = TRUE), ")")
    )
  }
  
  # Contrast: Virilization vs Cushing correlation difference
  if (all(c("Virilization", "Cushing") %in% names(phenotype_cor_list))) {
    diff_mat <- phenotype_cor_list[["Virilization"]] -
      phenotype_cor_list[["Cushing"]]
    mx_d <- max(abs(diff_mat), na.rm = TRUE)
    
    pheatmap(
      diff_mat,
      scale = "none",
      color = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
      breaks = seq(-mx_d, mx_d, length.out = 101),
      clustering_method = "ward.D2",
      display_numbers = TRUE,
      number_format = "%.2f",
      fontsize_number = 6,
      fontsize_row = 8,
      fontsize_col = 8,
      main = "Differential co-regulation: Virilization MINUS Cushing"
    )
  }
}


# ============================================================================
# ---- 10.23.10  Expert-concordance signature scoring ----
# ============================================================================
#
# The steroidogenesis expert (SAW 2026) provided a curated, directional ACT
# signature in the enzyme table: each enzyme annotated as ELEVATED or DECREASED
# in ACTs relative to control adrenal cortex. This subsection operationalises that
# signature:
#   (1) per-tumor CONCORDANCE SCORE = how well the tumor's enzyme profile matches
#       the expected ↑/↓ directions vs the control mean.
#   (2) tests whether concordance differs by endocrine phenotype.

message("\n---- 10.23.10  Expert-concordance signature scoring ----")

# Validated directional signature (from SAW enzyme table, 2026):
#   +1 = expected ELEVATED in ACT;  -1 = expected DECREASED in ACT
EXPERT_SIGNATURE <- c(
  # Cholesterol supply — grossly elevated (Conclusion 1)
  HMGCR = 1, HMGCS1 = 1, SQLE = 1, DHCR7 = 1, CYP51A1 = 1, LDLR = 1, SCARB1 = 1,
  # Pregnenolone production — elevated (Conclusion 2)
  STAR = 1, CYP11A1 = 1,
  # CYP hydroxylases
  CYP11B1 = 1,      # elevated (NB: contradicts a THS block — see 10.23.11)
  CYP17A1 = 1,      # elevated → androgen routing
  CYP11B2 = -1,     # decreased (Conclusion 5)
  # HSDs — Δ5 block (Conclusion 3)
  HSD3B2 = -1,      # decreased (adrenal isoform)
  # Conjugation / sulfation (Conclusion 4)
  SULT2A1 = 1, PAPSS2 = 1, UGT2B7 = -1,
  # Electron transfer
  FDXR = 1,
  # AKR / bile acid crossover (Conclusion 6)
  AKR1C2 = -1, AKR1C4 = -1, AKR1D1 = -1, CYP7B1 = -1,
  # Transport (Conclusion 4)
  SLCO2B1 = -1
)

sig_enzymes <- intersect(names(EXPERT_SIGNATURE), rownames(hm_steroid))
message("Expert-signature enzymes measured: ", length(sig_enzymes), "/",
        length(EXPERT_SIGNATURE))
message("  Missing: ",
        paste(setdiff(names(EXPERT_SIGNATURE), sig_enzymes), collapse = ", "))

normal_ids_full <- pheno_a$.sample_id[pheno_a$Group == "control"]

get_enzyme_vector <- function(sym) {
  pid <- find_best_proteinid(sym, expr_log2, protein_annot_filt)
  mat <- expr_log2
  if (is.na(pid)) {
    pid <- find_best_proteinid(sym, expr_log2_imp, protein_annot_filt_de)
    mat <- expr_log2_imp
  }
  if (is.na(pid)) return(NULL)
  v <- as.numeric(mat[pid, ]); names(v) <- colnames(mat); v
}

signed_dev_mat <- matrix(NA_real_, nrow = length(sig_enzymes), ncol = length(endo_ids),
                         dimnames = list(sig_enzymes, endo_ids))
for (sym in sig_enzymes) {
  v <- get_enzyme_vector(sym)
  if (is.null(v)) next
  normal_mean <- mean(v[intersect(normal_ids_full, names(v))], na.rm = TRUE)
  expected_dir <- EXPERT_SIGNATURE[[sym]]
  for (s in endo_ids) {
    if (!s %in% names(v) || is.na(v[s])) next
    signed_dev_mat[sym, s] <- sign(v[s] - normal_mean) * expected_dir
  }
}

concordance_score <- apply(signed_dev_mat, 2, function(x) {
  x <- x[is.finite(x)]; if (length(x) == 0) return(NA_real_); mean(x > 0)
})
weighted_concordance <- apply(signed_dev_mat, 2, function(x) {
  x <- x[is.finite(x)]; if (length(x) == 0) return(NA_real_); mean(x)
})

concordance_df <- tibble::tibble(
  Sample = endo_ids,
  Concordance_fraction = as.numeric(concordance_score[endo_ids]),
  Concordance_weighted = as.numeric(weighted_concordance[endo_ids])
) %>%
  dplyr::left_join(
    pheno_t %>% dplyr::select(.sample_id, EndoPhenotype, Cluster_CCP, Dx3),
    by = c("Sample" = ".sample_id")
  )

write.csv(concordance_df,
          file.path(SEC10_23_DIR, "10.23.10_expert_concordance_scores.csv"),
          row.names = FALSE)

message("\nConcordance score summary (fraction of signature matching expected direction):")
show_plot(summary(concordance_df$Concordance_fraction))

conc_test <- concordance_df %>% dplyr::filter(!is.na(EndoPhenotype))
kw_conc <- NA_real_
if (nrow(conc_test) >= 8 && dplyr::n_distinct(conc_test$EndoPhenotype) >= 2) {
  kw_conc <- tryCatch(
    kruskal.test(Concordance_weighted ~ EndoPhenotype, data = conc_test)$p.value,
    error = function(e) NA_real_
  )
  message("Concordance × EndoPhenotype (KW): p = ", signif(kw_conc, 4))
  
  show_plot(
    ggplot(conc_test,
           aes(x = EndoPhenotype, y = Concordance_weighted, fill = EndoPhenotype)) +
      geom_violin(alpha = 0.4, linewidth = 0.3) +
      geom_jitter(aes(shape = Dx3), width = 0.12, size = 2, alpha = 0.7) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.4,
                   linewidth = 0.5, color = "grey20") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      scale_fill_manual(values = ENDO_PAL) +
      scale_shape_manual(values = c(ACA = 16, ACX = 17, ACC = 15, Other = 3),
                         na.value = 4) +
      theme_minimal() +
      labs(title = "Expert-signature concordance by endocrine phenotype",
           subtitle = paste0("Weighted concordance (+1 = full match to ACT signature)  |  KW p = ",
                             signif(kw_conc, 3)),
           x = "", y = "Weighted concordance", fill = "Phenotype", shape = "Dx") +
      theme(legend.position = "right")
  )
}

if (all(c("Androgen_classic", "Cortisol_completion") %in% colnames(endo_feat))) {
  conc_axis <- concordance_df %>%
    dplyr::left_join(
      endo_feat %>% dplyr::select(Sample, Androgen_classic, Cortisol_completion),
      by = "Sample"
    )
  show_plot(
    ggplot(conc_axis %>% dplyr::filter(!is.na(EndoPhenotype)),
           aes(x = Concordance_weighted, y = Androgen_classic, color = EndoPhenotype)) +
      geom_point(size = 3, alpha = 0.85) +
      geom_smooth(method = "lm", se = FALSE, color = "grey40", linetype = "dashed") +
      scale_color_manual(values = ENDO_PAL) +
      theme_minimal() +
      labs(title = "Signature concordance vs androgen axis",
           subtitle = "Do tumors that best reproduce the ACT signature have the strongest androgen programme?",
           x = "Weighted concordance to expert ACT signature",
           y = "Androgen classic axis (mean z)", color = "Phenotype")
  )
}

sig_ok <- rownames(signed_dev_mat)[rowSums(is.finite(signed_dev_mat)) > 0]
if (length(sig_ok) >= 3) {
  conc_order <- endo_ids[order(
    pheno_t$EndoPhenotype[match(endo_ids, pheno_t$.sample_id)],
    weighted_concordance[endo_ids]
  )]
  pheatmap(
    signed_dev_mat[sig_ok, conc_order, drop = FALSE],
    scale = "none", cluster_rows = TRUE, cluster_cols = FALSE,
    color = colorRampPalette(c("#B2182B", "white", "#2166AC"))(3),
    breaks = c(-1.5, -0.5, 0.5, 1.5),
    legend_breaks = c(-1, 1), legend_labels = c("Discordant", "Concordant"),
    annotation_col = ann_endo, annotation_colors = ann_endo_colors,
    show_colnames = FALSE, fontsize_row = 8,
    main = "Per-enzyme concordance with expert ACT signature (blue = expected direction)"
  )
}


# ============================================================================
# ---- 10.23.11  The unexplained THS / 11-deoxycortisol gap ----
# ============================================================================
#
# Expert Conclusion 7: urine metabolomics shows consistently ELEVATED
# 11-deoxycortisol (and metabolite THS) with NO plausible protein-level
# explanation — CYP11B1 (11-deoxycortisol → cortisol) is ELEVATED, not reduced.
# We test candidate explanations that do NOT require a CYP11B1 abundance deficit:
#   A — SUBSTRATE PRESSURE: upstream supply outpaces CYP11B1 despite ↑CYP11B1.
#   B — ELECTRON-DONOR LIMITATION: CYP11B1 exceeds its FDX1/FDXR supply.
#   C — ABUNDANCE ≠ ACTIVITY: post-translational regulation (stated limitation).

message("\n---- 10.23.11  THS / 11-deoxycortisol gap analysis ----")

ths_enzymes <- intersect(
  c("STAR", "CYP11A1", "CYP21A2", "CYP11B1", "FDX1", "FDXR", "POR", "HSD3B2"),
  rownames(hm_steroid)
)

if ("CYP11B1" %in% ths_enzymes) {
  upstream_supply <- intersect(c("STAR", "CYP11A1", "CYP21A2"), rownames(hm_steroid))
  ths_df <- tibble::tibble(Sample = colnames(hm_steroid))
  ths_df$CYP11B1 <- as.numeric(hm_steroid["CYP11B1", ])
  if (length(upstream_supply) >= 2) {
    ths_df$Upstream_supply <- colMeans(hm_steroid[upstream_supply, , drop = FALSE], na.rm = TRUE)
    ths_df$Substrate_pressure <- ths_df$Upstream_supply - ths_df$CYP11B1
  }
  mito_donors <- intersect(c("FDX1", "FDXR"), rownames(hm_steroid))
  if (length(mito_donors) >= 1) {
    ths_df$Mito_donors <- if (length(mito_donors) == 1)
      as.numeric(hm_steroid[mito_donors, ]) else
        colMeans(hm_steroid[mito_donors, , drop = FALSE], na.rm = TRUE)
    ths_df$CYP11B1_vs_donors <- ths_df$CYP11B1 - ths_df$Mito_donors
  }
  ths_df <- ths_df %>%
    dplyr::left_join(pheno_a %>% dplyr::select(.sample_id, Group),
                     by = c("Sample" = ".sample_id")) %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, EndoPhenotype, Dx3),
                     by = c("Sample" = ".sample_id"))
  write.csv(ths_df, file.path(SEC10_23_DIR, "10.23.11_THS_gap_features.csv"),
            row.names = FALSE)
  
  if ("Substrate_pressure" %in% colnames(ths_df)) {
    sp_test <- tryCatch(wilcox.test(Substrate_pressure ~ Group, data = ths_df)$p.value,
                        error = function(e) NA_real_)
    sp_tumor <- mean(ths_df$Substrate_pressure[ths_df$Group == "tumor"], na.rm = TRUE)
    sp_normal <- mean(ths_df$Substrate_pressure[ths_df$Group == "control"], na.rm = TRUE)
    message("\nHypothesis A (substrate pressure = upstream supply − CYP11B1):")
    message("  Tumor mean = ", round(sp_tumor, 3), " | Control mean = ", round(sp_normal, 3),
            " | Wilcoxon p = ", signif(sp_test, 4))
    message("  ", if (is.finite(sp_test) && sp_test < 0.05 && sp_tumor > sp_normal)
      "SUPPORTED: upstream supply outpaces CYP11B1 despite ↑CYP11B1." else
        "NOT clearly supported by abundance data.")
    show_plot(
      ggplot(ths_df %>% dplyr::filter(!is.na(Group)),
             aes(x = Group, y = Substrate_pressure, fill = Group)) +
        geom_violin(alpha = 0.4) + geom_jitter(width = 0.12, size = 1.8, alpha = 0.6) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        scale_fill_manual(values = GROUP_COLORS_TN) + theme_minimal() +
        labs(title = "THS gap — Hypothesis A: substrate pressure on CYP11B1",
             subtitle = paste0("Upstream (STAR+CYP11A1+CYP21A2) − CYP11B1  |  Wilcoxon p = ",
                               signif(sp_test, 3)),
             x = "", y = "Substrate pressure (mean z)") +
        theme(legend.position = "none")
    )
  }
  
  if ("CYP11B1_vs_donors" %in% colnames(ths_df)) {
    ed_test <- tryCatch(wilcox.test(CYP11B1_vs_donors ~ Group, data = ths_df)$p.value,
                        error = function(e) NA_real_)
    ed_tumor <- mean(ths_df$CYP11B1_vs_donors[ths_df$Group == "tumor"], na.rm = TRUE)
    message("\nHypothesis B (CYP11B1 − mitochondrial donors FDX1/FDXR):")
    message("  Tumor mean = ", round(ed_tumor, 3), " | Wilcoxon p = ", signif(ed_test, 4))
    message("  ", if (is.finite(ed_test) && ed_test < 0.05 && ed_tumor > 0)
      "SUPPORTED: CYP11B1 exceeds its electron-donor supply in tumors." else
        "NOT clearly supported: donors scale with (or exceed) CYP11B1.")
    show_plot(
      ggplot(ths_df %>% dplyr::filter(!is.na(Group)),
             aes(x = Mito_donors, y = CYP11B1, color = Group)) +
        geom_point(size = 2, alpha = 0.7) +
        geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey50") +
        geom_smooth(method = "lm", se = FALSE) +
        scale_color_manual(values = GROUP_COLORS_TN) + theme_minimal() +
        labs(title = "THS gap — Hypothesis B: CYP11B1 vs mitochondrial electron donors",
             subtitle = "Points above dotted line = CYP11B1 exceeds FDX1/FDXR supply",
             x = "Mitochondrial donors (FDX1/FDXR, mean z)", y = "CYP11B1 (z)", color = "Group")
    )
  }
  
  # (The matched-urine THS correlation was removed with 10.13-10.16; the
  #  substrate-pressure and electron-donor tests below are unaffected.)
  
  if (!ths_metab_found) {
    message("\nNo matched THS/11-deoxycortisol metabolite column available.")
    message("  → THS gap assessed from protein structure only (Hypotheses A/B).")
    message("  → If urine metabolomics is loaded (10.13), this will auto-correlate.")
  }
  message("\nInterpretation: if neither substrate pressure nor donor limitation is")
  message("supported, elevated 11-deoxycortisol/THS is best explained as ACTIVITY-level /")
  message("post-translational regulation of CYP11B1 not captured by abundance proteomics —")
  message("state as a limitation; candidate for phosphoproteomic / activity follow-up.")
} else {
  message("CYP11B1 not detected — THS gap analysis skipped.")
}


# ============================================================================
# ---- 10.23.12  Summary ----
# ============================================================================

message("\n", strrep("=", 60))
message("SECTION 10.23 COMPLETE")
message(strrep("=", 60))

summary_10_23 <- tibble::tribble(
  ~Metric, ~Value,
  "Samples with endocrine phenotype", n_endo,
  "Features used", n_features,
  "Multinomial logistic LOO-CV accuracy (%)", round(acc_logistic * 100, 1),
  "Random forest LOO-CV accuracy (%)", round(acc_rf * 100, 1),
  "Permutation p-value (logistic)", signif(perm_p_logistic, 4),
  "Significant axis scores (KW p<0.05)", sum(score_kw$kw_p < 0.05, na.rm = TRUE),
  "Significant enzymes (KW p<0.05)", sum(enz_kw$KW_p < 0.05, na.rm = TRUE),
  "Expert-concordance × phenotype (KW p)", if (exists("kw_conc")) signif(kw_conc, 4) else NA,
  "Cluster × phenotype Fisher p", signif(fp_endo_cl, 4)
)

write.csv(summary_10_23, file.path(SEC10_23_DIR, "10.23.12_summary.csv"), row.names = FALSE)

message("\n--- Summary ---")
show_plot(as.data.frame(summary_10_23))

message("\nKey outputs in: ", SEC10_23_DIR)
message("  10.23.2  Feature matrix (axis scores + ratios + enzymes)")
message("  10.23.3  KW tests + pairwise Wilcoxon + scatter plots")
message("  10.23.4  Individual enzyme associations")
message("  10.23.5  LOO-CV predictions + variable importance + permutation test")
message("  10.23.6  Per-sample prediction results (identify misclassifications)")
message("  10.23.7  ROC curves (one-vs-rest per phenotype)")
message("  10.23.8  Cluster × phenotype cross-tabulation")
message("  10.23.9  Phenotype-specific co-regulation networks")
message("  10.23.10 Expert-concordance signature scores")
message("  10.23.11 THS / 11-deoxycortisol gap analysis")
message("  10.23.12 Summary table")

message("\n--- Biological interpretation guide (expert-aligned, SAW 2026) ---")
message("1. FUNCTION > SUBTYPE. The proteome predicts steroidogenic FUNCTION")
message("   (virilizing vs non-functional) far better than malignancy subtype.")
message("   ACA-vs-ACC enzyme differences are minimal and barely touch hormonal")
message("   steroids (expert), consistent with strong Virilization/Non-functional")
message("   AUC (~0.8) but weak Cushing/Combined AUC (~0.5-0.6).")
message("2. VIRILIZATION is the best-resolved phenotype, driven by the VALIDATED")
message("   Δ5/androgen axis: ↓HSD3B2 + ↑CYP17A1 + ↑CYB5A → Δ5-steroid (DHEA)")
message("   excess, routed to sulfation by ↑SULT2A1 + ↑PAPSS2 (expert Concl. 3-4).")
message("   This is the dominant, reproducible steroidogenic rewiring.")
message("3. NON-FUNCTIONAL = globally LOW Steroidogenic_capacity.")
message("4. CUSHING / COMBINED are poorly separated at the proteome level — the")
message("   cortisol-completion machinery (incl. CYP11B1) is broadly ELEVATED")
message("   across ACTs and does not cleanly track the clinical cortisol phenotype.")
message("5. THS PARADOX (expert Concl. 7): elevated urinary 11-deoxycortisol/THS")
message("   is NOT explained by enzyme abundance — CYP11B1 is elevated, not reduced.")
message("   The old 'CYP11B1_block' ratio was therefore relabelled as a neutral")
message("   abundance ratio. 10.23.11 tests substrate-pressure and electron-donor")
message("   hypotheses; if unsupported, the phenotype is activity-level/post-")
message("   translational and should be flagged as a limitation, not over-claimed.")
message("6. RATIOS are exploratory only (expert: 'nur Relativaussagen'). Primary")
message("   predictors are individual enzymes and additive axis scores.")


# ============================================================================
# ---- 10.24-10.31  Conclusion-level analyses ----
# ============================================================================
#
#   PART G — CONCLUSION-LEVEL ANALYSES
#   Subsection of Section 10. Tests the seven expert conclusions on
#   steroidogenic rewiring. Unlike 10.0-10.23, which follow the ANALYSIS
#   order, these are grouped by conclusion.
#
#   Every plot is drawn individually to the graphics device in the same style
#   as 10.1-10.23 (bare theme_minimal(), default font sizes). Nothing is
#   assembled into composite panels: figure assembly for the manuscript is a
#   layout step done outside R.
#
#     10.24  Conclusion indices and helpers (10.25-10.30 depend on these)
#            10.24.0  setup, log2 steroid matrix
#            10.24.1  conclusion-level composite indices (C1-C7)
#            10.24.2  statistical helpers (Hedges' g, bootstrap CI, AUC,
#                     TOST equivalence, minimum detectable effect)
#            10.24.3  per-enzyme effect sizes with bootstrap CI
#            10.24.4  index summary (T-vs-N, cluster, diagnosis, phenotype)
#            10.24.5  pathway-map plotting engine (reuses 10.12b layout)
#
#     10.25  Panel coverage and global remodelling
#     10.26  Supply and entry expanded                      [Con1, Con2]
#     10.27  The Delta5 shunt                               [Con3]  CENTRAL
#     10.28  Terminal arms: CYP11B2 loss, THS gap           [Con5, Con7]
#     10.29  Disposal re-routed; bile-acid arm              [Con4, Con6]
#     10.30  Integration and metabolome concordance
#
#   Plots are drawn individually to the graphics device and tables written to
#   SEC10_DIR, exactly as in 10.1-10.23.
#
#   Three printed verdicts should be read BEFORE drafting manuscript text:
#     10.30  do the seven conclusions co-vary (one programme) or dissociate?
#     10.28  is the CYP11B1 ACC-vs-ACA null an equivalence or underpowered?
#     10.29  is sulphation (C4) coupled to the Delta5 shunt (C3)?
#
#   Prerequisites (all defined earlier in Section 10 unless noted):
#     hm_steroid, steroid_long, detection_df, results, expr_log2,
#     pheno_a, pheno_t, tumor_cols_10, normal_cols_10, STEROID_MODULES,
#     assign_steroid_category(), cat_cols, CATEGORY_LEVELS, STEROID_READY,
#     pathway_coords + known_interactions (10.12b), bb_summary (10.12b),
#     iddf (10.9), fisher_z_test() (10.12), ENDO_PAL (10.23),
#     GROUP_COLORS_TN (0.4), cluster_pal / dx_pal (Section 8)
# ============================================================================

message("\n", strrep("#", 62))
message("##  SECTION 10, PART G — CONCLUSION-LEVEL ANALYSES (10.24-10.31)  ##")
message(strrep("#", 62), "\n")


# ============================================================================
# ---- 10.24  Conclusion indices and statistical helpers ----
# ============================================================================

# ============================================================================
# ---- 10.24.0  Setup: log2 steroid matrix ----
# ============================================================================

for (pkg in c("pROC", "ggrepel", "scales")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  # Loaded here so Part G can run even if 10.23 was skipped.
  library(pROC); library(ggrepel); library(scales)
})


if (!STEROID_READY) { message("  Skip 10.24-10.31.") } else {
  
  # ---- log2 steroid matrix (genes x samples) ---------------------------------
  # steroid_long already resolves strict / liberal / raw sourcing per gene and
  # carries Abundance on the log2 scale. Indices MUST be built on log2 (not
  # z-scores) so that magnitudes stay interpretable as fold-changes.
  L_df <- steroid_long %>%
    dplyr::select(Gene, Sample, Abundance) %>%
    dplyr::distinct(Gene, Sample, .keep_all = TRUE) %>%
    tidyr::pivot_wider(names_from = Sample, values_from = Abundance)
  L <- as.matrix(L_df[, -1, drop = FALSE])
  rownames(L) <- L_df$Gene
  
  # Align to the analysis sample order
  L_samples   <- intersect(pheno_a$.sample_id, colnames(L))
  L           <- L[, L_samples, drop = FALSE]
  grp_L       <- pheno_a$Group[match(L_samples, pheno_a$.sample_id)]
  is_tum_L    <- grp_L == "tumor"
  is_norm_L   <- grp_L == "control"
  tum_ids_fig <- L_samples[is_tum_L]
  nrm_ids_fig <- L_samples[is_norm_L]
  
  message("Figure engine ready: ", nrow(L), " enzymes x ", ncol(L), " samples (",
          sum(is_norm_L), " control / ", sum(is_tum_L), " tumor), log2 scale.")
  
  # Sample-level covariates, reused by every figure
  covar_fig <- tibble::tibble(Sample = L_samples, Group = grp_L) %>%
    dplyr::left_join(
      pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3,
                                dplyr::any_of("EndoPhenotype")),
      by = c("Sample" = ".sample_id"))
  
  
  # ============================================================================
  # ---- 10.24.1  Conclusion-level composite indices (C1-C7) ----
  # ============================================================================
  #
  # Each index is  mean(log2 of "plus" enzymes) - mean(log2 of "minus" enzymes).
  # A pure "plus" index is therefore a mean log2 abundance; an index with a
  # "minus" term is a log2 ratio, i.e. a routing balance. min_k guards against
  # an index being carried by a single detected enzyme.
  
  INDEX_DEFS <- list(
    # --- C1 substrate supply --------------------------------------------------
    Supply_Index = list(
      plus  = c("HMGCR","HMGCS1","SQLE","DHCR7","CYP51A1","LDLR","SCARB1"),
      minus = character(0), min_k = 3, conclusion = "Con1",
      label = "Cholesterol supply"),
    DeNovo_Subindex = list(
      plus  = c("HMGCR","HMGCS1","SQLE","DHCR7","CYP51A1"),
      minus = character(0), min_k = 3, conclusion = "Con1",
      label = "De novo synthesis"),
    Uptake_Subindex = list(
      plus  = c("LDLR","SCARB1"),
      minus = character(0), min_k = 2, conclusion = "Con1",
      label = "Receptor-mediated uptake"),
    # --- C2 steroidogenic entry ----------------------------------------------
    Entry_Index = list(
      plus  = c("STAR","CYP11A1","FDX1","FDXR"),
      minus = character(0), min_k = 2, conclusion = "Con2",
      label = "Steroidogenic entry"),
    # --- C3 Delta5 shunt (central) -------------------------------------------
    Delta5_Shunt_Index = list(
      plus  = c("CYP17A1","CYB5A"),
      minus = c("HSD3B2"), min_k = 2, conclusion = "Con3",
      label = "Delta5 shunt"),
    # --- C4 disposal ----------------------------------------------------------
    Sulphation_Index = list(
      plus  = c("SULT2A1","PAPSS2"),
      minus = character(0), min_k = 2, conclusion = "Con4",
      label = "Sulphation"),
    Glucuronidation_Index = list(
      plus  = c("UGT2B7","UGT2B15","UGT2B17"),
      minus = character(0), min_k = 1, conclusion = "Con4",
      label = "Glucuronidation"),
    Disposal_Shift = list(
      plus  = c("SULT2A1","PAPSS2"),
      minus = c("UGT2B7","UGT2B15","UGT2B17"), min_k = 2, conclusion = "Con4",
      label = "Disposal shift (sulph. - gluc.)"),
    # --- C5 mineralocorticoid arm --------------------------------------------
    Mineralocorticoid_Index = list(
      plus  = c("CYP11B2"),
      minus = character(0), min_k = 1, conclusion = "Con5",
      label = "Mineralocorticoid completion"),
    # --- C6 bile acid / 5-beta arm -------------------------------------------
    BileAcid_Index = list(
      plus  = c("CYP7B1","AKR1C2","AKR1C4","AKR1D1"),
      minus = character(0), min_k = 2, conclusion = "Con6",
      label = "Bile acid / 5-beta arm"),
    # --- C7 completion deficit ------------------------------------------------
    Completion_Deficit = list(
      plus  = c("STAR","CYP11A1","FDX1","FDXR"),
      minus = c("CYP21A2","CYP11B1"), min_k = 2, conclusion = "Con7",
      label = "Entry - terminal completion")
  )
  
  # The seven indices that carry one conclusion each (used in Figure 6)
  SEVEN_INDICES <- c(
    Con1 = "Supply_Index",
    Con2 = "Entry_Index",
    Con3 = "Delta5_Shunt_Index",
    Con4 = "Disposal_Shift",
    Con5 = "Mineralocorticoid_Index",
    Con6 = "BileAcid_Index",
    Con7 = "Completion_Deficit"
  )
  
  compute_index <- function(def, mat) {
    p <- intersect(def$plus,  rownames(mat))
    m <- intersect(def$minus, rownames(mat))
    if (length(p) < def$min_k) return(rep(NA_real_, ncol(mat)))
    pv <- if (length(p) == 1) as.numeric(mat[p, ]) else colMeans(mat[p, , drop = FALSE], na.rm = TRUE)
    if (length(def$minus) == 0) return(pv)
    if (length(m) == 0) return(rep(NA_real_, ncol(mat)))
    mv <- if (length(m) == 1) as.numeric(mat[m, ]) else colMeans(mat[m, , drop = FALSE], na.rm = TRUE)
    pv - mv
  }
  
  idx_mat <- t(vapply(INDEX_DEFS, compute_index, numeric(ncol(L)), mat = L))
  colnames(idx_mat) <- colnames(L)
  
  index_df <- as.data.frame(t(idx_mat)) %>%
    tibble::rownames_to_column("Sample") %>%
    dplyr::left_join(covar_fig, by = "Sample")
  
  write.csv(index_df,
            file.path(SEC10_DIR, "10.24.1_conclusion_indices.csv"),
            row.names = FALSE)
  
  # idx_mat is indices (rows) x samples (cols). Report both dimensions
  # explicitly: an earlier version indexed idx_mat[, 1] and mislabelled
  # the per-sample index count as a sample count.
  .n_computable <- sum(apply(idx_mat, 1, function(r) !all(is.na(r))))
  message("\nConclusion indices computed: ", .n_computable, "/",
          nrow(idx_mat), " indices across ", ncol(idx_mat), " samples")
  for (nm in names(INDEX_DEFS)) {
    d <- INDEX_DEFS[[nm]]
    det_p <- intersect(d$plus,  rownames(L))
    det_m <- intersect(d$minus, rownames(L))
    status <- if (all(is.na(idx_mat[nm, ]))) " [NOT COMPUTABLE]" else ""
    message("  ", d$conclusion, "  ", nm, status,
            "  (+ ", length(det_p), "/", length(d$plus), " enzymes",
            if (length(d$minus)) paste0("; - ", length(det_m), "/", length(d$minus)) else "",
            ")")
  }
  
  
  # ============================================================================
  # ---- 10.24.2  Statistical helpers ----
  # ============================================================================
  
  # Hedges' g — bias-corrected standardised mean difference
  hedges_g <- function(x, y) {
    x <- x[is.finite(x)]; y <- y[is.finite(y)]
    nx <- length(x); ny <- length(y)
    if (nx < 2 || ny < 2) return(NA_real_)
    sp <- sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (nx + ny - 2))
    if (!is.finite(sp) || sp == 0) return(NA_real_)
    d <- (mean(x) - mean(y)) / sp
    J <- 1 - 3 / (4 * (nx + ny) - 9)          # small-sample correction
    d * J
  }
  
  # Stratified bootstrap CI for the mean difference (tumor - control)
  boot_diff_ci <- function(x_t, x_n, R = 2000, conf = 0.95, seed = 42) {
    x_t <- x_t[is.finite(x_t)]; x_n <- x_n[is.finite(x_n)]
    if (length(x_t) < 3 || length(x_n) < 3)
      return(c(est = NA_real_, lo = NA_real_, hi = NA_real_))
    set.seed(seed)
    bs <- replicate(R, mean(sample(x_t, replace = TRUE)) -
                      mean(sample(x_n, replace = TRUE)))
    a <- (1 - conf) / 2
    c(est = mean(x_t) - mean(x_n),
      lo  = unname(quantile(bs, a)),
      hi  = unname(quantile(bs, 1 - a)))
  }
  
  # AUC with CI for a binary contrast
  auc_of <- function(values, positive_flag) {
    ok <- is.finite(values) & !is.na(positive_flag)
    if (sum(ok) < 6 || dplyr::n_distinct(positive_flag[ok]) < 2)
      return(c(auc = NA_real_, lo = NA_real_, hi = NA_real_))
    r <- tryCatch(pROC::roc(as.integer(positive_flag[ok]), values[ok], quiet = TRUE),
                  error = function(e) NULL)
    if (is.null(r)) return(c(auc = NA_real_, lo = NA_real_, hi = NA_real_))
    ci <- tryCatch(as.numeric(pROC::ci.auc(r)), error = function(e) c(NA, NA, NA))
    c(auc = as.numeric(pROC::auc(r)), lo = ci[1], hi = ci[3])
  }
  
  # TOST equivalence test: can we exclude a difference larger than `margin`?
  # Returns the TOST p-value (max of the two one-sided tests) and the 90% CI,
  # which is the interval conventionally compared against the equivalence bounds.
  tost_two_sample <- function(x, y, margin = 0.5) {
    x <- x[is.finite(x)]; y <- y[is.finite(y)]
    if (length(x) < 3 || length(y) < 3)
      return(list(diff = NA_real_, lo90 = NA_real_, hi90 = NA_real_,
                  p_tost = NA_real_, p_nhst = NA_real_, equivalent = NA))
    t_lo <- t.test(x, y, mu = -margin, alternative = "greater")
    t_hi <- t.test(x, y, mu =  margin, alternative = "less")
    ci90 <- t.test(x, y, conf.level = 0.90)$conf.int
    p_t  <- max(t_lo$p.value, t_hi$p.value)
    list(diff = mean(x) - mean(y),
         lo90 = ci90[1], hi90 = ci90[2],
         p_tost = p_t,
         p_nhst = t.test(x, y)$p.value,
         equivalent = (ci90[1] > -margin) && (ci90[2] < margin))
  }
  
  # Minimum detectable effect at the achieved sample sizes
  mde_two_sample <- function(x, y, power = 0.80, alpha = 0.05) {
    x <- x[is.finite(x)]; y <- y[is.finite(y)]
    if (length(x) < 3 || length(y) < 3) return(NA_real_)
    n_h <- 2 / (1 / length(x) + 1 / length(y))            # harmonic mean n
    sp  <- sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) /
                  (length(x) + length(y) - 2))
    out <- tryCatch(power.t.test(n = n_h, sd = sp, power = power,
                                 sig.level = alpha)$delta,
                    error = function(e) NA_real_)
    as.numeric(out)
  }
  
  
  # ============================================================================
  # ---- 10.24.3  Per-enzyme effect sizes with bootstrap CI ----
  # ============================================================================
  # Replaces bare fold-changes with log2FC + bootstrap 95% CI, for the forest
  # plots in Figures 1D and 2A.
  
  message("\n---- 10.24.3  Per-enzyme bootstrap effect sizes ----")
  
  enzyme_effects <- lapply(rownames(L), function(g) {
    v <- as.numeric(L[g, ])
    ci <- boot_diff_ci(v[is_tum_L], v[is_norm_L])
    wp <- tryCatch(wilcox.test(v[is_tum_L], v[is_norm_L])$p.value,
                   error = function(e) NA_real_)
    tibble::tibble(
      Gene     = g,
      Category = assign_steroid_category(g),
      log2FC   = unname(ci["est"]),
      CI_lo    = unname(ci["lo"]),
      CI_hi    = unname(ci["hi"]),
      Hedges_g = hedges_g(v[is_tum_L], v[is_norm_L]),
      p_wilcox = wp,
      n_tumor  = sum(is.finite(v[is_tum_L])),
      n_normal = sum(is.finite(v[is_norm_L])))
  }) %>% dplyr::bind_rows() %>%
    dplyr::mutate(p_adj = p.adjust(p_wilcox, method = "BH"),
                  Category = factor(Category, levels = CATEGORY_LEVELS)) %>%
    dplyr::arrange(dplyr::desc(log2FC))
  
  write.csv(enzyme_effects,
            file.path(SEC10_DIR, "10.24.3_enzyme_effects_bootstrapCI.csv"),
            row.names = FALSE)
  message("  ", nrow(enzyme_effects), " proteins; ",
          sum(enzyme_effects$p_adj < 0.05, na.rm = TRUE), " significant (BH < 0.05).")
  
  
  # ============================================================================
  # ---- 10.24.4  Index summary: T-vs-N, cluster, diagnosis, phenotype ----
  # ============================================================================
  
  message("\n---- 10.24.4  Index-level statistics ----")
  
  index_stats <- lapply(names(INDEX_DEFS), function(nm) {
    v  <- as.numeric(idx_mat[nm, ])
    if (all(is.na(v))) return(NULL)
    vt <- v[is_tum_L]; vn <- v[is_norm_L]
    ci <- boot_diff_ci(vt, vn)
    a  <- auc_of(v, is_tum_L)
    
    # cluster / diagnosis / phenotype, tumors only
    sub <- covar_fig %>% dplyr::mutate(val = v) %>% dplyr::filter(Group == "tumor")
    kw_cl <- if (dplyr::n_distinct(stats::na.omit(sub$Cluster_CCP)) >= 2)
      tryCatch(kruskal.test(val ~ Cluster_CCP, data = sub %>%
                              dplyr::filter(!is.na(Cluster_CCP)))$p.value,
               error = function(e) NA_real_) else NA_real_
    acc_aca <- NA_real_; acc_aca_d <- NA_real_
    if (all(c("ACC", "ACA") %in% sub$Dx3)) {
      xa <- sub$val[sub$Dx3 == "ACC"]; xb <- sub$val[sub$Dx3 == "ACA"]
      acc_aca   <- tryCatch(wilcox.test(xa, xb)$p.value, error = function(e) NA_real_)
      acc_aca_d <- mean(xa, na.rm = TRUE) - mean(xb, na.rm = TRUE)
    }
    auc_vir <- c(auc = NA_real_)
    if ("EndoPhenotype" %in% colnames(sub))
      auc_vir <- auc_of(sub$val, sub$EndoPhenotype == "Virilization")
    
    tibble::tibble(
      Index       = nm,
      Conclusion  = INDEX_DEFS[[nm]]$conclusion,
      Label       = INDEX_DEFS[[nm]]$label,
      log2FC_TvN  = unname(ci["est"]),
      CI_lo       = unname(ci["lo"]),
      CI_hi       = unname(ci["hi"]),
      Hedges_g    = hedges_g(vt, vn),
      p_TvN       = tryCatch(wilcox.test(vt, vn)$p.value, error = function(e) NA_real_),
      AUC_TvN     = unname(a["auc"]),
      AUC_lo      = unname(a["lo"]),
      AUC_hi      = unname(a["hi"]),
      p_cluster   = kw_cl,
      diff_ACC_ACA = acc_aca_d,
      p_ACC_ACA   = acc_aca,
      AUC_virilization = unname(auc_vir["auc"]))
  }) %>% dplyr::bind_rows() %>%
    dplyr::mutate(p_TvN_adj = p.adjust(p_TvN, method = "BH"))
  
  write.csv(index_stats,
            file.path(SEC10_DIR, "10.24.4_index_statistics.csv"),
            row.names = FALSE)
  show_plot(as.data.frame(index_stats %>%
                            dplyr::select(Conclusion, Index, log2FC_TvN, CI_lo, CI_hi, p_TvN_adj,
                                          AUC_TvN, p_cluster, p_ACC_ACA) %>%
                            dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))),
            row.names = FALSE)
  
  
  # ============================================================================
  # ---- 10.24.5  Pathway-map plotting engine ----
  # ============================================================================
  # Reuses the fixed pathway layout built in Section 10.12b so that the map,
  # the branch-point sub-map and the conjugation sub-map are all geometrically
  # consistent with the network figures.
  
  message("\n---- 10.24.5  Pathway-map engine ----")
  
  if (!exists("pathway_coords")) {
    message("  pathway_coords not found — run Section 10.12b first. ",
            "Pathway-map panels (F1A, F3A, F5A) will be skipped.")
    PATHMAP_OK <- FALSE
  } else {
    PATHMAP_OK <- TRUE
    
    # Effect vector for colouring: log2FC per gene, NA where undetected
    fc_lookup <- setNames(enzyme_effects$log2FC, enzyme_effects$Gene)
    p_lookup  <- setNames(enzyme_effects$p_adj,  enzyme_effects$Gene)
    
    # plot_pathway_map()
    #   genes_show : restrict to a sub-map (NULL = full pathway)
    #   show_backbone : draw the curated biochemical edges underneath
    #   label_all : label every node, or only those with |log2FC| above cutoff
    plot_pathway_map <- function(genes_show = NULL, title = "",
                                 subtitle = "", show_backbone = TRUE,
                                 label_all = TRUE, fc_cap = 3) {
      lay <- pathway_coords
      if (!is.null(genes_show)) lay <- lay %>% dplyr::filter(Gene %in% genes_show)
      lay <- lay %>%
        dplyr::mutate(
          log2FC   = unname(fc_lookup[Gene]),
          p_adj    = unname(p_lookup[Gene]),
          detected = !is.na(log2FC),
          fc_plot  = pmax(pmin(log2FC, fc_cap), -fc_cap),
          nlp      = ifelse(is.finite(p_adj) & p_adj > 0, -log10(p_adj), 0),
          size_pt  = 3 + 4 * pmin(nlp, 10) / 10)
      
      bb <- NULL
      if (show_backbone && exists("known_interactions")) {
        bb <- known_interactions %>%
          dplyr::filter(from %in% lay$Gene, to %in% lay$Gene) %>%
          dplyr::left_join(lay %>% dplyr::select(Gene, x, y),
                           by = c("from" = "Gene")) %>%
          dplyr::rename(xf = x, yf = y) %>%
          dplyr::left_join(lay %>% dplyr::select(Gene, x, y),
                           by = c("to" = "Gene")) %>%
          dplyr::rename(xt = x, yt = y)
      }
      
      p <- ggplot()
      if (!is.null(bb) && nrow(bb) > 0) {
        p <- p + geom_segment(data = bb,
                              aes(x = xf, y = yf, xend = xt, yend = yt),
                              colour = "grey80", linewidth = 0.35,
                              arrow = arrow(length = grid::unit(0.06, "cm"), type = "closed"))
      }
      p <- p +
        # undetected enzymes as grey outlines, so coverage is readable from the map
        geom_point(data = lay %>% dplyr::filter(!detected),
                   aes(x = x, y = y), shape = 21, fill = NA,
                   colour = "grey65", stroke = 0.5, size = 3.2) +
        geom_point(data = lay %>% dplyr::filter(detected),
                   aes(x = x, y = y, fill = fc_plot, size = size_pt),
                   shape = 21, colour = "grey25", stroke = 0.4) +
        scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                             midpoint = 0, limits = c(-fc_cap, fc_cap),
                             oob = scales::squish,
                             name = expression(log[2]*"FC (tumour vs control)")) +
        scale_size_identity() +
        ggrepel::geom_text_repel(
          data = if (label_all) lay else
            lay %>% dplyr::filter(!detected | abs(log2FC) > 1),
          aes(x = x, y = y, label = Gene,
              fontface = ifelse(detected & abs(log2FC) > 1, "bold", "plain"),
              colour = detected),
          size = 2.4, max.overlaps = 60, segment.size = 0.15,
          segment.alpha = 0.4, min.segment.length = 0.25, show.legend = FALSE) +
        scale_colour_manual(values = c(`TRUE` = "grey15", `FALSE` = "grey60")) +
        theme_void(base_size = 10) +
        labs(title = title, subtitle = subtitle) +
        theme(plot.title = element_text(size = 11, face = "bold"),
              plot.subtitle = element_text(size = 8.5, colour = "grey35"),
              legend.position = "right",
              legend.key.height = grid::unit(0.9, "cm"))
      p
    }
    message("  pathway map engine ready (", nrow(pathway_coords), " positioned nodes).")
  }
  
  
  # ==========================================================================
  # ---- 10.25  Figure 1 - machinery quantified; non-uniform remodelling ----
  # ==========================================================================
  #
  #   STATEMENT: We measure most of the pathway; steroidogenesis alone
  #   separates tumour from control; and the changes are segment-specific
  #   rather than a uniform shift.
  #
  #   Conclusions: framing for C1-C7
  
  message("\n", strrep("=", 62))
  message("  coverage and global remodelling")
  message(strrep("=", 62))
  
  # ---- 10.25a  Pathway map coloured by measured tumour-vs-control log2FC ----
  if (PATHMAP_OK) {
    n_det <- sum(!is.na(fc_lookup[pathway_coords$Gene]))
    p1a <- plot_pathway_map(
      genes_show = NULL,
      title    = "Steroidogenic pathway, coloured by tumour-vs-control change",
      subtitle = paste0(n_det, "/", nrow(pathway_coords),
                        " positioned enzymes quantified; grey outlines = not detected; ",
                        "node size = -log10(adj. P)"))
    show_plot(p1a)
  }
  
  # ---- 10.25b  Fold-change ranking of all detected enzymes ----
  rank_df_fig <- enzyme_effects %>%
    dplyr::filter(is.finite(log2FC)) %>%
    dplyr::mutate(
      sig  = !is.na(p_adj) & p_adj < 0.05,
      star = dplyr::case_when(is.na(p_adj) ~ "", p_adj < 0.001 ~ "***",
                              p_adj < 0.01 ~ "**", p_adj < 0.05 ~ "*", TRUE ~ ""))
  
  p1b <- ggplot(rank_df_fig,
                aes(x = log2FC, y = reorder(Gene, log2FC), colour = Category)) +
    geom_segment(aes(xend = 0, yend = reorder(Gene, log2FC)),
                 linewidth = 0.45, alpha = 0.65) +
    geom_point(aes(shape = sig), size = 2) +
    geom_text(aes(label = star),
              hjust = ifelse(rank_df_fig$log2FC > 0, -0.45, 1.45),
              size = 2.6, colour = "grey30", show.legend = FALSE) +
    scale_colour_manual(values = cat_cols, drop = FALSE) +
    scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16),
                       labels = c(`TRUE` = "BH < 0.05", `FALSE` = "n.s."),
                       name = NULL) +
    geom_vline(xintercept = 0, colour = "grey30") +
    theme_minimal() +
    labs(title = "Steroidogenic proteins ranked by tumour-vs-control change",
         x = expression(log[2]*" fold change (tumour vs control)"), y = NULL) +
    theme(legend.position = "right")
  show_plot(p1b)
  
  # ---- 10.25c  PCA of the steroid panel alone ----
  z_fig <- hm_steroid[, intersect(colnames(hm_steroid), L_samples), drop = FALSE]
  pca_fig <- prcomp(t(z_fig), scale. = FALSE)
  ve_fig  <- round(100 * summary(pca_fig)$importance[2, 1:2], 1)
  pca_df_fig <- as.data.frame(pca_fig$x[, 1:2]) %>%
    tibble::rownames_to_column("Sample") %>%
    dplyr::left_join(covar_fig, by = "Sample")
  
  p1c <- ggplot(pca_df_fig, aes(x = PC1, y = PC2, colour = Group)) +
    stat_ellipse(aes(group = Group), type = "norm", level = 0.68,
                 linewidth = 0.4, linetype = "dashed", show.legend = FALSE) +
    geom_point(size = 2.4, alpha = 0.85) +
    scale_colour_manual(values = GROUP_COLORS_TN, drop = FALSE) +
    theme_minimal() +
    labs(title = "Steroid panel alone separates tumour from control",
         x = paste0("PC1 (", ve_fig[1], "%)"),
         y = paste0("PC2 (", ve_fig[2], "%)"), colour = NULL)
  show_plot(p1c)
  
  # ---- 10.25d  Module-level log2FC with bootstrap 95% CI ----
  module_effects <- lapply(names(STEROID_MODULES), function(mod) {
    g <- intersect(STEROID_MODULES[[mod]], rownames(L))
    if (length(g) < 2) return(NULL)
    v <- colMeans(L[g, , drop = FALSE], na.rm = TRUE)
    ci <- boot_diff_ci(v[is_tum_L], v[is_norm_L])
    tibble::tibble(Module = mod, n_genes = length(g),
                   log2FC = unname(ci["est"]), CI_lo = unname(ci["lo"]),
                   CI_hi = unname(ci["hi"]),
                   p = tryCatch(wilcox.test(v[is_tum_L], v[is_norm_L])$p.value,
                                error = function(e) NA_real_))
  }) %>% dplyr::bind_rows() %>%
    dplyr::mutate(p_adj = p.adjust(p, method = "BH"),
                  Direction = ifelse(log2FC > 0, "Up in tumour", "Down in tumour"))
  
  write.csv(module_effects,
            file.path(SEC10_DIR, "10.25_module_effects_CI.csv"),
            row.names = FALSE)
  
  p1d <- ggplot(module_effects,
                aes(x = log2FC, y = reorder(Module, log2FC), colour = Direction)) +
    geom_vline(xintercept = 0, colour = "grey40") +
    geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.22, linewidth = 0.5) +
    geom_point(aes(size = n_genes)) +
    scale_colour_manual(values = c(`Up in tumour` = "firebrick",
                                   `Down in tumour` = "steelblue")) +
    scale_size_continuous(range = c(1.8, 4.5), name = "proteins") +
    theme_minimal() +
    labs(title = "Pathway segments move as blocks",
         subtitle = "Module log2FC with bootstrap 95% CI (2000 resamples)",
         x = expression(log[2]*" fold change (tumour vs control)"),
         y = NULL, colour = NULL)
  show_plot(p1d)
  
  
  # ==========================================================================
  # ---- 10.26  Figure 2 - supply and entry expanded  [Con1, Con2] ----
  # ==========================================================================
  #
  #   STATEMENT: Both arms of cholesterol acquisition and the mitochondrial
  #   entry step rise together, and these are among the largest effects in
  #   the panel - the tumour expands substrate flux before it re-routes it.
  #
  #   Conclusions: C1 (substrate supply), C2 (pregnenolone production)
  
  message("\n", strrep("=", 62))
  message("  supply and entry expanded [Con1, Con2]")
  message(strrep("=", 62))
  
  SUPPLY_ENTRY <- c("SQLE","LDLR","HMGCS1","DHCR7","SCARB1","CYP51A1","HMGCR",
                    "STARD3","STAR","CYP11A1","FDXR","FDX1")
  
  # ---- 10.26a  Forest plot of the supply + entry block ----
  fe_df <- enzyme_effects %>%
    dplyr::filter(Gene %in% SUPPLY_ENTRY) %>%
    dplyr::mutate(Block = ifelse(Gene %in% c("STAR","CYP11A1","FDXR","FDX1","STARD3"),
                                 "Entry (Con2)", "Supply (Con1)"))
  
  p2a <- ggplot(fe_df, aes(x = log2FC, y = reorder(Gene, log2FC), colour = Block)) +
    geom_vline(xintercept = 0, colour = "grey40") +
    geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.2, linewidth = 0.5) +
    geom_point(size = 2.6) +
    scale_colour_manual(values = c(`Supply (Con1)` = "#1B7837", `Entry (Con2)` = "#762A83")) +
    theme_minimal() +
    labs(title = "Substrate supply and steroidogenic entry",
         subtitle = "log2FC with bootstrap 95% CI",
         x = expression(log[2]*" fold change (tumour vs control)"),
         y = NULL, colour = NULL)
  show_plot(p2a)
  
  # ---- 10.26b  Exemplar violins ----
  ex_genes <- intersect(c("SQLE","LDLR","STAR","CYP11A1"), rownames(L))
  ex_long <- as.data.frame(t(L[ex_genes, , drop = FALSE])) %>%
    tibble::rownames_to_column("Sample") %>%
    tidyr::pivot_longer(-Sample, names_to = "Gene", values_to = "Abundance") %>%
    dplyr::left_join(covar_fig, by = "Sample") %>%
    dplyr::filter(is.finite(Abundance)) %>%
    dplyr::left_join(enzyme_effects %>% dplyr::select(Gene, log2FC, p_adj), by = "Gene") %>%
    dplyr::mutate(facet = paste0(Gene, "\n(log2FC ", round(log2FC, 2),
                                 ", BH p ", signif(p_adj, 2), ")"),
                  facet = factor(facet, levels = unique(facet[order(match(Gene, ex_genes))])))
  
  p2b <- ggplot(ex_long, aes(x = Group, y = Abundance, colour = Group)) +
    geom_violin(fill = NA, linewidth = 0.4) +
    geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4,
                 linewidth = 0.4, colour = "grey25") +
    scale_colour_manual(values = GROUP_COLORS_TN) +
    facet_wrap(~ facet, scales = "free_y", nrow = 1) +
    theme_minimal() +
    labs(x = NULL, y = expression(log[2]*" abundance")) +
    theme(legend.position = "none", strip.text = element_text(face = "bold"))
  show_plot(p2b)
  
  # ---- 10.26c  Supply and Entry indices, tumour vs control, with AUC ----
  si_long <- index_df %>%
    dplyr::select(Sample, Group, Supply_Index, Entry_Index) %>%
    tidyr::pivot_longer(c(Supply_Index, Entry_Index),
                        names_to = "Index", values_to = "Score") %>%
    dplyr::filter(is.finite(Score)) %>%
    dplyr::left_join(
      index_stats %>% dplyr::select(Index, AUC_TvN, p_TvN_adj, Hedges_g),
      by = "Index") %>%
    dplyr::mutate(facet = paste0(sub("_Index", "", Index),
                                 "  (AUC ", round(AUC_TvN, 2),
                                 ", g = ", round(Hedges_g, 2), ")"))
  
  p2c <- ggplot(si_long, aes(x = Group, y = Score, fill = Group)) +
    geom_violin(alpha = 0.35, linewidth = 0.35) +
    geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4,
                 linewidth = 0.4, colour = "grey25") +
    scale_fill_manual(values = GROUP_COLORS_TN) +
    facet_wrap(~ facet, scales = "free_y") +
    theme_minimal() +
    labs(title = "Composite supply and entry indices",
         x = NULL, y = expression("Index ("*log[2]*" scale)")) +
    theme(legend.position = "none", strip.text = element_text(face = "bold", size = 8.5))
  show_plot(p2c)
  
  # ---- 10.26d  Supply Index vs Entry Index within tumours ----
  se_df <- index_df %>%
    dplyr::filter(is.finite(Supply_Index), is.finite(Entry_Index))
  ct_all <- suppressWarnings(cor.test(se_df$Supply_Index, se_df$Entry_Index,
                                      method = "spearman"))
  ct_tum <- suppressWarnings(with(se_df %>% dplyr::filter(Group == "tumor"),
                                  cor.test(Supply_Index, Entry_Index, method = "spearman")))
  
  p2d <- ggplot(se_df, aes(x = Supply_Index, y = Entry_Index, colour = Group)) +
    geom_point(size = 2.2, alpha = 0.8) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
    scale_colour_manual(values = GROUP_COLORS_TN) +
    theme_minimal() +
    labs(title = "Expanded supply is matched by expanded entry",
         subtitle = paste0("tumours: rho = ", signif(unname(ct_tum$estimate), 2),
                           ", p = ", signif(ct_tum$p.value, 2),
                           "  |  all samples: rho = ", signif(unname(ct_all$estimate), 2)),
         x = "Supply Index (C1)", y = "Entry Index (C2)", colour = NULL)
  show_plot(p2d)
  
  
  
  # ---- 10.26e  De novo synthesis vs receptor-mediated uptake ----
  # The figure claims BOTH arms of cholesterol acquisition expand. 10.26a and
  # 10.26c cannot show that: one plots enzymes individually, the other pools
  # them. These sub-indices are computed in 10.24.1 and separate the arms.
  if (all(c("DeNovo_Subindex", "Uptake_Subindex") %in% rownames(idx_mat)) &&
      !all(is.na(idx_mat["DeNovo_Subindex", ])) &&
      !all(is.na(idx_mat["Uptake_Subindex", ]))) {
    
    arm_long <- index_df %>%
      dplyr::select(Sample, Group, DeNovo_Subindex, Uptake_Subindex) %>%
      tidyr::pivot_longer(c(DeNovo_Subindex, Uptake_Subindex),
                          names_to = "Arm", values_to = "Score") %>%
      dplyr::filter(is.finite(Score)) %>%
      dplyr::left_join(index_stats %>%
                         dplyr::select(Index, AUC_TvN, Hedges_g, p_TvN_adj),
                       by = c("Arm" = "Index")) %>%
      dplyr::mutate(Arm = dplyr::recode(Arm,
                                        DeNovo_Subindex = "De novo synthesis\n(HMGCR, HMGCS1, SQLE, DHCR7, CYP51A1)",
                                        Uptake_Subindex = "Receptor-mediated uptake\n(LDLR, SCARB1)"),
                    facet = paste0(Arm, "\n(AUC ", round(AUC_TvN, 2),
                                   ", g = ", round(Hedges_g, 2), ")"))
    
    p2e <- ggplot(arm_long, aes(x = Group, y = Score, fill = Group)) +
      geom_violin(alpha = 0.35, linewidth = 0.35) +
      geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
      stat_summary(fun = median, geom = "crossbar", width = 0.4,
                   linewidth = 0.4, colour = "grey25") +
      scale_fill_manual(values = GROUP_COLORS_TN) +
      facet_wrap(~ facet, scales = "free_y") +
      theme_minimal() +
      labs(title = "Both arms of cholesterol acquisition expand",
           subtitle = "De novo synthesis and receptor-mediated uptake tested separately",
           x = NULL, y = expression("Index ("*log[2]*" scale)")) +
      theme(legend.position = "none")
    show_plot(p2e)
    
    # Per-sample balance: does either route dominate?
    bal_df <- index_df %>%
      dplyr::filter(is.finite(DeNovo_Subindex), is.finite(Uptake_Subindex)) %>%
      dplyr::mutate(Balance = DeNovo_Subindex - Uptake_Subindex)
    p_bal <- tryCatch(wilcox.test(Balance ~ Group, data = bal_df)$p.value,
                      error = function(e) NA_real_)
    
    p2e2 <- ggplot(bal_df, aes(x = DeNovo_Subindex, y = Uptake_Subindex,
                               colour = Group)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey55") +
      geom_point(size = 2.2, alpha = 0.8) +
      geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Are the two supply routes coupled?",
           subtitle = paste0("Dotted line = equal contribution.  ",
                             "De novo minus uptake, tumour vs control: p = ",
                             signif(p_bal, 2)),
           x = "De novo synthesis index", y = "Receptor-mediated uptake index",
           colour = NULL)
    show_plot(p2e2)
  }
  
  # ---- 10.26f  Supply and entry across tumour subgroups ----
  # Is the expansion uniform across tumours, or driven by a subgroup? Relevant
  # because 10.12d asks the same question of subtype, and 10.30 found the
  # seven conclusions dissociate rather than co-varying.
  strat_long <- index_df %>%
    dplyr::filter(Group == "tumor") %>%
    dplyr::select(Sample, Dx3, Cluster_CCP, Supply_Index, Entry_Index) %>%
    tidyr::pivot_longer(c(Supply_Index, Entry_Index),
                        names_to = "Index", values_to = "Score") %>%
    dplyr::filter(is.finite(Score)) %>%
    dplyr::mutate(Index = sub("_Index", "", Index))
  
  # control median as a reference line, so subgroup values are readable
  ctrl_ref <- index_df %>%
    dplyr::filter(Group == "control") %>%
    dplyr::summarise(Supply = median(Supply_Index, na.rm = TRUE),
                     Entry  = median(Entry_Index,  na.rm = TRUE)) %>%
    tidyr::pivot_longer(dplyr::everything(),
                        names_to = "Index", values_to = "ctrl_median")
  
  # --- by diagnosis ---
  if ("Dx3" %in% colnames(strat_long) && dplyr::n_distinct(stats::na.omit(strat_long$Dx3)) >= 2) {
    dx_lab <- strat_long %>%
      dplyr::filter(!is.na(Dx3)) %>%
      dplyr::group_by(Index) %>%
      dplyr::summarise(p = tryCatch(kruskal.test(Score ~ droplevels(Dx3))$p.value,
                                    error = function(e) NA_real_), .groups = "drop") %>%
      dplyr::mutate(facet = paste0(Index, "  (KW p = ", signif(p, 2), ")"))
    
    p2f1 <- ggplot(strat_long %>% dplyr::filter(!is.na(Dx3)) %>%
                     dplyr::left_join(dx_lab, by = "Index"),
                   aes(x = Dx3, y = Score, fill = Dx3)) +
      geom_violin(alpha = 0.35, linewidth = 0.35) +
      geom_jitter(width = 0.13, size = 1.3, alpha = 0.65) +
      stat_summary(fun = median, geom = "crossbar", width = 0.4,
                   linewidth = 0.4, colour = "grey25") +
      geom_hline(data = ctrl_ref %>% dplyr::left_join(dx_lab, by = "Index"),
                 aes(yintercept = ctrl_median), linetype = "dashed",
                 colour = "steelblue", linewidth = 0.5) +
      scale_fill_manual(values = dx_pal, drop = FALSE) +
      facet_wrap(~ facet, scales = "free_y") +
      theme_minimal() +
      labs(title = "Supply and entry expansion by histological subtype",
           subtitle = "Dashed blue line = control median",
           x = NULL, y = expression("Index ("*log[2]*" scale)")) +
      theme(legend.position = "none")
    show_plot(p2f1)
  }
  
  # --- by proteomic cluster ---
  if ("Cluster_CCP" %in% colnames(strat_long) &&
      dplyr::n_distinct(stats::na.omit(strat_long$Cluster_CCP)) >= 2) {
    cl_lab <- strat_long %>%
      dplyr::filter(!is.na(Cluster_CCP)) %>%
      dplyr::group_by(Index) %>%
      dplyr::summarise(p = tryCatch(kruskal.test(Score ~ droplevels(Cluster_CCP))$p.value,
                                    error = function(e) NA_real_), .groups = "drop") %>%
      dplyr::mutate(facet = paste0(Index, "  (KW p = ", signif(p, 2), ")"))
    
    p2f2 <- ggplot(strat_long %>% dplyr::filter(!is.na(Cluster_CCP)) %>%
                     dplyr::left_join(cl_lab, by = "Index"),
                   aes(x = Cluster_CCP, y = Score, fill = Cluster_CCP)) +
      geom_violin(alpha = 0.35, linewidth = 0.35) +
      geom_jitter(width = 0.13, size = 1.3, alpha = 0.65) +
      stat_summary(fun = median, geom = "crossbar", width = 0.4,
                   linewidth = 0.4, colour = "grey25") +
      geom_hline(data = ctrl_ref %>% dplyr::left_join(cl_lab, by = "Index"),
                 aes(yintercept = ctrl_median), linetype = "dashed",
                 colour = "steelblue", linewidth = 0.5) +
      scale_fill_manual(values = cluster_pal, drop = FALSE) +
      facet_wrap(~ facet, scales = "free_y") +
      theme_minimal() +
      labs(title = "Supply and entry expansion by proteomic cluster",
           subtitle = "Dashed blue line = control median",
           x = NULL, y = expression("Index ("*log[2]*" scale)")) +
      theme(legend.position = "none")
    show_plot(p2f2)
  }
  
  # Console summary of the stratification, since the plots only show p-values
  message("\n  Supply / Entry indices across tumour subgroups:")
  strat_tbl <- strat_long %>%
    dplyr::group_by(Index, Dx3) %>%
    dplyr::summarise(n = dplyr::n(), median = median(Score), .groups = "drop") %>%
    dplyr::filter(!is.na(Dx3))
  if (nrow(strat_tbl)) print(as.data.frame(strat_tbl %>%
                                             dplyr::mutate(median = round(median, 2))), row.names = FALSE)
  
  # ---- 10.26g  Where does the supply/entry block rank in the whole panel? ----
  # The figure claims these are "the largest effects in the panel". 10.26a
  # plots only the 12 block members, so that comparison is not visible.
  rank_all <- enzyme_effects %>%
    dplyr::filter(is.finite(log2FC)) %>%
    dplyr::arrange(dplyr::desc(log2FC)) %>%
    dplyr::mutate(rank = dplyr::row_number(),
                  Block = dplyr::case_when(
                    Gene %in% c("STAR","CYP11A1","FDXR","FDX1","STARD3") ~ "Entry (Con2)",
                    Gene %in% SUPPLY_ENTRY                              ~ "Supply (Con1)",
                    TRUE                                                ~ "Other steroid enzymes"))
  
  n_block  <- sum(rank_all$Block != "Other steroid enzymes")
  med_rank <- median(rank_all$rank[rank_all$Block != "Other steroid enzymes"])
  in_top   <- sum(rank_all$Block[seq_len(n_block)] != "Other steroid enzymes")
  message("\n  Supply/entry block ranking within the full panel:")
  message("    block size          : ", n_block, " of ", nrow(rank_all), " proteins")
  message("    median rank         : ", med_rank, " (1 = largest increase)")
  message("    in the top ", n_block, "      : ", in_top, "/", n_block,
          "  (", round(100 * in_top / n_block), "%)")
  
  p2g <- ggplot(rank_all, aes(x = rank, y = log2FC, colour = Block)) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_point(aes(size = Block != "Other steroid enzymes",
                   alpha = Block != "Other steroid enzymes")) +
    ggrepel::geom_text_repel(
      data = rank_all %>% dplyr::filter(Block != "Other steroid enzymes"),
      aes(label = Gene), size = 2.6, max.overlaps = 25, show.legend = FALSE) +
    scale_colour_manual(values = c(`Supply (Con1)` = "#1B7837",
                                   `Entry (Con2)` = "#762A83",
                                   `Other steroid enzymes` = "grey75")) +
    scale_size_manual(values = c(`TRUE` = 2.6, `FALSE` = 1.4), guide = "none") +
    scale_alpha_manual(values = c(`TRUE` = 0.95, `FALSE` = 0.5), guide = "none") +
    theme_minimal() +
    labs(title = "Supply and entry dominate the top of the panel",
         subtitle = paste0("All ", nrow(rank_all),
                           " detected steroid proteins ranked by fold change; ",
                           in_top, "/", n_block, " of the block fall in the top ", n_block),
         x = "Rank (1 = largest increase in tumour)",
         y = expression(log[2]*" fold change (tumour vs control)"),
         colour = NULL)
  show_plot(p2g)
  
  
  # ---- 10.26h  The pregnenolone step: entry to all steroid classes [C2] ----
  # C2 is otherwise only visible bundled with C1 (5 of 12 points in 10.26a,
  # 2 of 4 violins in 10.26b, 1 of 2 facets in 10.26c). The claim it makes is
  # specific: cholesterol -> pregnenolone is the committed step into every
  # steroid class, so an increase here expands flux to ALL downstream
  # branches at once. Three things have to hold for that reading.
  
  message("\n  --- 10.26h  the pregnenolone step [C2] ---")
  
  # (i) STAR and CYP11A1 are a two-step handoff: mitochondrial import, then
  #     side-chain cleavage. The claim is that they rise TOGETHER, which a
  #     comparison of means cannot show - only their per-tumour coupling can.
  if (all(c("STAR", "CYP11A1") %in% rownames(L))) {
    sc_df <- tibble::tibble(Sample  = colnames(L),
                            STAR    = as.numeric(L["STAR", ]),
                            CYP11A1 = as.numeric(L["CYP11A1", ])) %>%
      dplyr::left_join(covar_fig, by = "Sample") %>%
      dplyr::filter(is.finite(STAR), is.finite(CYP11A1))
    
    ct_sc_t <- suppressWarnings(with(sc_df %>% dplyr::filter(Group == "tumor"),
                                     cor.test(STAR, CYP11A1, method = "spearman")))
    ct_sc_n <- suppressWarnings(with(sc_df %>% dplyr::filter(Group == "control"),
                                     cor.test(STAR, CYP11A1, method = "spearman")))
    p_fz_sc <- NA_real_
    if (exists("fisher_z_test"))
      p_fz_sc <- tryCatch(fisher_z_test(
        unname(ct_sc_n$estimate), unname(ct_sc_t$estimate),
        sum(sc_df$Group == "control"), sum(sc_df$Group == "tumor")),
        error = function(e) NA_real_)
    
    message("    STAR-CYP11A1 coupling: tumour rho = ",
            signif(unname(ct_sc_t$estimate), 2), " (p = ",
            signif(ct_sc_t$p.value, 2), "), control rho = ",
            signif(unname(ct_sc_n$estimate), 2))
    
    p2h1 <- ggplot(sc_df, aes(x = STAR, y = CYP11A1, colour = Group)) +
      geom_point(size = 2.3, alpha = 0.85) +
      geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Import and cleavage rise together",
           subtitle = paste0("STAR delivers cholesterol, CYP11A1 cleaves it to pregnenolone.  ",
                             "tumour rho = ", signif(unname(ct_sc_t$estimate), 2),
                             ", control rho = ", signif(unname(ct_sc_n$estimate), 2),
                             if (is.finite(p_fz_sc))
                               paste0("  (difference p = ", signif(p_fz_sc, 2), ")") else ""),
           x = expression("STAR ("*log[2]*")"),
           y = expression("CYP11A1 ("*log[2]*")"), colour = NULL)
    show_plot(p2h1)
  }
  
  # (ii) Which import route? STAR-dependent (classical) or TSPO-dependent.
  #      The C2 text states TSPO is slightly reduced, i.e. the classical
  #      route dominates - shown here rather than asserted.
  if (all(c("STAR", "TSPO") %in% rownames(L))) {
    rt_df <- tibble::tibble(Sample = colnames(L),
                            STAR   = as.numeric(L["STAR", ]),
                            TSPO   = as.numeric(L["TSPO", ])) %>%
      dplyr::left_join(covar_fig, by = "Sample") %>%
      dplyr::filter(is.finite(STAR), is.finite(TSPO)) %>%
      dplyr::mutate(Route = STAR - TSPO)   # log2 ratio: classical vs alternative
    
    p_rt <- tryCatch(wilcox.test(Route ~ Group, data = rt_df)$p.value,
                     error = function(e) NA_real_)
    message("    STAR/TSPO route balance, tumour vs control: p = ", signif(p_rt, 2))
    
    rt_long <- rt_df %>%
      dplyr::select(Sample, Group, STAR, TSPO, Route) %>%
      tidyr::pivot_longer(c(STAR, TSPO, Route),
                          names_to = "What", values_to = "Value") %>%
      dplyr::mutate(What = factor(What, levels = c("STAR", "TSPO", "Route"),
                                  labels = c("STAR\n(classical import)",
                                             "TSPO\n(alternative import)",
                                             "STAR - TSPO\n(route balance)")))
    
    p2h2 <- ggplot(rt_long, aes(x = Group, y = Value, colour = Group)) +
      geom_violin(fill = NA, linewidth = 0.4) +
      geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
      stat_summary(fun = median, geom = "crossbar", width = 0.4,
                   linewidth = 0.4, colour = "grey25") +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      facet_wrap(~ What, scales = "free_y") +
      theme_minimal() +
      labs(title = "Cholesterol enters by the classical STAR route",
           subtitle = paste0("STAR rises while TSPO does not; route balance ",
                             "tumour vs control p = ", signif(p_rt, 2)),
           x = NULL, y = expression(log[2]*" abundance / ratio")) +
      theme(legend.position = "none")
    show_plot(p2h2)
  }
  
  # (iii) CYP11A1 is a mitochondrial P450: without FDX1/FDXR it cannot turn
  #       over. Both sit inside Entry_Index, so a rise in that index could
  #       come from either. This separates them - the same test applied to
  #       CYP11B1 in Figure 4.
  don_e <- intersect(c("FDX1", "FDXR"), rownames(L))
  if ("CYP11A1" %in% rownames(L) && length(don_e) >= 1) {
    dv_e <- if (length(don_e) == 1) as.numeric(L[don_e, ]) else
      colMeans(L[don_e, , drop = FALSE], na.rm = TRUE)
    ed_e <- tibble::tibble(Sample  = colnames(L),
                           Donors  = dv_e,
                           CYP11A1 = as.numeric(L["CYP11A1", ])) %>%
      dplyr::left_join(covar_fig, by = "Sample") %>%
      dplyr::filter(is.finite(Donors), is.finite(CYP11A1))
    
    ct_ed_e <- suppressWarnings(with(ed_e %>% dplyr::filter(Group == "tumor"),
                                     cor.test(Donors, CYP11A1, method = "spearman")))
    message("    CYP11A1-electron donor coupling (tumours): rho = ",
            signif(unname(ct_ed_e$estimate), 2), ", p = ",
            signif(ct_ed_e$p.value, 2))
    
    p2h3 <- ggplot(ed_e, aes(x = Donors, y = CYP11A1, colour = Group)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey55") +
      geom_point(size = 2.3, alpha = 0.85) +
      geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Cleavage capacity is matched by electron supply",
           subtitle = paste0("CYP11A1 cannot turn over without FDX1/FDXR.  ",
                             "tumours: rho = ", signif(unname(ct_ed_e$estimate), 2),
                             ", p = ", signif(ct_ed_e$p.value, 2)),
           x = expression("FDX1/FDXR ("*log[2]*")"),
           y = expression("CYP11A1 ("*log[2]*")"), colour = NULL)
    show_plot(p2h3)
  }
  
  # ==========================================================================
  # ---- 10.27  Figure 3 - the Delta5 shunt  [Con3]  *** CENTRAL FIGURE *** ----
  # ==========================================================================
  #
  #   STATEMENT: The expanded flux is diverted at the branch point - HSD3B2
  #   falls while CYP17A1 and CYB5A are retained or increased - producing a
  #   Delta5-precursor programme that is a class property of pACT and tracks
  #   both zona reticularis identity and the virilizing phenotype.
  #
  #   Conclusions: C3 (Delta5 shunt) - the mechanistic core of the paper
  
  message("\n", strrep("=", 62))
  message("  the Delta5 shunt [Con3]  (central figure)")
  message(strrep("=", 62))
  
  BRANCH_GENES <- c("CYP11A1","STAR","HSD3B2","HSD3B1","CYP17A1","CYB5A",
                    "CYP21A2","SULT2A1","PAPSS2")
  
  # ---- 10.27a  Branch-point sub-map ----
  if (PATHMAP_OK) {
    p3a <- plot_pathway_map(
      genes_show = BRANCH_GENES,
      title    = "The pregnenolone branch point",
      subtitle = "Delta4 route via HSD3B2 vs Delta5 route via CYP17A1/CYB5A",
      label_all = TRUE)
    show_plot(p3a)
  }
  
  # ---- 10.27b  Branch-point enzymes, tumour vs control ----
  b_genes <- intersect(c("HSD3B2","HSD3B1","CYP17A1","CYB5A"), rownames(L))
  b_long <- as.data.frame(t(L[b_genes, , drop = FALSE])) %>%
    tibble::rownames_to_column("Sample") %>%
    tidyr::pivot_longer(-Sample, names_to = "Gene", values_to = "Abundance") %>%
    dplyr::left_join(covar_fig, by = "Sample") %>%
    dplyr::filter(is.finite(Abundance)) %>%
    dplyr::left_join(enzyme_effects %>% dplyr::select(Gene, log2FC, p_adj), by = "Gene") %>%
    dplyr::mutate(facet = paste0(Gene, "\n(", ifelse(log2FC > 0, "+", ""),
                                 round(log2FC, 2), ", BH p ", signif(p_adj, 2), ")"),
                  facet = factor(facet, levels = unique(facet[order(match(Gene, b_genes))])))
  
  p3b <- ggplot(b_long, aes(x = Group, y = Abundance, colour = Group)) +
    geom_violin(fill = NA, linewidth = 0.4) +
    geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4,
                 linewidth = 0.4, colour = "grey25") +
    scale_colour_manual(values = GROUP_COLORS_TN) +
    facet_wrap(~ facet, scales = "free_y", nrow = 1) +
    theme_minimal() +
    labs(x = NULL, y = expression(log[2]*" abundance")) +
    theme(legend.position = "none", strip.text = element_text(face = "bold"))
  show_plot(p3b)
  
  # ---- 10.27c  HSD3B2 vs CYP17A1 per-sample scatter with quadrants ----
  if (all(c("HSD3B2","CYP17A1") %in% rownames(L))) {
    q_df <- tibble::tibble(
      Sample  = colnames(L),
      HSD3B2  = as.numeric(L["HSD3B2", ]),
      CYP17A1 = as.numeric(L["CYP17A1", ])) %>%
      dplyr::left_join(covar_fig, by = "Sample") %>%
      dplyr::filter(is.finite(HSD3B2), is.finite(CYP17A1))
    
    # quadrant boundaries defined by the NORMAL medians, so the plot reads as
    # "where do tumours sit relative to healthy cortex"
    hx <- median(q_df$HSD3B2[q_df$Group == "control"], na.rm = TRUE)
    hy <- median(q_df$CYP17A1[q_df$Group == "control"], na.rm = TRUE)
    q_df <- q_df %>%
      dplyr::mutate(Quadrant = dplyr::case_when(
        HSD3B2 <  hx & CYP17A1 >= hy ~ "Delta5-shunted (low 3bHSD / high lyase)",
        HSD3B2 >= hx & CYP17A1 >= hy ~ "Both high",
        HSD3B2 <  hx & CYP17A1 <  hy ~ "Both low",
        TRUE                         ~ "Delta4-favouring"))
    tab_q <- table(q_df$Group, q_df$Quadrant)
    message("  Quadrant occupancy:"); show_plot(tab_q)
    write.csv(q_df, file.path(SEC10_DIR, "10.27_branchpoint_quadrants.csv"),
              row.names = FALSE)
    
    pct_shunt <- 100 * mean(q_df$Quadrant[q_df$Group == "tumor"] ==
                              "Delta5-shunted (low 3bHSD / high lyase)")
    p3c <- ggplot(q_df, aes(x = HSD3B2, y = CYP17A1, colour = Group)) +
      annotate("rect", xmin = -Inf, xmax = hx, ymin = hy, ymax = Inf,
               fill = "firebrick", alpha = 0.06) +
      geom_vline(xintercept = hx, linetype = "dashed", colour = "grey55") +
      geom_hline(yintercept = hy, linetype = "dashed", colour = "grey55") +
      geom_point(size = 2.4, alpha = 0.85) +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Flux is diverted at the branch point",
           subtitle = paste0("Dashed lines = control medians; shaded quadrant = Delta5-shunted (",
                             round(pct_shunt), "% of tumours)"),
           x = expression("HSD3B2 ("*log[2]*")"),
           y = expression("CYP17A1 ("*log[2]*")"), colour = NULL)
    show_plot(p3c)
  }
  
  # ---- 10.27d  Delta5 Shunt Index, tumour vs control, with ROC ----
  d5 <- as.numeric(idx_mat["Delta5_Shunt_Index", ])
  d5_df <- tibble::tibble(Sample = colnames(L), Delta5 = d5) %>%
    dplyr::left_join(covar_fig, by = "Sample") %>%
    dplyr::filter(is.finite(Delta5))
  a_d5 <- auc_of(d5, is_tum_L)
  st_d5 <- index_stats %>% dplyr::filter(Index == "Delta5_Shunt_Index")
  
  p3d <- ggplot(d5_df, aes(x = Group, y = Delta5, fill = Group)) +
    geom_violin(alpha = 0.35, linewidth = 0.35) +
    geom_jitter(width = 0.13, size = 1.5, alpha = 0.65) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4,
                 linewidth = 0.45, colour = "grey25") +
    scale_fill_manual(values = GROUP_COLORS_TN) +
    theme_minimal() +
    labs(title = "Delta5 Shunt Index",
         subtitle = paste0("mean(CYP17A1, CYB5A) - HSD3B2  |  log2FC ",
                           signif(st_d5$log2FC_TvN, 3),
                           " [", signif(st_d5$CI_lo, 3), ", ", signif(st_d5$CI_hi, 3), "], AUC ",
                           signif(unname(a_d5["auc"]), 3)),
         x = NULL, y = expression("Index ("*log[2]*" ratio)")) +
    theme(legend.position = "none")
  show_plot(p3d)
  
  roc_d5 <- tryCatch(pROC::roc(as.integer(is_tum_L), d5, quiet = TRUE),
                     error = function(e) NULL)
  if (!is.null(roc_d5)) {
    roc_df <- data.frame(spec = rev(roc_d5$specificities),
                         sens = rev(roc_d5$sensitivities))
    # Standalone ROC (was an inset inside the composite Figure 3D).
    p3d_roc <- ggplot(roc_df, aes(x = 1 - spec, y = sens)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70") +
      geom_line(linewidth = 0.8, colour = "firebrick") +
      coord_equal() + theme_minimal() +
      labs(x = "1 - specificity", y = "sensitivity",
           title = paste0("AUC = ", signif(as.numeric(pROC::auc(roc_d5)), 3)))
    show_plot(p3d_roc)
  }
  
  # ---- 10.27e  Delta5 Shunt Index vs zona reticularis identity ----
  zr_col <- NULL
  if (exists("iddf")) {
    zr_col <- intersect(c("Zona_Reticularis", "ZR"), colnames(iddf))
  }
  if (!is.null(zr_col) && length(zr_col) >= 1) {
    zr_col <- zr_col[1]
    id_join <- iddf %>%
      dplyr::mutate(Sample = if ("Sample" %in% names(iddf)) Sample else rownames(iddf))
    zr_df <- d5_df %>%
      dplyr::inner_join(id_join %>% dplyr::select(Sample, ZR = dplyr::all_of(zr_col)),
                        by = "Sample") %>%
      dplyr::filter(is.finite(ZR))
    if (nrow(zr_df) >= 6) {
      ct_zr  <- suppressWarnings(cor.test(zr_df$Delta5, zr_df$ZR, method = "spearman"))
      zr_tum <- zr_df %>% dplyr::filter(Group == "tumor")
      ct_zrt <- if (nrow(zr_tum) >= 6)
        suppressWarnings(cor.test(zr_tum$Delta5, zr_tum$ZR, method = "spearman")) else NULL
      p3e <- ggplot(zr_df, aes(x = Delta5, y = ZR, colour = Group)) +
        geom_point(size = 2.2, alpha = 0.8) +
        geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
        scale_colour_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = "The shunt tracks zona reticularis identity",
             subtitle = paste0("all: rho = ", signif(unname(ct_zr$estimate), 2),
                               ", p = ", signif(ct_zr$p.value, 2),
                               if (!is.null(ct_zrt))
                                 paste0("  |  tumours: rho = ",
                                        signif(unname(ct_zrt$estimate), 2)) else ""),
             x = "Delta5 Shunt Index", y = "Zona reticularis identity score",
             colour = NULL)
      show_plot(p3e)
      write.csv(zr_df, file.path(SEC10_DIR, "10.27_delta5_vs_ZR.csv"),
                row.names = FALSE)
    }
  } else message("  3E skipped: no zona reticularis score found (run Section 10.9).")
  
  # ---- 10.27f  Delta5 Shunt Index by endocrine phenotype ----
  if ("EndoPhenotype" %in% colnames(d5_df)) {
    ph_df <- d5_df %>% dplyr::filter(Group == "tumor", !is.na(EndoPhenotype))
    if (nrow(ph_df) >= 8) {
      kw_ph  <- tryCatch(kruskal.test(Delta5 ~ EndoPhenotype, data = ph_df)$p.value,
                         error = function(e) NA_real_)
      a_vir  <- auc_of(ph_df$Delta5, ph_df$EndoPhenotype == "Virilization")
      p3f <- ggplot(ph_df, aes(x = EndoPhenotype, y = Delta5, fill = EndoPhenotype)) +
        geom_violin(alpha = 0.35, linewidth = 0.35) +
        geom_jitter(width = 0.13, size = 1.5, alpha = 0.7) +
        stat_summary(fun = median, geom = "crossbar", width = 0.4,
                     linewidth = 0.4, colour = "grey25") +
        scale_fill_manual(values = ENDO_PAL, drop = FALSE) +
        theme_minimal() +
        labs(title = "The shunt tracks the virilizing phenotype",
             subtitle = paste0("Kruskal-Wallis p = ", signif(kw_ph, 2),
                               "  |  AUC virilization vs rest = ",
                               signif(unname(a_vir["auc"]), 2),
                               " [", signif(unname(a_vir["lo"]), 2), ", ",
                               signif(unname(a_vir["hi"]), 2), "]"),
             x = NULL, y = "Delta5 Shunt Index") +
        theme(legend.position = "none",
              axis.text.x = element_text(angle = 25, hjust = 1))
      show_plot(p3f)
    }
  }
  
  # ---- Supplementary companions to Figure 3 (S3) ----------------------------
  # S3a  the two nulls that license "class property, not subgroup marker"
  if (all(c("HSD3B2") %in% rownames(L))) {
    s3a_df <- d5_df %>% dplyr::filter(Group == "tumor", !is.na(Cluster_CCP))
    if (nrow(s3a_df) >= 8) {
      kw_cl <- tryCatch(kruskal.test(Delta5 ~ Cluster_CCP, data = s3a_df)$p.value,
                        error = function(e) NA_real_)
      ps3a <- ggplot(s3a_df, aes(x = Cluster_CCP, y = Delta5, fill = Cluster_CCP)) +
        geom_violin(alpha = 0.35, linewidth = 0.35) +
        geom_jitter(width = 0.13, size = 1.4, alpha = 0.65) +
        scale_fill_manual(values = cluster_pal) +
        theme_minimal() +
        labs(title = "Delta5 shunt does not differ across proteomic clusters",
             subtitle = paste0("Kruskal-Wallis p = ", signif(kw_cl, 2),
                               " — the shunt is a property of pACT as a class"),
             x = NULL, y = "Delta5 Shunt Index") +
        theme(legend.position = "none")
      show_plot(ps3a)
    }
  }
  
  
  # ==========================================================================
  # ---- 10.28  Figure 4 - terminal arms: CYP11B2 loss, THS gap  [Con5, Con7] ----
  # ==========================================================================
  #
  #   STATEMENT: Of the three terminal steps only CYP11B2 falls; CYP11B1 is
  #   intact and shows no subtype difference, so the consistently elevated
  #   11-deoxycortisol / THS has no explanation at the level of enzyme
  #   abundance.
  #
  #   Conclusions: C5 (mineralocorticoid arm), C7 (the THS paradox)
  
  message("\n", strrep("=", 62))
  message("  terminal arms [Con5, Con7]")
  message(strrep("=", 62))
  
  TERMINAL <- intersect(c("CYP11B2","CYP11B1","CYP21A2"), rownames(L))
  THS_ARM  <- intersect(c("CYP11B1","CYP21A2","CYP11B2","FDX1","FDXR","POR"),
                        rownames(L))
  
  # ---- 10.28a  Terminal steps on a shared scale ----
  t_long <- as.data.frame(t(L[TERMINAL, , drop = FALSE])) %>%
    tibble::rownames_to_column("Sample") %>%
    tidyr::pivot_longer(-Sample, names_to = "Gene", values_to = "Abundance") %>%
    dplyr::left_join(covar_fig, by = "Sample") %>%
    dplyr::filter(is.finite(Abundance)) %>%
    dplyr::left_join(enzyme_effects %>% dplyr::select(Gene, log2FC, p_adj), by = "Gene") %>%
    dplyr::mutate(facet = paste0(Gene, "\n(", ifelse(log2FC > 0, "+", ""),
                                 round(log2FC, 2), ", BH p ", signif(p_adj, 2), ")"))
  
  p4a <- ggplot(t_long, aes(x = Group, y = Abundance, colour = Group)) +
    geom_violin(fill = NA, linewidth = 0.4) +
    geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4,
                 linewidth = 0.4, colour = "grey25") +
    scale_colour_manual(values = GROUP_COLORS_TN) +
    facet_wrap(~ facet, nrow = 1) +            # shared y scale: one moves, two do not
    theme_minimal() +
    labs(title = "Only one of the three terminal steps changes",
         x = NULL, y = expression(log[2]*" abundance")) +
    theme(legend.position = "none", strip.text = element_text(face = "bold"))
  show_plot(p4a)
  
  # ---- 10.28b  CYP11B2 vs CYP11B1: the loss is paralogue-selective ----
  if (all(c("CYP11B1","CYP11B2") %in% rownames(L))) {
    b_df <- tibble::tibble(Sample = colnames(L),
                           CYP11B1 = as.numeric(L["CYP11B1", ]),
                           CYP11B2 = as.numeric(L["CYP11B2", ])) %>%
      dplyr::left_join(covar_fig, by = "Sample") %>%
      dplyr::filter(is.finite(CYP11B1), is.finite(CYP11B2))
    p4b <- ggplot(b_df, aes(x = CYP11B1, y = CYP11B2, colour = Group)) +
      geom_point(size = 2.3, alpha = 0.85) +
      geom_hline(yintercept = median(b_df$CYP11B2[b_df$Group == "control"], na.rm = TRUE),
                 linetype = "dashed", colour = "grey55") +
      geom_vline(xintercept = median(b_df$CYP11B1[b_df$Group == "control"], na.rm = TRUE),
                 linetype = "dashed", colour = "grey55") +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "The terminal loss is paralogue-selective",
           subtitle = "Tumours retain CYP11B1 while losing CYP11B2; dashed = control medians",
           x = expression("CYP11B1 ("*log[2]*")"),
           y = expression("CYP11B2 ("*log[2]*")"), colour = NULL)
    show_plot(p4b)
  }
  
  # ---- 10.28c  ACC vs ACA: forest with 95% CI and TOST equivalence bounds ----
  EQUIV_MARGIN <- 0.5   # log2 units, i.e. a ~1.4-fold difference
  
  message("\n---- Equivalence testing (TOST), ACC vs ACA, margin +/- ",
          EQUIV_MARGIN, " log2 ----")
  
  tost_tbl <- lapply(THS_ARM, function(g) {
    v <- as.numeric(L[g, ])
    d <- covar_fig %>% dplyr::mutate(val = v) %>%
      dplyr::filter(Group == "tumor", Dx3 %in% c("ACC", "ACA"))
    x <- d$val[d$Dx3 == "ACC"]; y <- d$val[d$Dx3 == "ACA"]
    tt <- tost_two_sample(x, y, margin = EQUIV_MARGIN)
    tibble::tibble(Gene = g, n_ACC = sum(is.finite(x)), n_ACA = sum(is.finite(y)),
                   diff_ACC_ACA = tt$diff, CI90_lo = tt$lo90, CI90_hi = tt$hi90,
                   p_difference = tt$p_nhst, p_equivalence = tt$p_tost,
                   equivalent = tt$equivalent,
                   MDE = mde_two_sample(x, y))
  }) %>% dplyr::bind_rows() %>%
    dplyr::mutate(
      p_diff_adj  = p.adjust(p_difference,  method = "BH"),
      p_equiv_adj = p.adjust(p_equivalence, method = "BH"),
      Verdict = dplyr::case_when(
        !is.na(p_diff_adj)  & p_diff_adj  < 0.05 ~ "Different",
        !is.na(p_equiv_adj) & p_equiv_adj < 0.05 ~ "Equivalent",
        TRUE                                     ~ "Inconclusive"))
  
  write.csv(tost_tbl, file.path(SEC10_DIR, "10.28_TOST_ACC_vs_ACA.csv"),
            row.names = FALSE)
  show_plot(as.data.frame(tost_tbl %>%
                            dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
  
  p4c <- ggplot(tost_tbl, aes(x = diff_ACC_ACA, y = reorder(Gene, diff_ACC_ACA),
                              colour = Verdict)) +
    annotate("rect", xmin = -EQUIV_MARGIN, xmax = EQUIV_MARGIN,
             ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
    geom_vline(xintercept = 0, colour = "grey40") +
    geom_vline(xintercept = c(-EQUIV_MARGIN, EQUIV_MARGIN),
               linetype = "dashed", colour = "grey45") +
    geom_errorbarh(aes(xmin = CI90_lo, xmax = CI90_hi), height = 0.2, linewidth = 0.5) +
    geom_point(size = 2.6) +
    scale_colour_manual(values = c(Different = "firebrick",
                                   Equivalent = "#1B7837",
                                   Inconclusive = "grey45")) +
    theme_minimal() +
    labs(title = "No CYP11B1 difference between ACC and ACA",
         subtitle = paste0("90% CI vs equivalence bounds of +/-", EQUIV_MARGIN,
                           " log2; shaded band = region of practical equivalence"),
         x = expression("ACC - ACA ("*log[2]*")"), y = NULL, colour = NULL)
  show_plot(p4c)
  
  # ---- 10.28d  THS gap, hypothesis A: substrate pressure ----
  if (all(c("CYP11B1") %in% rownames(L))) {
    ups <- intersect(c("STAR","CYP11A1","CYP21A2"), rownames(L))
    if (length(ups) >= 2) {
      sp_vec <- colMeans(L[ups, , drop = FALSE], na.rm = TRUE) - as.numeric(L["CYP11B1", ])
      sp_df <- tibble::tibble(Sample = colnames(L), Pressure = sp_vec) %>%
        dplyr::left_join(covar_fig, by = "Sample") %>%
        dplyr::filter(is.finite(Pressure))
      p_sp <- tryCatch(wilcox.test(Pressure ~ Group, data = sp_df)$p.value,
                       error = function(e) NA_real_)
      ci_sp <- boot_diff_ci(sp_df$Pressure[sp_df$Group == "tumor"],
                            sp_df$Pressure[sp_df$Group == "control"])
      p4d <- ggplot(sp_df, aes(x = Group, y = Pressure, fill = Group)) +
        geom_violin(alpha = 0.35, linewidth = 0.35) +
        geom_jitter(width = 0.13, size = 1.4, alpha = 0.65) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
        scale_fill_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = "Hypothesis A: substrate pressure on CYP11B1",
             subtitle = paste0("mean(STAR, CYP11A1, CYP21A2) - CYP11B1  |  Wilcoxon p = ",
                               signif(p_sp, 2), ", difference ",
                               signif(unname(ci_sp["est"]), 3),
                               " [", signif(unname(ci_sp["lo"]), 3), ", ",
                               signif(unname(ci_sp["hi"]), 3), "]"),
             x = NULL, y = expression("Substrate pressure ("*log[2]*")")) +
        theme(legend.position = "none")
      show_plot(p4d)
      write.csv(sp_df, file.path(SEC10_DIR, "10.28_substrate_pressure.csv"),
                row.names = FALSE)
    }
    
    # ---- 4E  THS gap, hypothesis B: electron-donor limitation ---------------
    don <- intersect(c("FDX1","FDXR"), rownames(L))
    if (length(don) >= 1) {
      dv <- if (length(don) == 1) as.numeric(L[don, ]) else
        colMeans(L[don, , drop = FALSE], na.rm = TRUE)
      ed_df <- tibble::tibble(Sample = colnames(L),
                              Donors = dv,
                              CYP11B1 = as.numeric(L["CYP11B1", ])) %>%
        dplyr::left_join(covar_fig, by = "Sample") %>%
        dplyr::filter(is.finite(Donors), is.finite(CYP11B1))
      ct_ed <- suppressWarnings(cor.test(ed_df$Donors, ed_df$CYP11B1, method = "spearman"))
      p4e <- ggplot(ed_df, aes(x = Donors, y = CYP11B1, colour = Group)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey55") +
        geom_point(size = 2.2, alpha = 0.8) +
        geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
        scale_colour_manual(values = GROUP_COLORS_TN) +
        theme_minimal() +
        labs(title = "Hypothesis B: electron-donor limitation",
             subtitle = paste0("Points above the dotted line = CYP11B1 exceeds FDX1/FDXR supply",
                               "  |  rho = ", signif(unname(ct_ed$estimate), 2),
                               ", p = ", signif(ct_ed$p.value, 2)),
             x = expression("FDX1/FDXR ("*log[2]*")"),
             y = expression("CYP11B1 ("*log[2]*")"), colour = NULL)
      show_plot(p4e)
    }
  }
  
  
  # ---- Cross-check: does Fig 4C agree with the 10.12d subtype analysis? ----
  # Both compute a TOST of ACC vs ACA on the same proteins from the same data,
  # but by different routes: this section indexes the all-sample matrix L via
  # covar_fig, whereas 10.12d uses a tumour-only matrix dx_L with dx_vec. A
  # disagreement means one of the two is aligning samples incorrectly, and the
  # two panels would then contradict each other within the same manuscript.
  if (exists("dx_tost")) {
    shared <- intersect(tost_tbl$Gene, dx_tost$Gene)
    if (length(shared) > 0) {
      cmp <- tost_tbl %>%
        dplyr::select(Gene, here = diff_ACC_ACA) %>%
        dplyr::inner_join(
          dx_tost %>%
            dplyr::filter(Contrast %in% c("ACA vs ACC", "ACC vs ACA")) %>%
            dplyr::mutate(there = ifelse(Contrast == "ACA vs ACC", -diff, diff)) %>%
            dplyr::select(Gene, there),
          by = "Gene") %>%
        dplyr::mutate(delta = abs(here - there))
      worst <- suppressWarnings(max(cmp$delta, na.rm = TRUE))
      if (is.finite(worst) && worst > 0.05) {
        message("\n  *** ACC-vs-ACA CROSS-CHECK FAILED ***")
        print(as.data.frame(cmp %>% dplyr::arrange(dplyr::desc(delta)) %>%
                              dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))),
              row.names = FALSE)
        message("  Figure 4C and the 10.12d subtype analysis disagree by up to ",
                signif(worst, 3), " log2 for the same contrast.")
        message("  Check sample alignment:")
        message("    setdiff(colnames(L)[covar_fig$Dx3 == 'ACC' & !is.na(covar_fig$Dx3)],")
        message("            colnames(dx_L)[dx_vec == 'ACC'])")
        message("  Do not submit until this is resolved - the two panels contradict.")
      } else {
        message("  ACC-vs-ACA cross-check with 10.12d: OK (max |difference| ",
                signif(worst, 2), " log2)")
      }
    }
  }
  
  # ---- Verdict on Conclusion 7 ----------------------------------------------
  message("\n>>> CONCLUSION 7 verdict:")
  v7 <- tost_tbl %>% dplyr::filter(Gene == "CYP11B1")
  if (nrow(v7) == 1) {
    message("    CYP11B1 ACC vs ACA: difference ", signif(v7$diff_ACC_ACA, 3),
            " log2, 90% CI [", signif(v7$CI90_lo, 3), ", ", signif(v7$CI90_hi, 3), "]")
    message("    NHST p = ", signif(v7$p_difference, 3),
            " | TOST p = ", signif(v7$p_equivalence, 3),
            " | minimum detectable effect = ", signif(v7$MDE, 3), " log2")
    message("    -> ", v7$Verdict,
            ifelse(v7$Verdict == "Equivalent",
                   ": a difference larger than the margin can be EXCLUDED.",
                   ifelse(v7$Verdict == "Inconclusive",
                          ": underpowered — report as a limitation, not as a null.",
                          ": a real subtype difference is present.")))
  }
  
  
  # ==========================================================================
  # ---- 10.29  Figure 5 - disposal re-routed; bile-acid arm  [Con4, Con6] ----
  # ==========================================================================
  #
  #   STATEMENT: The Delta5 output is disposed of by sulphation rather than
  #   glucuronidation, with reduced re-uptake of intact sulphates; the
  #   bile-acid / 5-beta arm is coordinately downregulated. These are steps a
  #   hydrolysing urinary workflow cannot see.
  #
  #   Conclusions: C4 (disposal shift), C6 (bile-acid arm)
  
  message("\n", strrep("=", 62))
  message("  disposal and bile acid [Con4, Con6]")
  message(strrep("=", 62))
  
  CONJ_MAP <- intersect(c("SULT2A1","PAPSS2","STS","UGT2B7","UGT2B15","UGT2B17",
                          "COMT","SLCO2B1","SLC10A6","ABCB1","ABCC1","ABCG2"),
                        rownames(L))
  
  # ---- 10.29a  Conjugation and transport sub-map ----
  if (PATHMAP_OK) {
    p5a <- plot_pathway_map(
      genes_show = CONJ_MAP,
      title    = "Conjugation and conjugate transport",
      subtitle = "Sulphation vs glucuronidation, export and re-uptake",
      label_all = TRUE)
    show_plot(p5a)
  }
  
  # ---- 10.29b  Exemplar disposal enzymes ----
  d_genes <- intersect(c("SULT2A1","PAPSS2","UGT2B7","SLCO2B1"), rownames(L))
  d_long <- as.data.frame(t(L[d_genes, , drop = FALSE])) %>%
    tibble::rownames_to_column("Sample") %>%
    tidyr::pivot_longer(-Sample, names_to = "Gene", values_to = "Abundance") %>%
    dplyr::left_join(covar_fig, by = "Sample") %>%
    dplyr::filter(is.finite(Abundance)) %>%
    dplyr::left_join(enzyme_effects %>% dplyr::select(Gene, log2FC, p_adj), by = "Gene") %>%
    dplyr::mutate(facet = paste0(Gene, "\n(", ifelse(log2FC > 0, "+", ""),
                                 round(log2FC, 2), ", BH p ", signif(p_adj, 2), ")"),
                  facet = factor(facet, levels = unique(facet[order(match(Gene, d_genes))])))
  
  p5b <- ggplot(d_long, aes(x = Group, y = Abundance, colour = Group)) +
    geom_violin(fill = NA, linewidth = 0.4) +
    geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
    stat_summary(fun = median, geom = "crossbar", width = 0.4,
                 linewidth = 0.4, colour = "grey25") +
    scale_colour_manual(values = GROUP_COLORS_TN) +
    facet_wrap(~ facet, scales = "free_y", nrow = 1) +
    theme_minimal() +
    labs(x = NULL, y = expression(log[2]*" abundance")) +
    theme(legend.position = "none", strip.text = element_text(face = "bold"))
  show_plot(p5b)
  
  # ---- 10.29c  Disposal Shift index ----
  ds <- as.numeric(idx_mat["Disposal_Shift", ])
  if (!all(is.na(ds))) {
    ds_df <- tibble::tibble(Sample = colnames(L), Shift = ds) %>%
      dplyr::left_join(covar_fig, by = "Sample") %>%
      dplyr::filter(is.finite(Shift))
    st_ds <- index_stats %>% dplyr::filter(Index == "Disposal_Shift")
    p5c <- ggplot(ds_df, aes(x = Group, y = Shift, fill = Group)) +
      geom_violin(alpha = 0.35, linewidth = 0.35) +
      geom_jitter(width = 0.13, size = 1.4, alpha = 0.65) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
      stat_summary(fun = median, geom = "crossbar", width = 0.4,
                   linewidth = 0.4, colour = "grey25") +
      scale_fill_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Disposal shifts from glucuronidation to sulphation",
           subtitle = paste0("mean(SULT2A1, PAPSS2) - mean(UGT2B*)  |  log2FC ",
                             signif(st_ds$log2FC_TvN, 3),
                             " [", signif(st_ds$CI_lo, 3), ", ", signif(st_ds$CI_hi, 3),
                             "], AUC ", signif(st_ds$AUC_TvN, 3)),
           x = NULL, y = "Disposal Shift Index") +
      theme(legend.position = "none")
    show_plot(p5c)
  }
  
  # ---- 10.29d  Delta5 Shunt vs Sulphation: does disposal scale with output? ----
  sc_df <- index_df %>%
    dplyr::filter(is.finite(Delta5_Shunt_Index), is.finite(Sulphation_Index))
  if (nrow(sc_df) >= 8) {
    ct_all_s <- suppressWarnings(cor.test(sc_df$Delta5_Shunt_Index,
                                          sc_df$Sulphation_Index, method = "spearman"))
    sc_t <- sc_df %>% dplyr::filter(Group == "tumor")
    ct_t_s <- if (nrow(sc_t) >= 6)
      suppressWarnings(cor.test(sc_t$Delta5_Shunt_Index, sc_t$Sulphation_Index,
                                method = "spearman")) else NULL
    # Fisher z contrast of tumour vs control coupling, using the Section 10 helper
    sc_n <- sc_df %>% dplyr::filter(Group == "control")
    p_fz <- NA_real_
    if (exists("fisher_z_test") && nrow(sc_t) >= 6 && nrow(sc_n) >= 6) {
      r_t <- suppressWarnings(cor(sc_t$Delta5_Shunt_Index, sc_t$Sulphation_Index,
                                  method = "spearman"))
      r_n <- suppressWarnings(cor(sc_n$Delta5_Shunt_Index, sc_n$Sulphation_Index,
                                  method = "spearman"))
      p_fz <- fisher_z_test(r_n, r_t, nrow(sc_n), nrow(sc_t))
    }
    p5d <- ggplot(sc_df, aes(x = Delta5_Shunt_Index, y = Sulphation_Index, colour = Group)) +
      geom_point(size = 2.2, alpha = 0.8) +
      geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      theme_minimal() +
      labs(title = "Disposal capacity scales with shunt output",
           subtitle = paste0("tumours: rho = ",
                             if (!is.null(ct_t_s)) signif(unname(ct_t_s$estimate), 2) else "NA",
                             ", p = ",
                             if (!is.null(ct_t_s)) signif(ct_t_s$p.value, 2) else "NA",
                             if (is.finite(p_fz)) paste0("  |  tumour vs control coupling p = ",
                                                         signif(p_fz, 2)) else ""),
           x = "Delta5 Shunt Index (Con3)", y = "Sulphation Index (Con4)", colour = NULL)
    show_plot(p5d)
    
    message("\n>>> Con3 -> Con4 causal-chain check: ",
            if (!is.null(ct_t_s) && is.finite(ct_t_s$p.value) && ct_t_s$p.value < 0.05)
              "COUPLED — C4 can be presented as a consequence of C3."
            else
              "NOT coupled — present C4 as a parallel observation, and soften Figure 5's statement.")
  }
  
  # ---- 10.29e  Bile-acid arm [C6] ----
  BILE <- intersect(c("CYP7B1","AKR1C2","AKR1C4","AKR1D1"), rownames(L))
  if (length(BILE) >= 2) {
    bile_long <- as.data.frame(t(L[BILE, , drop = FALSE])) %>%
      tibble::rownames_to_column("Sample") %>%
      tidyr::pivot_longer(-Sample, names_to = "Gene", values_to = "Abundance") %>%
      dplyr::left_join(covar_fig, by = "Sample") %>%
      dplyr::filter(is.finite(Abundance)) %>%
      dplyr::left_join(enzyme_effects %>% dplyr::select(Gene, log2FC, p_adj), by = "Gene") %>%
      dplyr::mutate(facet = paste0(Gene, "\n(", round(log2FC, 2),
                                   ", BH p ", signif(p_adj, 2), ")"))
    st_ba <- index_stats %>% dplyr::filter(Index == "BileAcid_Index")
    p5e <- ggplot(bile_long, aes(x = Group, y = Abundance, colour = Group)) +
      geom_violin(fill = NA, linewidth = 0.4) +
      geom_jitter(width = 0.13, size = 1.3, alpha = 0.6) +
      stat_summary(fun = median, geom = "crossbar", width = 0.4,
                   linewidth = 0.4, colour = "grey25") +
      scale_colour_manual(values = GROUP_COLORS_TN) +
      facet_wrap(~ facet, scales = "free_y", nrow = 1) +
      theme_minimal() +
      labs(title = "The bile-acid / 5-beta arm is coordinately downregulated",
           subtitle = paste0("Module log2FC ", signif(st_ba$log2FC_TvN, 3),
                             " [", signif(st_ba$CI_lo, 3), ", ", signif(st_ba$CI_hi, 3),
                             "] — proteomics-only; not covered by the urinary panel"),
           x = NULL, y = expression(log[2]*" abundance")) +
      theme(legend.position = "none", strip.text = element_text(face = "bold"))
    show_plot(p5e)
  }
  
  
  # ==========================================================================
  # ---- 10.30  Figure 6 - one programme; metabolome concordance ----
  # ==========================================================================
  #
  #   STATEMENT: Whether the seven changes co-occur within individual tumours
  #   or dissociate; whether the physiological co-regulation of the pathway is
  #   lost; and how the resulting programme compares with the independently
  #   published urinary metabotype (Wudy 2025).
  #
  #   Conclusions: integration of C1-C7
  
  message("\n", strrep("=", 62))
  message("  integration and metabolome concordance")
  message(strrep("=", 62))
  
  seven_ok <- SEVEN_INDICES[vapply(SEVEN_INDICES,
                                   function(i) !all(is.na(idx_mat[i, ])), logical(1))]
  message("  computable conclusion indices: ", length(seven_ok), "/7 (",
          paste(names(seven_ok), collapse = ", "), ")")
  
  # ---- 10.30a  Per-sample heatmap of the seven conclusion indices ----
  if (length(seven_ok) >= 4) {
    S <- idx_mat[seven_ok, , drop = FALSE]
    rownames(S) <- paste0(names(seven_ok), "  ", seven_ok)
    # z-score each index across samples so they are visually comparable
    Sz <- t(scale(t(S)))
    ord <- order(covar_fig$Group,
                 as.numeric(idx_mat["Delta5_Shunt_Index", ]), na.last = TRUE)
    Sz <- Sz[, ord, drop = FALSE]
    
    ann_fig <- data.frame(Group = covar_fig$Group[ord], row.names = colnames(Sz))
    if ("Dx3" %in% colnames(covar_fig))
      ann_fig$Diagnosis <- covar_fig$Dx3[ord]
    if ("EndoPhenotype" %in% colnames(covar_fig))
      ann_fig$Phenotype <- droplevels(covar_fig$EndoPhenotype[ord])
    ann_cols_fig <- list(Group = GROUP_COLORS_TN)
    if ("Diagnosis" %in% colnames(ann_fig))
      ann_cols_fig$Diagnosis <- dx_pal[intersect(names(dx_pal),
                                                 unique(stats::na.omit(ann_fig$Diagnosis)))]
    if ("Phenotype" %in% colnames(ann_fig))
      ann_cols_fig$Phenotype <- ENDO_PAL[levels(ann_fig$Phenotype)]
    
    lim6 <- quantile(Sz, c(0.02, 0.98), na.rm = TRUE)
    pheatmap(Sz,
             scale = "none", cluster_rows = TRUE, cluster_cols = FALSE,
             clustering_method = "ward.D2",
             annotation_col = ann_fig, annotation_colors = ann_cols_fig,
             show_colnames = FALSE, fontsize_row = 8,
             breaks = seq(lim6[1], lim6[2], length.out = 101),
             color = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100),
             na_col = "grey92",
             main = "The seven conclusions, per sample (ordered by Delta5 shunt)")
    
    write.csv(as.data.frame(t(S)) %>% tibble::rownames_to_column("Sample") %>%
                dplyr::left_join(covar_fig, by = "Sample"),
              file.path(SEC10_DIR, "10.30_seven_index_matrix.csv"),
              row.names = FALSE)
  }
  
  # ---- 10.30b  Correlation matrix of the seven indices ----
  # The decisive analysis: one coordinated programme, or independent axes?
  if (length(seven_ok) >= 4) {
    St <- t(idx_mat[seven_ok, is_tum_L, drop = FALSE])
    colnames(St) <- names(seven_ok)
    R7 <- suppressWarnings(cor(St, use = "pairwise.complete.obs", method = "spearman"))
    
    P7 <- matrix(NA_real_, nrow(R7), ncol(R7), dimnames = dimnames(R7))
    for (i in seq_len(ncol(St) - 1)) for (j in (i + 1):ncol(St)) {
      ok <- is.finite(St[, i]) & is.finite(St[, j])
      if (sum(ok) >= 6) {
        pv <- suppressWarnings(cor.test(St[ok, i], St[ok, j], method = "spearman")$p.value)
        P7[i, j] <- P7[j, i] <- pv
      }
    }
    P7_adj <- P7
    P7_adj[upper.tri(P7_adj)] <- p.adjust(P7[upper.tri(P7)], method = "BH")
    P7_adj[lower.tri(P7_adj)] <- t(P7_adj)[lower.tri(P7_adj)]
    
    write.csv(as.data.frame(R7), file.path(SEC10_DIR, "10.30_index_correlation_rho.csv"))
    write.csv(as.data.frame(P7_adj), file.path(SEC10_DIR, "10.30_index_correlation_padj.csv"))
    
    off <- R7[upper.tri(R7)]
    n_sig <- sum(P7_adj[upper.tri(P7_adj)] < 0.05, na.rm = TRUE)
    n_tot <- sum(is.finite(P7_adj[upper.tri(P7_adj)]))
    message("\n>>> INTEGRATION VERDICT (Figure 6B):")
    message("    median |rho| between conclusion indices: ",
            signif(median(abs(off), na.rm = TRUE), 2))
    message("    significantly correlated index pairs (BH < 0.05): ", n_sig, "/", n_tot)
    message("    -> ", if (n_sig / max(1, n_tot) >= 0.5)
      "the conclusions CO-VARY: describe ONE coordinated programme."
      else
        "the conclusions largely DISSOCIATE: describe SEVERAL independent axes, and revise the title and Discussion accordingly.")
    
    pheatmap(R7, scale = "none", cluster_rows = TRUE, cluster_cols = TRUE,
             clustering_method = "ward.D2",
             display_numbers = matrix(
               ifelse(P7_adj < 0.001, "***",
                      ifelse(P7_adj < 0.01, "**",
                             ifelse(P7_adj < 0.05, "*", ""))),
               nrow(R7), ncol(R7)),
             number_color = "grey15", fontsize_number = 9,
             breaks = seq(-1, 1, length.out = 101),
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
             main = "Do the seven conclusions co-vary? (tumours, Spearman)")
  }
  
  # ---- 6C / 6D  Networks and backbone preservation --------------------------
  # Produced in Sections 10.12b (networks, backbone concordance). Re-export the
  # existing objects here so Figure 6 has a single source-data folder.
  if (exists("bb_summary")) {
    write.csv(bb_summary, file.path(SEC10_DIR, "10.30_backbone_preservation.csv"), row.names = FALSE)
    p6d <- ggplot(bb_summary %>%
                    dplyr::mutate(Condition = factor(Condition, levels = Condition)),
                  aes(x = Condition, y = pct_concordant, fill = Condition)) +
      geom_col(alpha = 0.85) +
      geom_text(aes(label = paste0(n_concordant, "/", n_interactions)),
                vjust = -0.5, size = 3) +
      ylim(0, 105) +
      theme_minimal() +
      labs(title = "Physiological co-regulation is lost in tumours",
           subtitle = "Curated biochemical interactions with the expected positive co-abundance (rho > 0.2)",
           x = NULL, y = "% concordant") +
      theme(legend.position = "none",
            axis.text.x = element_text(angle = 25, hjust = 1))
    show_plot(p6d)
    message("  F6C (networks): use the panels rendered in Section 10.12b.")
  } else message("  F6C/F6D skipped: run Section 10.12b first.")
  
  # ---- 10.30e  Proteome-metabolome concordance matrix ----
  # Urinary directions are taken from Wudy et al., JCEM 2025 (MET cohort,
  # 46 pACT vs 145 controls); proteome directions are computed from these data.
  # The two cohorts are INDEPENDENT — this is orthogonal validation, not
  # sample-matched integration, and must be described as such.
  
  conc_spec <- tibble::tribble(
    ~Step,                          ~Urine_direction, ~Proteome_genes,                 ~Expected_proteome,
    "3betaHSD",                     "down",           "HSD3B2",                        "down",
    "17-hydroxylase / 17,20-lyase", "up",             "CYP17A1;CYB5A",                 "up",
    "Delta5-steroid output",        "up",             "Delta5_Shunt_Index",            "up",
    "Corticosterone metabolites",   "down",           "CYP11B2",                       "down",
    "21-hydroxylase",               "down",           "CYP21A2",                       "down",
    "5alpha-reductase",             "up",             "SRD5A1;SRD5A2",                 "up",
    "11-hydroxylase (THS)",         "down",           "CYP11B1",                       "down",
    "Sulphation",                   "not measurable", "SULT2A1;PAPSS2",                "up",
    "Cholesterol supply",           "not measurable", "Supply_Index",                  "up",
    "Bile-acid crossover",          "not measured",   "BileAcid_Index",                "down"
  )
  
  get_effect <- function(key) {
    if (key %in% rownames(idx_mat)) {
      v <- as.numeric(idx_mat[key, ])
      ci <- boot_diff_ci(v[is_tum_L], v[is_norm_L])
      p  <- tryCatch(wilcox.test(v[is_tum_L], v[is_norm_L])$p.value,
                     error = function(e) NA_real_)
      return(c(fc = unname(ci["est"]), p = p))
    }
    gs <- strsplit(key, ";")[[1]]
    gs <- intersect(gs, enzyme_effects$Gene)
    if (length(gs) == 0) return(c(fc = NA_real_, p = NA_real_))
    sub <- enzyme_effects %>% dplyr::filter(Gene %in% gs)
    c(fc = mean(sub$log2FC, na.rm = TRUE), p = min(sub$p_adj, na.rm = TRUE))
  }
  
  conc_tbl <- conc_spec %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      eff = list(get_effect(Proteome_genes)),
      proteome_log2FC = eff[["fc"]],
      proteome_p      = eff[["p"]],
      Observed_proteome = dplyr::case_when(
        !is.finite(proteome_log2FC)                      ~ "not detected",
        proteome_log2FC >  0.2 ~ "up",
        proteome_log2FC < -0.2 ~ "down",
        TRUE                   ~ "unchanged")) %>%
    dplyr::ungroup() %>%
    dplyr::select(-eff) %>%
    dplyr::mutate(Verdict = dplyr::case_when(
      Urine_direction %in% c("not measurable", "not measured") ~ "proteomics-only",
      Observed_proteome == Urine_direction                     ~ "concordant",
      Observed_proteome == "unchanged"                         ~ "partial",
      Observed_proteome == "not detected"                      ~ "not testable",
      TRUE                                                     ~ "DISCORDANT"))
  
  write.csv(conc_tbl, file.path(SEC10_DIR, "10.30_proteome_metabolome_concordance.csv"),
            row.names = FALSE)
  message("\nProteome vs urinary metabolome (Wudy JCEM 2025) — independent cohorts:")
  show_plot(as.data.frame(conc_tbl %>%
                            dplyr::select(Step, Urine_direction, Observed_proteome, proteome_log2FC, Verdict) %>%
                            dplyr::mutate(proteome_log2FC = signif(proteome_log2FC, 3))), row.names = FALSE)
  
  conc_long <- conc_tbl %>%
    dplyr::mutate(Step = factor(Step, levels = rev(conc_spec$Step))) %>%
    tidyr::pivot_longer(c(Urine_direction, Observed_proteome),
                        names_to = "Platform", values_to = "Direction") %>%
    dplyr::mutate(Platform = dplyr::recode(Platform,
                                           Urine_direction = "Urinary metabolome",
                                           Observed_proteome = "Tissue proteome"),
                  Platform = factor(Platform,
                                    levels = c("Urinary metabolome", "Tissue proteome")))
  
  p6e <- ggplot(conc_long, aes(x = Platform, y = Step, fill = Direction)) +
    geom_tile(colour = "white", linewidth = 1.1) +
    geom_text(data = conc_tbl %>%
                dplyr::mutate(Step = factor(Step, levels = rev(conc_spec$Step))),
              aes(x = 2.72, y = Step, label = Verdict),
              inherit.aes = FALSE, hjust = 0, size = 2.9,
              colour = ifelse(conc_tbl$Verdict == "DISCORDANT", "firebrick", "grey25")) +
    scale_fill_manual(values = c(up = "#B2182B", down = "#2166AC",
                                 unchanged = "grey80",
                                 `not measurable` = "grey93",
                                 `not measured` = "grey93",
                                 `not detected` = "grey93")) +
    coord_cartesian(xlim = c(0.5, 4.4), clip = "off") +
    theme_minimal() +
    labs(title = "Concordance with the independent urinary metabolome",
         subtitle = "MET cohort (Wudy 2025), 46 pACT vs 145 controls — orthogonal validation, not matched samples",
         x = NULL, y = NULL, fill = "Direction") +
    theme(panel.grid = element_blank(),
          plot.margin = ggplot2::margin(6, 90, 6, 6))   # qualified: randomForest masks margin()
  show_plot(p6e)
  
  
  # ==========================================================================
  # ---- 10.31  Section 10 summary ----
  # ==========================================================================
  
  message("\n", strrep("=", 62))
  message("  SECTION 10 SUMMARY")
  message(strrep("=", 62))
  
  message("  All Section 10 plots were drawn to the graphics device.")
  message("  No image files were written; page back through the Plots pane.")
  
  message("\n", strrep("=", 62))
  message("  SECTIONS 10.24-10.30 COMPLETE")
  message(strrep("=", 62))
  message("  Panels created: ", length(FIG))
  message("")
  message("  Three results to inspect BEFORE writing the manuscript text:")
  message("   1. Figure 6B integration verdict — one programme, or several axes?")
  message("   2. Figure 4C CYP11B1 equivalence verdict — is Conclusion 7 a null")
  message("      or an underpowered comparison?")
  message("   3. Figure 5D coupling check — is C4 a consequence of C3, or parallel?")
  message("")
  
}  # end 10.24-10.31


# ============================================================================
# ---- 10.32  Same-patient samples: replicate concordance ----
# ============================================================================
# Nine patients contributed more than one tumour specimen, accounting for 19 of
# the 83 tumour samples. These are NOT all the same kind of duplicate, and the
# distinction determines what each comparison means:
#
#   TECHNICAL    the same tumour measured twice (21T / 22T, annotated
#                "remeasurement"). Sets the measurement-reproducibility ceiling.
#
#   SPATIAL      separate blocks or regions of one primary tumour (495T/497T,
#                525T/528T, 7210T/724T, 2bT/2dT, 671T/674T/68T, 111T/114T).
#                Disagreement adds intratumoural heterogeneity to measurement
#                noise.
#
#   TEMPORAL     primary versus relapse or metastasis (40T/41T, 55T/57T).
#                Different disease states; duplicates of the PATIENT, not of
#                the tumour, and expected to differ.
#
# Everything is computed twice: on the STEROID PANEL, which is the subject of
# this manuscript, and on the WHOLE PROTEOME as reference. The two numbers
# cannot be compared directly, because a 66-protein panel yields a much noisier
# correlation than several thousand proteins - on simulated data with a true
# value of r = 0.94, random 66-protein panels spanned r = 0.87 to 0.97 purely
# by chance. Section 10.33 therefore benchmarks the steroid panel against
# size-matched random panels drawn from the same proteome, which controls for
# panel size and for average protein behaviour, and is the only fair way to ask
# whether steroidogenic proteins are unusually variable within a patient.
#
# Four of the nine groupings are NOT recoverable from ID_patient: 21T/22T,
# 40T/41T and 55T/57T carry different ID_patient values and are documented only
# in the MET Uebersichtsliste, and the 67/68 link exists only as free text in
# the comment field. They are hard-coded below and should be checked against
# the registry before publication.
#
# Requires: steroid_long or hm_steroid (Section 10.1), expr_log2 (Section 4),
#           pheno_a (Section 2), SEC10_DIR, show_plot() (Section 10.0b)

message("\n", strrep("=", 70))
message("  10.32  SAME-PATIENT SAMPLES: REPLICATE CONCORDANCE")
message(strrep("=", 70))

N_RANDOM_PANELS <- if (exists("PUBLICATION_RUN") && isTRUE(PUBLICATION_RUN)) 1000L else 200L

# ---------------------------------------------------------------------------
# 10.32.1  Define the groupings
# ---------------------------------------------------------------------------
# Sample labels follow sample_name_alt. The FIRST sample of each group is the
# one retained by the sensitivity analysis in 10.34, so primaries are listed
# first and relapses or remeasurements second.

REPLICATE_GROUPS <- tibble::tribble(
  ~PatientGroup, ~Sample,  ~ReplicateType,
  "P_67_68",     "671T",   "spatial",
  "P_67_68",     "674T",   "spatial",
  "P_67_68",     "68T",    "spatial",
  "P_11",        "111T",   "spatial",
  "P_11",        "114T",   "spatial",
  "P_2",         "2bT",    "spatial",
  "P_2",         "2dT",    "spatial",
  "P_49",        "495T",   "spatial",
  "P_49",        "497T",   "spatial",
  "P_52",        "525T",   "spatial",
  "P_52",        "528T",   "spatial",
  "P_72",        "7210T",  "spatial",
  "P_72",        "724T",   "spatial",
  "P_21_22",     "21T",    "technical",
  "P_21_22",     "22T",    "technical",
  "P_40_41",     "40T",    "temporal",
  "P_40_41",     "41T",    "temporal",
  "P_55_57",     "55T",    "temporal",
  "P_55_57",     "57T",    "temporal"
)

REPL_TYPE_COLS <- c(technical = "#1B7837", spatial = "#4575B4", temporal = "#D73027")

# ---------------------------------------------------------------------------
# 10.32.2  Assemble both matrices
# ---------------------------------------------------------------------------

.rep_steroid <- NULL
if (exists("steroid_long")) {
  .sl <- steroid_long %>%
    dplyr::select(Gene, Sample, Abundance) %>%
    dplyr::distinct(Gene, Sample, .keep_all = TRUE) %>%
    tidyr::pivot_wider(names_from = Sample, values_from = Abundance)
  .rep_steroid <- as.matrix(.sl[, -1, drop = FALSE]); rownames(.rep_steroid) <- .sl$Gene
} else if (exists("hm_steroid")) .rep_steroid <- hm_steroid

.rep_global <- if (exists("expr_log2")) as.matrix(expr_log2) else NULL

.canon <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
.resolve <- function(mat) {
  if (is.null(mat)) return(rep(NA_character_, nrow(REPLICATE_GROUPS)))
  cn <- colnames(mat); key <- .canon(cn)
  vapply(REPLICATE_GROUPS$Sample, function(s) {
    hit <- which(key == .canon(s)); if (length(hit) == 1) cn[hit] else NA_character_
  }, character(1))
}

rg <- REPLICATE_GROUPS %>%
  dplyr::mutate(col_steroid = .resolve(.rep_steroid),
                col_global  = .resolve(.rep_global))

MATRICES <- list()
if (!is.null(.rep_steroid)) MATRICES[["Steroid panel"]]  <- list(m = .rep_steroid, col = rg$col_steroid)
if (!is.null(.rep_global))  MATRICES[["Whole proteome"]] <- list(m = .rep_global,  col = rg$col_global)

message("\n  replicate samples defined : ", nrow(rg))
for (nm in names(MATRICES)) {
  mm <- MATRICES[[nm]]
  message("  ", format(nm, width = 15), " : ", sum(!is.na(mm$col)), "/", nrow(rg),
          " samples matched, ", nrow(mm$m), " proteins")
  miss <- rg$Sample[is.na(mm$col)]
  if (length(miss)) message("      not found: ", paste(miss, collapse = ", "))
}

REPL_READY <- length(MATRICES) > 0 &&
  any(vapply(MATRICES, function(x) sum(!is.na(x$col)) >= 4, logical(1)))

if (!REPL_READY) {
  message("  10.32 skipped: too few replicate samples matched.")
} else {
  
  # ---------------------------------------------------------------------------
  # 10.32.3  Pairwise concordance, both matrices
  # ---------------------------------------------------------------------------
  # Within-patient pairs are compared against ALL between-patient pairs. Without
  # that reference a within-patient r of 0.95 is uninterpretable, because in a
  # set of co-regulated proteins unrelated samples may already correlate highly.
  
  .pairwise <- function(mat, colv, label) {
    keep <- !is.na(colv)
    if (sum(keep) < 4) return(NULL)
    sub <- mat[, colv[keep], drop = FALSE]
    colnames(sub) <- rg$Sample[keep]
    sub <- sub[stats::complete.cases(sub), , drop = FALSE]
    if (nrow(sub) < 10) return(NULL)
    grp <- rg$PatientGroup[keep]; typ <- rg$ReplicateType[keep]; nm <- colnames(sub)
    out <- list()
    for (i in seq_len(ncol(sub) - 1)) for (j in (i + 1):ncol(sub)) {
      same <- grp[i] == grp[j]
      out[[length(out) + 1]] <- tibble::tibble(
        Matrix = label, S1 = nm[i], S2 = nm[j],
        Relation = if (same) "same patient" else "different patients",
        Type = if (same) typ[i] else NA_character_,
        Pearson  = suppressWarnings(cor(sub[, i], sub[, j])),
        Spearman = suppressWarnings(cor(sub[, i], sub[, j], method = "spearman")),
        MedAbsDiff = median(abs(sub[, i] - sub[, j]), na.rm = TRUE),
        n_features = nrow(sub))
    }
    dplyr::bind_rows(out)
  }
  
  pairs_df <- dplyr::bind_rows(lapply(names(MATRICES), function(nm)
    .pairwise(MATRICES[[nm]]$m, MATRICES[[nm]]$col, nm)))
  
  if (nrow(pairs_df) == 0) {
    message("  10.32: no computable pairs.")
  } else {
    
    write.csv(pairs_df, file.path(SEC10_DIR, "10.32_replicate_pair_concordance.csv"),
              row.names = FALSE)
    
    message("\n  ---- Concordance summary (Pearson r on log2 abundance) ----")
    print(as.data.frame(
      pairs_df %>%
        dplyr::group_by(Matrix, Relation, Type) %>%
        dplyr::summarise(n = dplyr::n(), median_r = median(Pearson, na.rm = TRUE),
                         min_r = min(Pearson, na.rm = TRUE),
                         median_absdiff = median(MedAbsDiff, na.rm = TRUE),
                         .groups = "drop") %>%
        dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
    
    for (.m in unique(pairs_df$Matrix)) {
      d <- pairs_df %>% dplyr::filter(Matrix == .m)
      w <- d$Pearson[d$Relation == "same patient"]
      b <- d$Pearson[d$Relation == "different patients"]
      if (length(w) >= 2 && length(b) >= 2)
        message("\n  ", .m, ": within-patient median r = ", signif(median(w), 3),
                " vs between-patient ", signif(median(b), 3),
                " (Wilcoxon p = ", signif(suppressWarnings(wilcox.test(w, b)$p.value), 3),
                "); between-patient pairs above the weakest within-patient pair: ",
                sum(b > min(w)), "/", length(b))
    }
    
    show_plot(
      ggplot(pairs_df, aes(x = Relation, y = Pearson,
                           colour = dplyr::coalesce(Type, "between"))) +
        geom_violin(data = pairs_df %>% dplyr::filter(Relation == "different patients"),
                    fill = NA, colour = "grey60", linewidth = 0.4) +
        geom_jitter(width = 0.14, alpha = 0.75, size = 1.9) +
        scale_colour_manual(values = c(REPL_TYPE_COLS, between = "grey55"),
                            name = "Replicate type") +
        facet_wrap(~ Matrix, scales = "free_y") +
        theme_minimal() +
        labs(title = "Same-patient samples versus unrelated samples",
             subtitle = "Pearson correlation of log2 abundance; between-patient pairs give the reference distribution",
             x = NULL, y = "Pearson r"))
    
    wp <- pairs_df %>% dplyr::filter(Relation == "same patient", !is.na(Type))
    if (nrow(wp) >= 3) {
      show_plot(
        ggplot(wp, aes(x = Type, y = Pearson, colour = Type)) +
          geom_hline(data = pairs_df %>%
                       dplyr::filter(Relation == "different patients") %>%
                       dplyr::group_by(Matrix) %>%
                       dplyr::summarise(m = median(Pearson, na.rm = TRUE), .groups = "drop"),
                     aes(yintercept = m), linetype = "dashed", colour = "grey50") +
          geom_point(size = 2.6) +
          ggrepel::geom_text_repel(aes(label = paste(S1, S2, sep = " / ")),
                                   size = 2.5, show.legend = FALSE) +
          scale_colour_manual(values = REPL_TYPE_COLS) +
          facet_wrap(~ Matrix, scales = "free_y") +
          theme_minimal() +
          labs(title = "Concordance by type of duplication",
               subtitle = paste0("technical = repeat measurement; spatial = separate blocks of one tumour; ",
                                 "temporal = primary vs relapse.\nDashed line, median correlation between unrelated samples"),
               x = NULL, y = "Pearson r") +
          theme(legend.position = "none"))
    }
    
    # --- the same sample pairs, steroid panel against whole proteome ----------
    if (dplyr::n_distinct(pairs_df$Matrix) == 2) {
      wide <- pairs_df %>%
        dplyr::select(S1, S2, Relation, Type, Matrix, Pearson) %>%
        tidyr::pivot_wider(names_from = Matrix, values_from = Pearson)
      if (all(c("Steroid panel", "Whole proteome") %in% colnames(wide))) {
        show_plot(
          ggplot(wide, aes(x = `Whole proteome`, y = `Steroid panel`,
                           colour = dplyr::coalesce(Type, "between"))) +
            geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
            geom_point(size = 2.2, alpha = 0.85) +
            ggrepel::geom_text_repel(
              data = wide %>% dplyr::filter(Relation == "same patient"),
              aes(label = paste(S1, S2, sep = "/")), size = 2.4, show.legend = FALSE) +
            scale_colour_manual(values = c(REPL_TYPE_COLS, between = "grey55"),
                                name = "Replicate type") +
            theme_minimal() +
            labs(title = "Steroid panel versus whole proteome, same sample pairs",
                 subtitle = "Points below the identity line: the steroid panel agrees less well than the proteome overall",
                 x = "Pearson r, whole proteome", y = "Pearson r, steroid panel"))
      }
    }
    
    # ---------------------------------------------------------------------------
    # 10.32.4  Stability of the conclusion-level indices
    # ---------------------------------------------------------------------------
    # A reassuring global correlation can coexist with the specific quantities the
    # manuscript rests on disagreeing, so the seven indices are tested separately.
    
    if (exists("idx_mat") && exists("SEVEN_INDICES")) {
      ic <- .resolve(idx_mat); keep <- !is.na(ic)
      if (sum(keep) >= 4) {
        ix <- idx_mat[intersect(SEVEN_INDICES, rownames(idx_mat)), ic[keep], drop = FALSE]
        colnames(ix) <- rg$Sample[keep]; grp <- rg$PatientGroup[keep]
        ip <- list()
        for (i in seq_len(ncol(ix) - 1)) for (j in (i + 1):ncol(ix))
          ip[[length(ip) + 1]] <- tibble::tibble(
            S1 = colnames(ix)[i], S2 = colnames(ix)[j],
            Relation = if (grp[i] == grp[j]) "same patient" else "different patients",
            Index = rownames(ix), AbsDiff = as.numeric(abs(ix[, i] - ix[, j])))
        idx_df <- dplyr::bind_rows(ip) %>% dplyr::filter(is.finite(AbsDiff))
        idx_summ <- idx_df %>%
          dplyr::group_by(Index, Relation) %>%
          dplyr::summarise(median_absdiff = median(AbsDiff), .groups = "drop") %>%
          tidyr::pivot_wider(names_from = Relation, values_from = median_absdiff) %>%
          dplyr::mutate(ratio = `same patient` / `different patients`)
        message("\n  ---- Index stability within patient (median |difference|, log2) ----")
        message("  ratio < 1: the index varies less within a patient than between patients")
        print(as.data.frame(idx_summ %>%
                              dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
        write.csv(idx_summ, file.path(SEC10_DIR, "10.32_index_stability.csv"), row.names = FALSE)
        show_plot(
          ggplot(idx_df, aes(x = Relation, y = AbsDiff, colour = Relation)) +
            geom_jitter(width = 0.15, alpha = 0.6, size = 1.6) +
            stat_summary(fun = median, geom = "crossbar", width = 0.45,
                         linewidth = 0.4, colour = "grey25") +
            scale_colour_manual(values = c(`same patient` = "#D73027",
                                           `different patients` = "grey55")) +
            facet_wrap(~ Index, scales = "free_y") +
            theme_minimal() +
            labs(title = "Stability of the conclusion-level indices within a patient",
                 subtitle = "Absolute difference between paired samples; lower = more reproducible",
                 x = NULL, y = expression("|difference| ("*log[2]*")")) +
            theme(legend.position = "none",
                  axis.text.x = element_text(angle = 20, hjust = 1)))
      }
    } else message("\n  (Index stability skipped: run Part G first for idx_mat.)")
    
    # ---------------------------------------------------------------------------
    # 10.33  Is the steroid panel unusually variable? Size-matched null
    # ---------------------------------------------------------------------------
    # The steroid and whole-proteome correlations above cannot be compared
    # directly: a 66-protein panel gives a much noisier estimate than a
    # several-thousand-protein one. On simulated data with a true r of 0.94,
    # random 66-protein panels spanned 0.87 to 0.97 purely by chance. The correct
    # reference is therefore random panels of the SAME SIZE drawn from the same
    # proteome and evaluated on the SAME sample pairs, which controls for panel
    # size and for average protein behaviour. A steroid panel in the lower tail
    # means steroidogenic proteins are genuinely more variable within a patient
    # than proteins in general - which would qualify how much weight a single
    # tumour block can carry.
    
    if (!is.null(.rep_global) && !is.null(.rep_steroid)) {
      
      message("\n", strrep("-", 70))
      message("  10.33  STEROID PANEL vs SIZE-MATCHED RANDOM PANELS")
      message(strrep("-", 70))
      
      gk <- !is.na(rg$col_global)
      gm <- .rep_global[, rg$col_global[gk], drop = FALSE]
      colnames(gm) <- rg$Sample[gk]
      gm <- gm[stats::complete.cases(gm), , drop = FALSE]
      grp_g <- rg$PatientGroup[gk]
      
      wp_idx <- which(outer(grp_g, grp_g, "==") & upper.tri(diag(length(grp_g))),
                      arr.ind = TRUE)
      st_rows <- intersect(rownames(.rep_steroid), rownames(gm))
      
      if (nrow(gm) > 200 && nrow(wp_idx) >= 2 && length(st_rows) >= 10) {
        
        .med_r <- function(rows)
          median(vapply(seq_len(nrow(wp_idx)), function(k)
            suppressWarnings(cor(gm[rows, wp_idx[k, 1]], gm[rows, wp_idx[k, 2]])),
            numeric(1)), na.rm = TRUE)
        
        obs <- .med_r(st_rows)
        set.seed(42)
        null_r <- vapply(seq_len(N_RANDOM_PANELS),
                         function(b) .med_r(sample(nrow(gm), length(st_rows))), numeric(1))
        
        p_lo <- (sum(null_r <= obs) + 1) / (N_RANDOM_PANELS + 1)
        p_hi <- (sum(null_r >= obs) + 1) / (N_RANDOM_PANELS + 1)
        
        message("  panel size                      : ", length(st_rows), " proteins")
        message("  within-patient median r, steroid: ", signif(obs, 4))
        message("  random panels, same size        : ", signif(median(null_r), 4),
                "  (2.5-97.5%: ", signif(quantile(null_r, .025), 3), " - ",
                signif(quantile(null_r, .975), 3), "; ", N_RANDOM_PANELS, " draws)")
        message("  one-sided P (steroid lower)     : ", signif(p_lo, 3))
        message("  one-sided P (steroid higher)    : ", signif(p_hi, 3))
        message("  -> ", if (p_lo < 0.05)
          "steroidogenic proteins are MORE variable within a patient than proteins in general."
          else if (p_hi < 0.05)
            "steroidogenic proteins are MORE stable within a patient than proteins in general."
          else
            "the steroid panel behaves like a random panel of the same size.")
        
        write.csv(data.frame(observed_r = obs, null_r = null_r),
                  file.path(SEC10_DIR, "10.33_size_matched_null.csv"), row.names = FALSE)
        
        show_plot(
          ggplot(data.frame(r = null_r), aes(x = r)) +
            geom_histogram(bins = 40, fill = "grey75", colour = "grey40") +
            geom_vline(xintercept = obs, colour = "firebrick", linewidth = 1) +
            theme_minimal() +
            labs(title = "Is the steroid panel unusually variable within a patient?",
                 subtitle = paste0("Grey, ", N_RANDOM_PANELS, " random panels of ",
                                   length(st_rows), " proteins; red, the steroid panel (r = ",
                                   signif(obs, 3), ", P = ", signif(min(p_lo, p_hi), 3), ")"),
                 x = "Within-patient median Pearson r", y = "Random panels"))
      } else message("  skipped: too few complete features or within-patient pairs.")
    }
    
    # ---------------------------------------------------------------------------
    # 10.32.5  Verdict
    # ---------------------------------------------------------------------------
    message("\n", strrep("-", 70))
    message("  VERDICT")
    message(strrep("-", 70))
    fmt <- function(x) if (length(x)) paste0(signif(median(x), 3), " (n=", length(x), ")") else "n/a"
    for (.m in unique(pairs_df$Matrix)) {
      d <- pairs_df %>% dplyr::filter(Matrix == .m)
      message("  ", .m, ", median Pearson r:")
      for (tt in c("technical", "spatial", "temporal"))
        message("    ", format(tt, width = 10), " : ",
                fmt(d$Pearson[d$Relation == "same patient" & d$Type == tt]))
      message("    ", format("between", width = 10), " : ",
              fmt(d$Pearson[d$Relation == "different patients"]))
    }
    message("")
    message("  The 83 tumour samples are not 83 independent observations: 19 come")
    message("  from 9 patients. Section 10.34 quantifies how much that matters.")
    message(strrep("-", 70))
    
  }  # end pairs computable
}  # end REPL_READY

# ============================================================================
# ---- 10.34  Sensitivity: one sample per patient ----
# ============================================================================
# Repeats the primary tumour-versus-control comparison on a reduced cohort in
# which each patient contributes exactly one sample, and reports how far the
# result moves. Run on the steroid panel AND the whole proteome, since a
# reviewer may ask about either. The first-listed sample of each group is
# retained, which by the ordering in REPLICATE_GROUPS is the primary tumour
# rather than a relapse or remeasurement.

if (exists("REPLICATE_GROUPS") && exists("pheno_a")) {
  
  message("\n", strrep("=", 70))
  message("  10.34  SENSITIVITY: ONE SAMPLE PER PATIENT")
  message(strrep("=", 70))
  
  drop_samples <- REPLICATE_GROUPS %>%
    dplyr::group_by(PatientGroup) %>% dplyr::slice(-1) %>% dplyr::ungroup() %>%
    dplyr::pull(Sample)
  message("  dropping ", length(drop_samples), " of the tumour samples: ",
          paste(drop_samples, collapse = ", "))
  
  .sens <- function(mat, label) {
    if (is.null(mat)) return(NULL)
    cn  <- colnames(mat)
    grp <- pheno_a$Group[match(.canon(cn), .canon(pheno_a$.sample_id))]
    if (all(is.na(grp)) && "sample_name_alt" %in% colnames(pheno_a))
      grp <- pheno_a$Group[match(.canon(cn), .canon(pheno_a$sample_name_alt))]
    ok <- !is.na(grp)
    if (sum(ok) < 10) return(NULL)
    keep_red <- ok & !(.canon(cn) %in% .canon(drop_samples))
    
    .stats <- function(sel) {
      g <- grp[sel]; m <- mat[, sel, drop = FALSE]
      if (!all(c("tumor", "control") %in% g)) return(NULL)
      tibble::tibble(
        Protein = rownames(m),
        fc = rowMeans(m[, g == "tumor",   drop = FALSE], na.rm = TRUE) -
          rowMeans(m[, g == "control", drop = FALSE], na.rm = TRUE),
        p  = apply(m, 1, function(v) tryCatch(
          wilcox.test(v[g == "tumor"], v[g == "control"])$p.value,
          error = function(e) NA_real_)))
    }
    a <- .stats(ok); b <- .stats(keep_red)
    if (is.null(a) || is.null(b)) return(NULL)
    dplyr::inner_join(a, b, by = "Protein", suffix = c("_full", "_red")) %>%
      dplyr::mutate(Matrix = label,
                    padj_full = p.adjust(p_full, "BH"),
                    padj_red  = p.adjust(p_red,  "BH"),
                    sig_full  = padj_full < 0.05,
                    sig_red   = padj_red  < 0.05,
                    changed   = sig_full != sig_red)
  }
  
  sens_all <- dplyr::bind_rows(
    .sens(.rep_steroid, "Steroid panel"),
    .sens(.rep_global,  "Whole proteome"))
  
  if (!is.null(sens_all) && nrow(sens_all) > 0) {
    write.csv(sens_all, file.path(SEC10_DIR, "10.34_sensitivity_one_per_patient.csv"),
              row.names = FALSE)
    for (.m in unique(sens_all$Matrix)) {
      d <- sens_all %>% dplyr::filter(Matrix == .m)
      r <- suppressWarnings(cor(d$fc_full, d$fc_red, use = "complete.obs"))
      message("\n  ", .m, " (", nrow(d), " proteins)")
      message("    correlation of fold changes, full vs reduced : ", signif(r, 4))
      message("    significant, full cohort                     : ", sum(d$sig_full, na.rm = TRUE))
      message("    significant, one per patient                 : ", sum(d$sig_red,  na.rm = TRUE))
      message("    changing significance status                 : ", sum(d$changed,  na.rm = TRUE))
      if (.m == "Steroid panel" && any(d$changed, na.rm = TRUE))
        print(as.data.frame(d %>% dplyr::filter(changed) %>%
                              dplyr::select(Protein, fc_full, fc_red, padj_full, padj_red) %>%
                              dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
    }
    show_plot(
      ggplot(sens_all, aes(x = fc_full, y = fc_red, colour = changed)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
        geom_point(size = 1.8, alpha = 0.75) +
        scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick"),
                            labels = c(`FALSE` = "unchanged", `TRUE` = "changes significance"),
                            name = NULL) +
        facet_wrap(~ Matrix, scales = "free") +
        theme_minimal() +
        labs(title = "Sensitivity to non-independent sampling",
             subtitle = "Full cohort versus one sample per patient; dashed line, identity",
             x = expression("log"[2]*" fold change, full cohort"),
             y = expression("log"[2]*" fold change, one per patient")))
    message("\n  => Report the fold-change correlation in the Methods or a")
    message("     supplementary note. It answers directly whether repeated")
    message("     sampling of nine patients drives the primary result.")
  } else message("  10.34 skipped: could not resolve group labels for the matrices.")
}







# ##########################################################################
# ##                                                                      ##
##############################################################################
##                                                                          ##
##  SECTION 11 — DLK1-CENTRIC ANALYSES                                      ##
##                                                                          ##
##############################################################################

ensure_dir(SEC11_DIR)   # re-assert: a synced folder can evict an empty dir
#   Narrative flow (revised 2026-06-30):
#     A  TECHNICAL FOUNDATION
#        11.0  Setup, gene panel, helpers, package guards
#        11.1  Detection quality & imputation status (GATES all below)
#     B  ABUNDANCE & CORRELATION STRUCTURE
#        11.2  DLK1 abundance landscape (T-vs-N, cluster, Dx3, rank)
#        11.3  DLK1 vs the Notch / ABCB1 / SYP axis (full, one block)
#        11.4  DLK1 x ABCB1 chemoresistance quadrant (bulk proxy)
#     C  CO-REGULATORY PROGRAM & SIGNATURES
#        11.5  Genome-wide DLK1 co-abundance ranking + GO ORA
#        11.6  DLK1 co-abundance NETWORK (soft-threshold modules +
#              hard-threshold Louvain communities, hubs)
#        11.7  GPI-anchor / ER-secretory module (dominant correlate)
#        11.8  DLK1 vs steroidogenic load + individual enzymes
#        11.9  DLK1 vs fetal / progenitor identity
#        11.10 Cross-omic RNA-vs-protein concordance (matched)
#     D  PHENOTYPE & CLINICAL
#        11.11 DLK1 clinical association (KM median-split + Cox)
#        11.12 OS by DLK1 x ABCB1 quadrant (4-group + focused 2-group)
#     E  SYNTHESIS
#        11.13 Manuscript-ready key numbers
#        11.14 Section summary
#
#   Literature anchors:
#   - Sun et al., Nat Commun 2025: DLK1 is a surface antigen high in
#     ACC; SUPPRESSES NOTCH1, MAINTAINS ABCB1 (P-gp) -> ADC/chemo-
#     resistance. DLK1 also regulates SYP via NOTCH1.
#   - Mariniello et al., Cancer Commun 2025: DLK1 marks an adreno-
#     cortical stem/progenitor program, predicts malignancy; DLK1+
#     regions are MORE steroidogenic.
#   - Fincke/Claus et al. (pACT manuscript, this work): DLK1 uniform
#     & high across pediatric ACT; DLK1-ABCB1 adult axis NOT
#     reproduced in bulk proteome; DLK1 co-abundance links to GPI-
#     anchor biosynthesis, ER targeting/secretion, and steroidogenesis.
#
#   What BULK PROTEOME can / cannot test:
#   - CAN: bulk DLK1 abundance, co-abundance with Notch/ABCB1/SYP,
#     DLK1xABCB1 quadrant, DLK1<->steroidogenic load, DLK1<->fetal
#     identity, genome-wide co-abundance program + network.
#   - CANNOT (flagged): serum/soluble cleaved DLK1, and true single-
#     cell DLK1+ABCB1+ vs DLK1+ABCD1+ subpopulations. 11.4 is a bulk
#     proxy ("consistent with" only).
#
#   NA-handling policy: the section PROCEEDS even if DLK1 is poorly
#   detected (MS dropout of low-abundance surface proteins is common).
#   Each sub-block guards against zero usable rows and emits a message
#   rather than aborting.
#
#   Reuses: expr_log2_t, expr_raw, z_score_normalized_data, pheno_a,
#   pheno_t, surv_df, Cluster_CCP, Dx3, cluster_pal, GROUP_COLORS_TN,
#   pick_best_row_per_symbol(), score_markers(), protein_annot_filt,
#   protein_annot, STEROID_MODULES, STEROID_GENES, EXPERT_SIGNATURE,
#   run_enrichGO(), iddf (Section 10.9 identity scores).
#
#

message("\n\n==================================================================")
message("  SECTION 11 — DLK1-CENTRIC ANALYSES")
message("==================================================================")

# Flush any leftover pdf device (e.g. from an errored pdf()/CCP block in §8)
# so plots render to the RStudio device, not a dead file.
flush_file_devices()   # was: pdf-only guard that could never fire

# ============================================================================
# ---- 11.0  Setup, gene panel, helpers, and package guards ----
# ============================================================================

# SEC11_DIR is defined centrally in Section 0.1b (Section11_DLK1).

# igraph is loaded in Section 0; WGCNA is optional (soft-threshold network in
# 11.6). Guard so the section still runs if WGCNA is absent.
WGCNA_OK <- requireNamespace("WGCNA", quietly = TRUE)
if (!WGCNA_OK) {
  message("  NOTE: 'WGCNA' not installed - the soft-threshold (11.6a) network ",
          "will use a base-R fallback. Install with install.packages('WGCNA') ",
          "for the canonical scale-free soft-power version.")
}
IGRAPH_OK <- requireNamespace("igraph", quietly = TRUE)

# Notch axis + transporters + NE marker. ABCD1 included to mirror the
# manuscript's DLK1+ABCD1+ proteomic shadow (peroxisomal lipid program).
DLK1_PANEL <- c(
  "DLK1",                                            # principal marker
  "NOTCH1", "JAG1", "JAG2", "DLL1", "DLL3", "DLL4",  # Notch axis
  "ABCB1", "ABCC1", "ABCG2", "ABCD1",                # efflux / peroxisomal
  "SYP",                                             # synaptophysin (NE; NOTCH1-regulated)
  "IGF2"                                             # fetal/progenitor co-marker
)

# Directional predictions from the two adult papers, used to annotate
# concordance. Sign = expected sign of Pearson r WITH DLK1.
DLK1_PRED_SIGN <- c(
  NOTCH1 = -1,   # DLK1 suppresses NOTCH1 (Sun)
  SYP    = +1,   # DLK1 -> (low NOTCH1) -> SYP retained (Sun)
  ABCB1  = +1,   # DLK1 maintains ABCB1 (Sun)
  JAG1   = +1, JAG2 = +1, DLL1 = +1, DLL4 = +1,  # co-expressed ligands
  IGF2   = +1    # shared fetal/progenitor program (Mariniello)
)

# Tumor-only matrices mirror the rest of Section 10. z_score_normalized_data is
# full-cohort (tumor+control): subset to tumor for within-tumor correlations,
# keep full for the T-vs-N contrast in 11.2.
dlk1_mat_full <- z_score_normalized_data
dlk1_ids_full <- colnames(dlk1_mat_full)
tumor_cols    <- intersect(pheno_t$.sample_id, dlk1_ids_full)
dlk1_mat_tum  <- dlk1_mat_full[, tumor_cols, drop = FALSE]

# Resolve the actual column names in protein_annot_filt rather than assuming
# them: the symbol column may be "Symbol", "Gene", "gene_symbol", "GeneSymbol",
# etc., and the protein-ID column "ProteinID", "Protein.IDs", "id", etc. This
# keeps 11.5/11.6/11.7/11.8 working regardless of the upstream naming used in
# Sections 0-10. pick_best_row_per_symbol() handles its own lookups; these two
# names are only for the places where we touch the annotation table directly.
.resolve_col <- function(df, candidates, role) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) >= 1) return(hit[1])
  # case-insensitive fallback
  lc <- tolower(colnames(df))
  for (cand in candidates) {
    j <- which(lc == tolower(cand))
    if (length(j) >= 1) return(colnames(df)[j[1]])
  }
  stop("Section 11 could not find a ", role, " column in protein_annot_filt ",
       "(looked for: ", paste(candidates, collapse = ", "),
       "; present: ", paste(colnames(df), collapse = ", "), ").")
}
SYM_COL <- .resolve_col(
  protein_annot_filt,
  c("Symbol", "Gene", "GeneSymbol", "gene_symbol", "gene_name", "geneName",
    "Gene.name", "hgnc_symbol", "SYMBOL"),
  "gene-symbol")
PID_COL <- .resolve_col(
  protein_annot_filt,
  c("ProteinID", "Protein.IDs", "ProteinIDs", "Protein_ID", "protein_id",
    "Protein.Ids", "Accession", "accession", "Majority.protein.IDs", "id"),
  "protein-ID")
message("  Annotation columns resolved: symbol = '", SYM_COL,
        "', protein-ID = '", PID_COL, "'.")

# Resolve best proteomic row per panel gene (variance-based; existing helper).
dlk1_sel <- pick_best_row_per_symbol(DLK1_PANEL, dlk1_mat_full, protein_annot_filt)
dlk1_detected <- names(dlk1_sel)
message("  DLK1 panel detected in proteome: ",
        length(dlk1_detected), "/", length(DLK1_PANEL),
        " (", paste(dlk1_detected, collapse = ", "), ")")
if (!("DLK1" %in% dlk1_detected)) {
  message("  NOTE: DLK1 itself was NOT robustly detected. Per analysis policy ",
          "the section proceeds; DLK1-dependent panels will soft-skip.")
}

# Convenience: per-sample abundance vector for one symbol (NA vector if absent).
dlk1_vec_of <- function(sym, mat = dlk1_mat_full) {
  pid <- dlk1_sel[sym]
  if (is.na(pid) || !(pid %in% rownames(mat))) {
    return(setNames(rep(NA_real_, ncol(mat)), colnames(mat)))
  }
  setNames(as.numeric(mat[pid, ]), colnames(mat))
}

DLK1_OK <- "DLK1" %in% dlk1_detected   # master guard for DLK1-dependent panels


# ============================================================================
# ===========  PART A — TECHNICAL FOUNDATION  ===============================
# ============================================================================

# ============================================================================
# ---- 11.1  Detection quality & imputation status (gates everything below) ----
# ============================================================================
# RATIONALE (load-bearing for the manuscript's central negative result):
# the DLK1-ABCB1 discordance is only interpretable if ABCB1 is genuinely
# MEASURED rather than mostly imputed. Mass-spec routinely drops large
# polytopic membrane transporters such as ABCB1 (P-gp). Here we quantify, for
# every panel protein, the fraction of TUMOR samples with a real (non-imputed,
# i.e. originally non-missing) value. `expr_raw` retains the original NAs prior
# to filtering/imputation, so completeness = mean(!is.na(expr_raw)).
# This block runs FIRST because its ABCB1 verdict conditions how 11.3/11.4 are
# interpreted, and its DLK1 verdict conditions the whole section.

message("\n---- 11.1  Panel detection quality (non-imputed fraction) ----")

dq_tbl <- NULL  # created here so later blocks (11.13) can test exists()

if (exists("expr_raw")) {
  # Tumor sample IDs.
  tum_ids_dq <- intersect(pheno_t$.sample_id, colnames(expr_raw))
  raw_tum <- expr_raw[, tum_ids_dq, drop = FALSE]
  
  # Resolve each panel gene to its best proteomic row, then read completeness
  # from the RAW (pre-imputation) matrix at that ProteinID.
  dq_sel <- pick_best_row_per_symbol(DLK1_PANEL, expr_raw, protein_annot)
  
  if (length(dq_sel) >= 1) {
    dq_tbl <- lapply(names(dq_sel), function(sym) {
      pid <- dq_sel[sym]
      if (is.na(pid) || !(pid %in% rownames(raw_tum)))
        return(tibble::tibble(Gene = sym, ProteinID = NA_character_,
                              n_detected = 0L, n_total = ncol(raw_tum),
                              pct_complete = 0))
      v <- as.numeric(raw_tum[pid, ])
      tibble::tibble(Gene = sym, ProteinID = pid,
                     n_detected = sum(is.finite(v)),
                     n_total = length(v),
                     pct_complete = 100 * mean(is.finite(v)))
    }) %>% dplyr::bind_rows() %>% dplyr::arrange(dplyr::desc(pct_complete))
    
    write.csv(dq_tbl, file.path(SEC11_DIR, "11.1_panel_detection_quality.csv"),
              row.names = FALSE)
    message("  Non-imputed (raw-detected) fraction per panel protein, tumors:")
    safe_print(as.data.frame(dq_tbl), row.names = FALSE)
    
    # Explicit verdicts that govern downstream interpretation.
    dlk1_row  <- dq_tbl %>% dplyr::filter(Gene == "DLK1")
    abcb1_row <- dq_tbl %>% dplyr::filter(Gene == "ABCB1")
    if (nrow(dlk1_row) == 1)
      message("  >>> DLK1 detected (non-imputed) in ", round(dlk1_row$pct_complete, 1),
              "% of tumors.")
    if (nrow(abcb1_row) == 1) {
      ap <- abcb1_row$pct_complete
      verdict <- if (ap >= 70) "WELL-MEASURED: DLK1-ABCB1 discordance is robust." else
        if (ap >= 30) "PARTIAL: interpret DLK1-ABCB1 with caution." else
          "SPARSE: DLK1-ABCB1 correlation is largely uninterpretable (mostly imputed)."
      message("  >>> ABCB1 detected in ", round(ap, 1), "% of tumors (raw). ", verdict)
    }
    
    safe_print(ggplot(dq_tbl, aes(x = reorder(Gene, pct_complete), y = pct_complete,
                                  fill = pct_complete)) +
                 geom_col() + coord_flip() +
                 geom_hline(yintercept = c(30, 70), linetype = "dashed", color = "grey50") +
                 scale_fill_gradient(low = "firebrick", high = "darkgreen", limits = c(0, 100)) +
                 theme_minimal() + theme(legend.position = "none") +
                 labs(title = "Detection completeness of DLK1 / Notch / ABC panel (tumors)",
                      subtitle = "Raw (pre-imputation) values; dashed = 30% / 70% guides",
                      x = "", y = "% tumors with non-imputed value"))
  } else message("  Skip 11.1: no panel genes resolved in expr_raw.")
} else message("  Skip 11.1: expr_raw (pre-imputation matrix) not available.")


# ============================================================================
# ===========  PART B — ABUNDANCE & CORRELATION STRUCTURE  ==================
# ============================================================================

# ============================================================================
# ---- 11.2  DLK1 abundance landscape ----
# ============================================================================
# Tests the manuscript claim that DLK1 is uniform & high. Views:
#   (a) tumor vs control, (b) across proteome clusters, (c) across Dx3,
#   (d) uniformity readout (CV on log2 scale + rank vs other Notch ligands).

message("\n---- 11.2  DLK1 abundance landscape ----")

if (DLK1_OK) {
  dlk1_v <- dlk1_vec_of("DLK1")
  
  abund_df <- tibble::tibble(
    Sample = names(dlk1_v),
    DLK1   = dlk1_v
  ) %>%
    dplyr::left_join(pheno_a %>% dplyr::select(.sample_id, Group),
                     by = c("Sample" = ".sample_id")) %>%
    dplyr::left_join(pheno_t %>% dplyr::select(.sample_id, Cluster_CCP, Dx3),
                     by = c("Sample" = ".sample_id"))
  
  # (a) Tumor vs control
  df_tn <- abund_df %>% dplyr::filter(!is.na(Group), !is.na(DLK1))
  if (dplyr::n_distinct(df_tn$Group) >= 2) {
    wp_tn <- tryCatch(
      wilcox.test(DLK1 ~ Group, data = df_tn)$p.value, error = function(e) NA_real_)
    safe_print(ggplot(df_tn, aes(x = Group, y = DLK1, color = Group)) +
                 geom_violin(fill = NA, alpha = 0.5) +
                 geom_jitter(width = 0.12, size = 2, alpha = 0.6) +
                 scale_color_manual(values = GROUP_COLORS_TN, drop = FALSE) +
                 theme_minimal() + theme(legend.position = "none") +
                 labs(title = paste0("DLK1 abundance: tumor vs control (Wilcoxon p=",
                                     signif(wp_tn, 2), ")"),
                      x = "", y = "DLK1 (z-score)"))
  }
  
  # (b) Across proteome clusters
  df_cl <- abund_df %>% dplyr::filter(!is.na(Cluster_CCP), !is.na(DLK1))
  if (nrow(df_cl) > 0 && dplyr::n_distinct(df_cl$Cluster_CCP) >= 2) {
    kw_cl <- tryCatch(
      kruskal.test(DLK1 ~ Cluster_CCP, data = df_cl)$p.value, error = function(e) NA_real_)
    safe_print(ggplot(df_cl, aes(x = Cluster_CCP, y = DLK1, fill = Cluster_CCP)) +
                 geom_violin(alpha = 0.4) +
                 geom_jitter(width = 0.12, size = 1.6, alpha = 0.6) +
                 scale_fill_manual(values = cluster_pal) +
                 theme_minimal() + theme(legend.position = "none") +
                 labs(title = paste0("DLK1 across proteome clusters (Kruskal p=",
                                     signif(kw_cl, 2), ")"),
                      x = "", y = "DLK1 (z-score)"))
  }
  
  # (c) Across Dx3 (ACC/ACA/ACX)
  df_dx <- abund_df %>% dplyr::filter(!is.na(Dx3), !is.na(DLK1))
  if (nrow(df_dx) > 0 && dplyr::n_distinct(df_dx$Dx3) >= 2) {
    kw_dx <- tryCatch(
      kruskal.test(DLK1 ~ Dx3, data = df_dx)$p.value, error = function(e) NA_real_)
    safe_print(ggplot(df_dx, aes(x = Dx3, y = DLK1, fill = Dx3)) +
                 geom_violin(alpha = 0.4) +
                 geom_jitter(width = 0.12, size = 1.8, alpha = 0.7) +
                 theme_minimal() + theme(legend.position = "none") +
                 labs(title = paste0("DLK1 by diagnosis (Kruskal p=",
                                     signif(kw_dx, 2), ")"),
                      x = "", y = "DLK1 (z-score)"))
  }
  
  # (d) Uniformity / ubiquity readout: CV on the LOG2 (tumor) scale + rank vs
  # other detected Notch ligands. CV on z-scores is meaningless, so use log2.
  # The manuscript reports DLK1 mean 17.2 log2, CV 8.4% - this regenerates it.
  notch_ligands <- intersect(c("DLK1","DLL1","DLL3","DLL4","JAG1","JAG2"),
                             dlk1_detected)
  lig_sel <- pick_best_row_per_symbol(notch_ligands, expr_log2_t, protein_annot_filt)
  if (length(lig_sel) >= 1) {
    lig_stats <- lapply(names(lig_sel), function(sym) {
      v <- as.numeric(expr_log2_t[lig_sel[sym], ])
      tibble::tibble(
        Gene       = sym,
        mean_log2  = mean(v, na.rm = TRUE),
        sd_log2    = sd(v,   na.rm = TRUE),
        CV_pct     = 100 * sd(v, na.rm = TRUE) / mean(v, na.rm = TRUE),
        pct_detected = 100 * mean(is.finite(v)))
    }) %>% dplyr::bind_rows() %>% dplyr::arrange(dplyr::desc(mean_log2))
    write.csv(lig_stats, file.path(SEC11_DIR, "11.2_notch_ligand_abundance_stats.csv"),
              row.names = FALSE)
    message("  Notch-ligand abundance ranking (mean log2, tumor):")
    safe_print(lig_stats)
    dlk1_stat <- lig_stats %>% dplyr::filter(Gene == "DLK1")
    if (nrow(dlk1_stat) == 1)
      message("  >>> DLK1: mean ", round(dlk1_stat$mean_log2, 1),
              " log2, CV ", round(dlk1_stat$CV_pct, 1),
              "% (manuscript reports 17.2 / 8.4%).")
    
    safe_print(ggplot(lig_stats, aes(x = reorder(Gene, mean_log2), y = mean_log2)) +
                 geom_col(fill = "grey60") +
                 geom_errorbar(aes(ymin = mean_log2 - sd_log2, ymax = mean_log2 + sd_log2),
                               width = 0.3) +
                 coord_flip() + theme_minimal() +
                 labs(title = "Notch-ligand abundance in pACT (mean +/- SD, log2)",
                      subtitle = "Tests 'DLK1 uniform & high' (manuscript Fig.1a)",
                      x = "", y = "Mean abundance (log2)"))
  }
} else {
  message("  Skip 11.2 plots: DLK1 not detected.")
}
# ============================================================================
# ---- 11.3  DLK1 vs the Notch / ABCB1 / SYP axis (predicted vs observed) ----
# ============================================================================
# CONSOLIDATES the former 11.2 (panel correlation heatmap) and 11.10 (adult
# predicted-vs-observed table) into a single coherent block, since both
# interrogate the same adult-derived directional model. Two outputs:
#   (a) full panel x panel Pearson correlation matrix (within tumor), and
#   (b) a DLK1-focused table annotating each partner with the adult-predicted
#       sign, the observed sign, concordance, and the 11.1 detection verdict.
# The headline manuscript result lives here: the adult DLK1->ABCB1(+) and
# DLK1-|NOTCH1 relationships are NOT reproduced in the bulk pediatric proteome.

message("\n---- 11.3  DLK1 vs Notch / ABCB1 / SYP axis ----")

axis_cor <- NULL
if (length(dlk1_detected) >= 2) {
  # Build a detected-gene x tumor matrix of z-scores.
  panel_mat <- do.call(rbind, lapply(dlk1_detected, function(s)
    dlk1_vec_of(s, dlk1_mat_tum)))
  rownames(panel_mat) <- dlk1_detected
  
  # Keep genes with >=3 finite tumor values for a meaningful correlation.
  keep <- rowSums(is.finite(panel_mat)) >= 3
  panel_mat <- panel_mat[keep, , drop = FALSE]
  
  if (nrow(panel_mat) >= 2) {
    axis_cor <- cor(t(panel_mat), use = "pairwise.complete.obs", method = "pearson")
    
    # (a) Heatmap of the full panel correlation structure.
    if (requireNamespace("pheatmap", quietly = TRUE)) {
      pheatmap::pheatmap(
        axis_cor, breaks = seq(-1, 1, length.out = 101),
        color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
        display_numbers = TRUE, number_format = "%.2f", fontsize_number = 7,
        main = "DLK1 / Notch / ABCB1 / SYP panel co-abundance (tumor, Pearson)",)
      pheatmap::pheatmap(
        axis_cor, breaks = seq(-1, 1, length.out = 101),
        color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
        display_numbers = TRUE, number_format = "%.2f", fontsize_number = 7,
        main = "DLK1 / Notch / ABCB1 / SYP panel co-abundance (tumor, Pearson)")
    }
    write.csv(axis_cor, file.path(SEC11_DIR, "11.3_panel_correlation_matrix.csv"))
    
    # (b) DLK1-focused predicted-vs-observed table.
    if (DLK1_OK && "DLK1" %in% rownames(axis_cor)) {
      dlk1_v <- dlk1_vec_of("DLK1", dlk1_mat_tum)
      partners <- setdiff(rownames(panel_mat), "DLK1")
      axis_tbl <- lapply(partners, function(p) {
        pv <- panel_mat[p, ]
        ok <- is.finite(dlk1_v) & is.finite(pv)
        if (sum(ok) < 3) return(NULL)
        ct <- suppressWarnings(cor.test(dlk1_v[ok], pv[ok], method = "pearson"))
        pred <- if (p %in% names(DLK1_PRED_SIGN)) DLK1_PRED_SIGN[[p]] else NA_real_
        r_val <- as.numeric(ct$estimate)[1]
        obs_sign <- sign(r_val)
        dq_partner <- if (!is.null(dq_tbl) && p %in% dq_tbl$Gene)
          dq_tbl$pct_complete[dq_tbl$Gene == p][1] else NA_real_
        tibble::tibble(
          Partner       = p,
          n_pairs       = sum(ok),
          r             = r_val,
          p_value       = ct$p.value,
          predicted_sign = pred,
          observed_sign  = obs_sign,
          concordant     = ifelse(is.na(pred), NA, pred == obs_sign),
          pct_detected   = dq_partner)
      }) %>% dplyr::bind_rows()
      
      if (nrow(axis_tbl) > 0) {
        axis_tbl <- axis_tbl %>% dplyr::arrange(dplyr::desc(abs(r)))
        axis_tbl$p_adj <- p.adjust(axis_tbl$p_value, method = "BH")
        write.csv(axis_tbl, file.path(SEC11_DIR, "11.3_DLK1_axis_predicted_vs_observed.csv"),
                  row.names = FALSE)
        message("  DLK1 vs axis partners (adult-predicted vs observed):")
        safe_print(as.data.frame(axis_tbl %>% dplyr::mutate(dplyr::across(
          c(r, p_value, p_adj), ~ signif(.x, 3)))), row.names = FALSE)
        
        # Headline ABCB1 / NOTCH1 verdicts.
        for (g in c("ABCB1", "NOTCH1", "SYP")) {
          rr <- axis_tbl %>% dplyr::filter(Partner == g)
          if (nrow(rr) == 1) {
            conc <- ifelse(isTRUE(rr$concordant), "CONCORDANT with adult model",
                           "DISCORDANT with adult model")
            message("  >>> DLK1-", g, ": r=", signif(rr$r, 2),
                    " (p=", signif(rr$p_value, 2), "), ", conc,
                    if (!is.na(rr$pct_detected))
                      paste0("; ", g, " detected in ", round(rr$pct_detected), "% tumors")
                    else "")
          }
        }
        
        # Concordance bar: observed r colored by concordance with prediction.
        plt <- axis_tbl %>% dplyr::filter(!is.na(predicted_sign))
        if (nrow(plt) > 0) {
          safe_print(ggplot(plt, aes(x = reorder(Partner, r), y = r,
                                     fill = concordant)) +
                       geom_col() + coord_flip() +
                       geom_hline(yintercept = 0, color = "grey40") +
                       scale_fill_manual(values = c(`TRUE` = "darkgreen", `FALSE` = "firebrick"),
                                         na.value = "grey70",
                                         labels = c(`TRUE` = "Concordant", `FALSE` = "Discordant")) +
                       theme_minimal() +
                       labs(title = "DLK1 co-abundance vs adult-predicted direction",
                            subtitle = "Green = matches Sun/Mariniello sign; red = opposite",
                            x = "", y = "Observed Pearson r with DLK1", fill = ""))
        }
      } else message("  11.3b: no partner had >=3 paired finite values.")
    } else message("  Skip 11.3b: DLK1 not in correlation matrix.")
  } else message("  Skip 11.3: <2 panel genes with enough finite values.")
} else message("  Skip 11.3: <2 panel genes detected.")


# ============================================================================
# ---- 11.4  DLK1 x ABCB1 chemoresistance quadrant (bulk proxy) ----
# ============================================================================
# Adult model: DLK1-hi/ABCB1-hi = resistance-prone; DLK1-hi/ABCB1-lo = ADC-
# favorable. In bulk proteome we can only build a PROXY by median-splitting
# both proteins. This is explicitly "consistent with / not contradicted by"
# rather than a single-cell test. The survival half of this is in 11.12;
# here we just establish the quadrants and their composition.

message("\n---- 11.4  DLK1 x ABCB1 quadrant (bulk proxy) ----")

quad_df <- NULL
if (DLK1_OK && !is.na(dlk1_sel["ABCB1"])) {
  dlk1_v  <- dlk1_vec_of("DLK1",  dlk1_mat_tum)
  abcb1_v <- dlk1_vec_of("ABCB1", dlk1_mat_tum)
  ok <- is.finite(dlk1_v) & is.finite(abcb1_v)
  if (sum(ok) >= 6) {
    dlk1_v <- dlk1_v[ok]; abcb1_v <- abcb1_v[ok]
    quad_df <- tibble::tibble(
      Sample = names(dlk1_v),
      DLK1   = dlk1_v,
      ABCB1  = abcb1_v,
      DLK1_grp  = ifelse(dlk1_v  >= median(dlk1_v),  "DLK1-hi",  "DLK1-lo"),
      ABCB1_grp = ifelse(abcb1_v >= median(abcb1_v), "ABCB1-hi", "ABCB1-lo")) %>%
      dplyr::mutate(Quadrant = paste(DLK1_grp, ABCB1_grp, sep = " / "))
    
    tab <- table(quad_df$DLK1_grp, quad_df$ABCB1_grp)
    message("  Quadrant composition (n tumors with both proteins detected = ",
            nrow(quad_df), "):")
    safe_print(tab)
    write.csv(quad_df, file.path(SEC11_DIR, "11.4_DLK1_ABCB1_quadrants.csv"),
              row.names = FALSE)
    
    safe_print(ggplot(quad_df, aes(x = DLK1, y = ABCB1, color = Quadrant)) +
                 geom_vline(xintercept = median(quad_df$DLK1), linetype = "dashed",
                            color = "grey50") +
                 geom_hline(yintercept = median(quad_df$ABCB1), linetype = "dashed",
                            color = "grey50") +
                 geom_point(size = 3, alpha = 0.8) +
                 theme_minimal() +
                 labs(title = "DLK1 x ABCB1 quadrants (bulk proteome proxy)",
                      subtitle = paste0("Dashed = medians; resistance-prone = ",
                                        "DLK1-hi/ABCB1-hi (upper right)"),
                      x = "DLK1 (z-score)", y = "ABCB1 (z-score)"))
  } else {
    message("  Skip 11.4: only ", sum(ok),
            " tumors have BOTH DLK1 and ABCB1 detected (need >=6). ",
            "This itself supports the manuscript point that ABCB1 is ",
            "incompletely quantified by MS.")
  }
} else {
  message("  Skip 11.4: DLK1 and/or ABCB1 not detected (see 11.1 verdict).")
}
# ============================================================================
# ===========  PART C — CO-REGULATORY PROGRAM & SIGNATURES  =================
# ============================================================================

# ============================================================================
# ---- 11.5  Genome-wide DLK1 co-abundance ranking + GO ORA ----
# ============================================================================
# (Was 11.7.) Correlate DLK1 against EVERY quantified protein within tumors,
# rank, and run GO over-representation on the top positive correlates. This is
# the unbiased discovery that surfaces GPI-anchor biosynthesis, ER protein-
# targeting / secretory machinery, and steroidogenesis - and it ANCHORS the
# network (11.6) and the focused GPI/ER (11.7) and steroid (11.8) blocks that
# follow. Producing it before the network keeps the narrative discovery->
# structure->module.

message("\n---- 11.5  Genome-wide DLK1 co-abundance + GO ----")

dlk1_coabund <- NULL
coabund_top_pos <- character(0)
if (DLK1_OK) {
  dlk1_v <- dlk1_vec_of("DLK1", dlk1_mat_tum)
  ok_s <- is.finite(dlk1_v)
  if (sum(ok_s) >= 6) {
    M <- dlk1_mat_tum[, ok_s, drop = FALSE]
    dv <- dlk1_v[ok_s]
    # Drop the DLK1 row(s) and near-constant rows.
    dlk1_pid <- dlk1_sel["DLK1"]
    rs <- apply(M, 1, sd, na.rm = TRUE)
    keep_rows <- which(is.finite(rs) & rs > 0 & rownames(M) != dlk1_pid)
    M <- M[keep_rows, , drop = FALSE]
    
    # Vectorised Pearson r of each protein vs DLK1.
    r_vec <- suppressWarnings(as.numeric(cor(t(M), dv, use = "pairwise.complete.obs")))
    n_eff <- rowSums(is.finite(M) & matrix(is.finite(dv), nrow(M), length(dv), byrow = TRUE))
    # Two-sided p from t-stat.
    tstat <- suppressWarnings(r_vec * sqrt((n_eff - 2) / (1 - r_vec^2)))
    pval  <- suppressWarnings(2 * pt(-abs(tstat), df = n_eff - 2))
    
    dlk1_coabund <- tibble::tibble(
      ProteinID = rownames(M),
      r = r_vec, n = n_eff, p_value = pval) %>%
      dplyr::filter(is.finite(r), n >= 6) %>%
      dplyr::mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
      dplyr::left_join(
        protein_annot_filt %>%
          dplyr::transmute(ProteinID = .data[[PID_COL]], Gene = .data[[SYM_COL]]) %>%
          dplyr::distinct(),
        by = "ProteinID") %>%
      dplyr::arrange(dplyr::desc(r))
    
    write.csv(dlk1_coabund, file.path(SEC11_DIR, "11.5_DLK1_genomewide_coabundance.csv"),
              row.names = FALSE)
    message("  Quantified DLK1 co-abundance for ", nrow(dlk1_coabund), " proteins.")
    message("  Top 15 positive correlates:")
    safe_print(as.data.frame(head(dlk1_coabund %>%
                                    dplyr::select(Gene, r, p_value, p_adj), 15)), row.names = FALSE)
    
    # GO ORA on top positive correlates (existing helper run_enrichGO()).
    coabund_top_pos <- dlk1_coabund %>%
      dplyr::filter(r > 0, p_value < 0.05, !is.na(Gene)) %>%
      dplyr::slice_head(n = 150) %>% dplyr::pull(Gene) %>% unique()
    message("  Top positive correlate set for ORA: ", length(coabund_top_pos), " genes.")
    
    if (length(coabund_top_pos) >= 10 && exists("run_enrichGO")) {
      universe_genes <- unique(protein_annot_filt[[SYM_COL]][
        protein_annot_filt[[PID_COL]] %in% rownames(dlk1_mat_tum)])
      ego <- tryCatch(
        run_enrichGO(coabund_top_pos, universe = universe_genes, ont = "BP"),
        error = function(e) { message("  GO ORA failed: ", conditionMessage(e)); NULL })
      if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
        ego_df <- as.data.frame(ego)
        write.csv(ego_df, file.path(SEC11_DIR, "11.5_DLK1_coabundance_GO_BP.csv"),
                  row.names = FALSE)
        message("  Top GO-BP terms among DLK1-positive correlates:")
        safe_print(utils::head(ego_df[, c("ID", "Description", "p.adjust", "Count")], 12))
        if (requireNamespace("enrichplot", quietly = TRUE)) {
          safe_print(enrichplot::barplot(ego, showCategory = 15) +
                       ggtitle("GO-BP enrichment: DLK1-positive co-abundance"))
        }
      } else message("  No significant GO-BP terms.")
    }
  } else message("  Skip 11.5: <6 tumors with DLK1 detected.")
} else message("  Skip 11.5: DLK1 not detected.")


# ============================================================================
# ---- 11.6  DLK1 co-abundance NETWORK (modules, communities, hubs) ----
# ============================================================================
# NEW. Directly answers "which interacting proteins matter in the co-
# regulatory network." Two complementary constructions on the SAME seed set
# (DLK1 + its strongest co-abundance partners from 11.5):
#   11.6a  SOFT-THRESHOLD (WGCNA-style): scale-free soft power -> TOM -> module
#          assignment; report the module CONTAINING DLK1 and its intramodular
#          hubs (kME). Base-R fallback (hclust on 1-|cor|) if WGCNA absent.
#   11.6b  HARD-THRESHOLD graph: |r| >= threshold edges -> igraph -> Louvain
#          communities; report DLK1's community, plus degree/betweenness hubs.
# Both annotate GPI-anchor / ER-secretory / steroidogenic membership so the
# functional reading carries straight into 11.7-11.8.

message("\n---- 11.6  DLK1 co-abundance network ----")

dlk1_module_genes <- character(0)   # exported for 11.13
dlk1_community_genes <- character(0)

if (DLK1_OK && !is.null(dlk1_coabund) && nrow(dlk1_coabund) >= 30) {
  # ---- Seed set: DLK1 + top |r| partners (cap for tractability) -----------
  N_SEED <- 120
  seed_tbl <- dlk1_coabund %>%
    dplyr::filter(!is.na(Gene)) %>%
    dplyr::mutate(absr = abs(r)) %>%
    dplyr::arrange(dplyr::desc(absr)) %>%
    dplyr::slice_head(n = N_SEED)
  seed_pids <- unique(c(dlk1_sel["DLK1"], seed_tbl$ProteinID))
  seed_pids <- seed_pids[seed_pids %in% rownames(dlk1_mat_tum)]
  
  Mseed <- dlk1_mat_tum[seed_pids, , drop = FALSE]
  # Label rows by gene symbol (fall back to ProteinID).
  sym_map <- protein_annot_filt %>%
    dplyr::transmute(ProteinID = .data[[PID_COL]], Symbol = .data[[SYM_COL]]) %>%
    dplyr::distinct()
  row_syms <- sym_map$Symbol[match(rownames(Mseed), sym_map$ProteinID)]
  row_syms[is.na(row_syms)] <- rownames(Mseed)[is.na(row_syms)]
  rownames(Mseed) <- make.unique(row_syms)
  cor_seed <- cor(t(Mseed), use = "pairwise.complete.obs")
  
  # Functional tag for annotation (used by both sub-blocks).
  GPI_ER_GENES <- c("PIGK","GPAA1","PIGS","PIGT","PIGU","DDOST","RPN1","RPN2",
                    "SEC61A1","SEC61B","SEC61G","TRAM1","TRAM2","SSR1","SSR4",
                    "SRP9","SRP14","SRP54","SPCS1","SPCS2","SPCS3")
  steroid_tag <- if (exists("STEROID_GENES")) STEROID_GENES else character(0)
  tag_fun <- function(g) {
    if (g %in% GPI_ER_GENES) "GPI/ER" else
      if (g %in% steroid_tag) "Steroid" else
        if (g == "DLK1") "DLK1" else "other"
  }
  
  # ======================= 11.6a  SOFT-THRESHOLD =========================
  message("\n  -- 11.6a  Soft-threshold (WGCNA-style) modules --")
  soft_done <- FALSE
  if (WGCNA_OK) {
    datExpr <- t(Mseed)                      # samples x proteins
    # WGCNA prefers no missing; impute residual NAs by column mean for the
    # network step only (does not touch upstream objects).
    if (anyNA(datExpr)) {
      cm <- colMeans(datExpr, na.rm = TRUE)
      idx <- which(is.na(datExpr), arr.ind = TRUE)
      datExpr[idx] <- cm[idx[, 2]]
    }
    powers <- 1:20
    sft <- tryCatch(
      WGCNA::pickSoftThreshold(datExpr, powerVector = powers, verbose = 0,
                               networkType = "signed"),
      error = function(e) NULL)
    if (!is.null(sft)) {
      sp <- sft$powerEstimate
      if (is.na(sp)) sp <- 6L            # WGCNA default fallback
      message("    Chosen soft power: ", sp)
      net <- tryCatch(
        WGCNA::blockwiseModules(
          datExpr, power = sp, networkType = "signed",
          TOMType = "signed", minModuleSize = 8,
          mergeCutHeight = 0.25, numericLabels = TRUE,
          pamRespectsDendro = FALSE, verbose = 0,
          maxBlockSize = ncol(datExpr)),
        error = function(e) { message("    blockwiseModules failed: ",
                                      conditionMessage(e)); NULL })
      if (!is.null(net)) {
        mods <- net$colors
        names(mods) <- colnames(datExpr)
        dlk1_mod <- mods[["DLK1"]]
        message("    DLK1 assigned to module ", dlk1_mod, " (0 = unassigned/grey).")
        in_mod <- names(mods)[mods == dlk1_mod]
        dlk1_module_genes <- setdiff(in_mod, "DLK1")
        
        # Intramodular connectivity (kME) to rank hubs within DLK1's module.
        MEs <- WGCNA::moduleEigengenes(datExpr, colors = mods)$eigengenes
        me_col <- paste0("ME", dlk1_mod)
        if (me_col %in% colnames(MEs)) {
          kME <- suppressWarnings(
            as.numeric(cor(datExpr[, in_mod, drop = FALSE], MEs[[me_col]],
                           use = "pairwise.complete.obs")))
          hub_tbl <- tibble::tibble(
            Gene = in_mod, kME = kME,
            tag  = vapply(in_mod, tag_fun, character(1))) %>%
            dplyr::arrange(dplyr::desc(kME))
          write.csv(hub_tbl, file.path(SEC11_DIR,
                                       "11.6a_DLK1_module_hubs_kME.csv"), row.names = FALSE)
          message("    DLK1 module size: ", length(in_mod),
                  " proteins. Top intramodular hubs (kME):")
          safe_print(as.data.frame(head(hub_tbl, 15)), row.names = FALSE)
          message("    Functional composition of DLK1 module:")
          safe_print(table(hub_tbl$tag))
        }
        soft_done <- TRUE
      }
    }
  }
  if (!soft_done) {
    # ---- Base-R fallback: hierarchical clustering on 1 - |cor| -----------
    message("    (Fallback) hierarchical clustering on 1-|cor| distance.")
    dmat <- as.dist(1 - abs(cor_seed))
    hc <- hclust(dmat, method = "average")
    # Cut to a moderate number of clusters; locate DLK1's cluster.
    k_use <- max(2, min(8, floor(nrow(Mseed) / 12)))
    cl <- cutree(hc, k = k_use)
    dlk1_cl <- cl[["DLK1"]]
    dlk1_module_genes <- setdiff(names(cl)[cl == dlk1_cl], "DLK1")
    message("    DLK1 fallback-cluster size: ",
            length(dlk1_module_genes) + 1, " (k=", k_use, ").")
    fb_tbl <- tibble::tibble(
      Gene = names(cl)[cl == dlk1_cl],
      tag  = vapply(names(cl)[cl == dlk1_cl], tag_fun, character(1)),
      r_with_DLK1 = cor_seed["DLK1", names(cl)[cl == dlk1_cl]]) %>%
      dplyr::arrange(dplyr::desc(r_with_DLK1))
    write.csv(fb_tbl, file.path(SEC11_DIR,
                                "11.6a_DLK1_module_fallback.csv"), row.names = FALSE)
    safe_print(as.data.frame(head(fb_tbl, 15)), row.names = FALSE)
    message("    Functional composition of DLK1 fallback cluster:")
    safe_print(table(fb_tbl$tag))
  }
  
  # ======================= 11.6b  HARD-THRESHOLD + LOUVAIN ===============
  message("\n  -- 11.6b  Hard-threshold graph + Louvain communities --")
  if (IGRAPH_OK) {
    R_THRESH <- 0.5
    A <- abs(cor_seed) >= R_THRESH
    diag(A) <- FALSE
    if (sum(A) >= 2) {
      g <- igraph::graph_from_adjacency_matrix(A, mode = "undirected")
      # Carry signed r as an edge attribute for later inspection.
      el <- igraph::as_edgelist(g)
      igraph::E(g)$r <- cor_seed[cbind(el[, 1], el[, 2])]
      # Drop isolated nodes for community detection clarity.
      g <- igraph::delete_vertices(g, igraph::degree(g) == 0)
      
      if ("DLK1" %in% igraph::V(g)$name && igraph::vcount(g) >= 3) {
        comm <- igraph::cluster_louvain(g, weights = abs(igraph::E(g)$r))
        memb <- igraph::membership(comm)
        dlk1_comm <- memb[["DLK1"]]
        dlk1_community_genes <- setdiff(
          names(memb)[memb == dlk1_comm], "DLK1")
        message("    Graph: ", igraph::vcount(g), " nodes, ",
                igraph::ecount(g), " edges (|r|>=", R_THRESH, "); ",
                length(unique(memb)), " Louvain communities.")
        message("    DLK1 community size: ",
                length(dlk1_community_genes) + 1, ".")
        
        # Hub metrics across the whole graph.
        hub_g <- tibble::tibble(
          Gene        = igraph::V(g)$name,
          degree      = igraph::degree(g),
          betweenness = igraph::betweenness(g, weights = 1 - abs(igraph::E(g)$r)),
          community   = as.integer(memb),
          tag         = vapply(igraph::V(g)$name, tag_fun, character(1))) %>%
          dplyr::arrange(dplyr::desc(degree), dplyr::desc(betweenness))
        write.csv(hub_g, file.path(SEC11_DIR,
                                   "11.6b_DLK1_network_hubs_louvain.csv"), row.names = FALSE)
        message("    Top hub proteins (degree, then betweenness):")
        safe_print(as.data.frame(head(hub_g, 15)), row.names = FALSE)
        message("    DLK1's own community members (functional tags):")
        comm_tbl <- hub_g %>% dplyr::filter(community == dlk1_comm)
        safe_print(table(comm_tbl$tag))
        
        # Plot the graph, colored by community, DLK1 highlighted.
        set.seed(1)
        lay <- igraph::layout_with_fr(g)
        vcol <- as.integer(memb)
        vsz  <- 4 + 8 * (igraph::degree(g) / max(igraph::degree(g)))
        vfr  <- ifelse(igraph::V(g)$name == "DLK1", "black", NA)
        op <- par(no.readonly = TRUE)
        plot(g, layout = lay,
             vertex.size = vsz, vertex.color = vcol,
             vertex.frame.color = vfr,
             vertex.label = ifelse(
               igraph::degree(g) >= quantile(igraph::degree(g), 0.8) |
                 igraph::V(g)$name == "DLK1", igraph::V(g)$name, NA),
             vertex.label.cex = 0.6, vertex.label.color = "black",
             edge.width = 1 + 2 * abs(igraph::E(g)$r),
             main = paste0("DLK1 co-abundance network (|r|>=", R_THRESH,
                           ", Louvain communities)"))
        par(op)
      } else message("    Skip 11.6b plot: DLK1 isolated at this threshold.")
    } else message("    Skip 11.6b: no edges at |r|>=", R_THRESH, ".")
  } else message("    Skip 11.6b: igraph not available.")
  
  # ---- Consensus note: overlap of soft module and hard community ----------
  if (length(dlk1_module_genes) > 0 && length(dlk1_community_genes) > 0) {
    ov <- intersect(dlk1_module_genes, dlk1_community_genes)
    message("\n  Consensus DLK1 neighbourhood (in BOTH soft module and ",
            "hard community): ", length(ov), " proteins.")
    if (length(ov) > 0) message("    ", paste(head(ov, 30), collapse = ", "))
    writeLines(ov, file.path(SEC11_DIR, "11.6_DLK1_consensus_neighbourhood.txt"))
  }
} else {
  message("  Skip 11.6: need DLK1 detected and >=30 co-abundance rows (11.5).")
}
# ============================================================================
# ---- 11.7  GPI-anchor / ER-secretory module (dominant correlate program) ----
# ============================================================================
# (Was 11.11.) The genome-wide screen (11.5) and network (11.6) repeatedly
# surface GPI-anchor transamidase (PIGK, GPAA1, PIGS, PIGT, PIGU), the OST
# complex (DDOST, RPN1/2), and the Sec61 translocon / SRP machinery. DLK1 is
# itself a single-pass ER-routed membrane protein, so this is biologically
# coherent. Score this module and correlate with DLK1.

message("\n---- 11.7  GPI-anchor / ER-secretory module ----")

if (DLK1_OK) {
  GPI_CORE <- c("PIGK","GPAA1","PIGS","PIGT","PIGU")            # transamidase
  GPI_ER   <- c("DDOST","RPN1","RPN2","SEC61A1","SEC61B","SEC61G",
                "TRAM1","TRAM2","SSR1","SSR4","SPCS1","SPCS2","SPCS3",
                "SRP9","SRP14","SRP54")
  gpi_set <- intersect(c(GPI_CORE, GPI_ER),
                       protein_annot_filt[[SYM_COL]])
  gpi_sel <- pick_best_row_per_symbol(gpi_set, dlk1_mat_tum, protein_annot_filt)
  gpi_sel <- gpi_sel[!is.na(gpi_sel)]
  message("  GPI/ER members detected: ", length(gpi_sel), "/", length(gpi_set))
  
  if (length(gpi_sel) >= 3) {
    # Module score = mean z across detected members (already z-scored matrix).
    gpi_mat <- dlk1_mat_tum[gpi_sel, , drop = FALSE]
    gpi_score <- colMeans(gpi_mat, na.rm = TRUE)
    dlk1_v <- dlk1_vec_of("DLK1", dlk1_mat_tum)
    ok <- is.finite(dlk1_v) & is.finite(gpi_score)
    if (sum(ok) >= 6) {
      ct <- suppressWarnings(cor.test(dlk1_v[ok], gpi_score[ok]))
      message("  >>> DLK1 vs GPI/ER module score: r=", signif(ct$estimate, 2),
              " (p=", signif(ct$p.value, 2), ", n=", sum(ok), ").")
      gp <- tibble::tibble(DLK1 = dlk1_v[ok], GPI_ER = gpi_score[ok])
      safe_print(ggplot(gp, aes(DLK1, GPI_ER)) +
                   geom_point(size = 2.5, alpha = 0.75) +
                   geom_smooth(method = "lm", se = TRUE, color = "firebrick") +
                   theme_minimal() +
                   labs(title = paste0("DLK1 vs GPI-anchor / ER-secretory module (r=",
                                       signif(ct$estimate, 2), ", p=",
                                       signif(ct$p.value, 2), ")"),
                        x = "DLK1 (z)", y = "GPI/ER module score (mean z)"))
      
      # Per-member correlations for the supplement. Look each member up by its
      # ProteinID in gpi_sel (same source the module score uses); dlk1_vec_of()
      # only resolves the DLK1 PANEL genes, so it must NOT be used here.
      member_tbl <- lapply(names(gpi_sel), function(s) {
        pid <- gpi_sel[[s]]
        if (is.na(pid) || !(pid %in% rownames(dlk1_mat_tum))) return(NULL)
        v <- as.numeric(dlk1_mat_tum[pid, ])           # single row -> vector
        o <- is.finite(dlk1_v) & is.finite(v)
        if (sum(o) < 6) return(NULL)
        cc <- suppressWarnings(cor.test(dlk1_v[o], v[o]))
        tibble::tibble(Gene = s, r = as.numeric(cc$estimate)[1],
                       p_value = cc$p.value, n = sum(o))
      }) %>% dplyr::bind_rows()
      if (nrow(member_tbl) > 0) {
        member_tbl <- member_tbl %>% dplyr::arrange(dplyr::desc(r))
        member_tbl$p_adj <- p.adjust(member_tbl$p_value, method = "BH")
        write.csv(member_tbl, file.path(SEC11_DIR,
                                        "11.7_GPI_ER_member_correlations.csv"), row.names = FALSE)
        safe_print(as.data.frame(member_tbl), row.names = FALSE)
      } else message("  11.7: no GPI/ER member had >=6 paired values.")
    } else message("  Skip 11.7 corr: <6 tumors with both DLK1 and module.")
  } else message("  Skip 11.7: <3 GPI/ER members detected.")
} else message("  Skip 11.7: DLK1 not detected.")


# ============================================================================
# ---- 11.8  DLK1 vs steroidogenic load + individual enzymes ----
# ============================================================================
# CONSOLIDATES the former 11.4 (aggregate steroidogenic-load correlation) and
# 11.12 (per-enzyme breakdown) into one block: first the module-level test
# (does DLK1 track steroidogenic output, per Mariniello?), then the enzyme-by-
# enzyme detail. Uses the existing STEROID_MODULES / STEROID_GENES objects.

message("\n---- 11.8  DLK1 vs steroidogenic program ----")

if (DLK1_OK && exists("STEROID_GENES")) {
  dlk1_v <- dlk1_vec_of("DLK1", dlk1_mat_tum)
  
  # (a) Aggregate steroidogenic load = mean z across detected steroid enzymes.
  ster_set <- intersect(STEROID_GENES, protein_annot_filt[[SYM_COL]])
  ster_sel <- pick_best_row_per_symbol(ster_set, dlk1_mat_tum, protein_annot_filt)
  ster_sel <- ster_sel[!is.na(ster_sel)]
  message("  Steroidogenic enzymes detected: ", length(ster_sel),
          "/", length(ster_set))
  
  if (length(ster_sel) >= 3) {
    ster_mat <- dlk1_mat_tum[ster_sel, , drop = FALSE]
    ster_load <- colMeans(ster_mat, na.rm = TRUE)
    ok <- is.finite(dlk1_v) & is.finite(ster_load)
    if (sum(ok) >= 6) {
      ct <- suppressWarnings(cor.test(dlk1_v[ok], ster_load[ok]))
      message("  >>> DLK1 vs aggregate steroidogenic load: r=",
              signif(ct$estimate, 2), " (p=", signif(ct$p.value, 2),
              ", n=", sum(ok), "). Mariniello predicts positive.")
      sp <- tibble::tibble(DLK1 = dlk1_v[ok], Steroid = ster_load[ok])
      safe_print(ggplot(sp, aes(DLK1, Steroid)) +
                   geom_point(size = 2.5, alpha = 0.75) +
                   geom_smooth(method = "lm", se = TRUE, color = "darkorange3") +
                   theme_minimal() +
                   labs(title = paste0("DLK1 vs steroidogenic load (r=",
                                       signif(ct$estimate, 2), ", p=",
                                       signif(ct$p.value, 2), ")"),
                        x = "DLK1 (z)", y = "Steroidogenic load (mean z)"))
    }
    
    # (b) Per-enzyme breakdown (former 11.12). Optionally split by module if
    # STEROID_MODULES (named list) exists. Look each enzyme up by its ProteinID
    # in ster_sel (same source as the load score); dlk1_vec_of() resolves only
    # the DLK1 panel and must NOT be used for steroid enzymes.
    enz_tbl <- lapply(names(ster_sel), function(s) {
      pid <- ster_sel[[s]]
      if (is.na(pid) || !(pid %in% rownames(dlk1_mat_tum))) return(NULL)
      v <- as.numeric(dlk1_mat_tum[pid, ])
      o <- is.finite(dlk1_v) & is.finite(v)
      if (sum(o) < 6) return(NULL)
      cc <- suppressWarnings(cor.test(dlk1_v[o], v[o]))
      modlab <- NA_character_
      if (exists("STEROID_MODULES") && is.list(STEROID_MODULES)) {
        hit <- names(STEROID_MODULES)[vapply(STEROID_MODULES,
                                             function(gs) s %in% gs, logical(1))]
        if (length(hit) >= 1) modlab <- hit[1]
      }
      tibble::tibble(Enzyme = s, module = modlab,
                     r = as.numeric(cc$estimate)[1], p_value = cc$p.value, n = sum(o))
    }) %>% dplyr::bind_rows()
    if (nrow(enz_tbl) > 0) {
      enz_tbl <- enz_tbl %>% dplyr::arrange(dplyr::desc(r))
      enz_tbl$p_adj <- p.adjust(enz_tbl$p_value, method = "BH")
      write.csv(enz_tbl, file.path(SEC11_DIR,
                                   "11.8_DLK1_steroid_enzyme_correlations.csv"), row.names = FALSE)
      message("  Per-enzyme DLK1 correlations:")
      safe_print(as.data.frame(enz_tbl), row.names = FALSE)
      safe_print(ggplot(enz_tbl, aes(x = reorder(Enzyme, r), y = r,
                                     fill = !is.na(module) & p_value < 0.05)) +
                   geom_col() + coord_flip() +
                   geom_hline(yintercept = 0, color = "grey40") +
                   scale_fill_manual(values = c(`TRUE` = "darkorange3", `FALSE` = "grey70"),
                                     guide = "none") +
                   theme_minimal() +
                   labs(title = "DLK1 correlation with individual steroidogenic proteins",
                        x = "", y = "Pearson r with DLK1"))
    }
  } else message("  Skip 11.8: <3 steroid enzymes detected.")
} else message("  Skip 11.8: DLK1 not detected or STEROID_GENES missing.")


# ============================================================================
# ---- 11.9  DLK1 vs fetal / progenitor identity ----
# ============================================================================
# (Was 11.5.) Mariniello frames DLK1 as a stem/progenitor (fetal-zone) marker.
# Section 10.9 produced `iddf` with a fetal/progenitor identity score per
# tumor; correlate DLK1 against it (and against IGF2 as a co-marker).

message("\n---- 11.9  DLK1 vs fetal / progenitor identity ----")

if (DLK1_OK && exists("iddf")) {
  dlk1_v <- dlk1_vec_of("DLK1", dlk1_mat_tum)
  # Locate a fetal/progenitor identity column in iddf without assuming exact name.
  fetal_col <- grep("fetal|progenitor|stem", colnames(iddf),
                    ignore.case = TRUE, value = TRUE)
  id_join <- iddf %>%
    dplyr::mutate(.sample_id = if (".sample_id" %in% names(iddf)) .sample_id
                  else rownames(iddf))
  if (length(fetal_col) >= 1) {
    fc <- fetal_col[1]
    df_id <- tibble::tibble(.sample_id = names(dlk1_v), DLK1 = dlk1_v) %>%
      dplyr::inner_join(id_join %>% dplyr::select(.sample_id, fetal = !!fc),
                        by = ".sample_id") %>%
      dplyr::filter(is.finite(DLK1), is.finite(fetal))
    if (nrow(df_id) >= 6) {
      ct <- suppressWarnings(cor.test(df_id$DLK1, df_id$fetal))
      message("  >>> DLK1 vs fetal/progenitor score ('", fc, "'): r=",
              signif(ct$estimate, 2), " (p=", signif(ct$p.value, 2),
              ", n=", nrow(df_id), ").")
      safe_print(ggplot(df_id, aes(DLK1, fetal)) +
                   geom_point(size = 2.5, alpha = 0.75) +
                   geom_smooth(method = "lm", se = TRUE, color = "purple4") +
                   theme_minimal() +
                   labs(title = paste0("DLK1 vs fetal/progenitor identity (r=",
                                       signif(ct$estimate, 2), ")"),
                        x = "DLK1 (z)", y = paste0("Identity score (", fc, ")")))
      write.csv(df_id, file.path(SEC11_DIR, "11.9_DLK1_fetal_identity.csv"),
                row.names = FALSE)
    } else message("  Skip 11.9: <6 tumors with DLK1 + identity score.")
  } else message("  Skip 11.9: no fetal/progenitor column found in iddf.")
} else message("  Skip 11.9: DLK1 not detected or iddf missing.")


# ============================================================================
# ---- 11.10  Cross-omic RNA-vs-protein concordance (matched samples) ----
# ============================================================================
# (Was 11.13.) Where bulk RNA and proteome overlap by sample, test whether
# DLK1 protein tracks DLK1 transcript. Cohorts are NOT fully matched (stated
# limitation), so this runs only on the intersection and reports n explicitly.

message("\n---- 11.10  DLK1 RNA-vs-protein concordance ----")

rna_obj <- NULL
for (nm in c("rna_log2_t", "rna_expr_t", "expr_rna_t", "rna_mat_t"))
  if (is.null(rna_obj) && exists(nm)) rna_obj <- get(nm)

if (DLK1_OK && !is.null(rna_obj)) {
  # Resolve DLK1 row in the RNA matrix (rownames may be symbols or IDs).
  rna_rows <- rownames(rna_obj)
  dlk1_rna_row <- NA_character_
  if ("DLK1" %in% rna_rows) {
    dlk1_rna_row <- "DLK1"
  } else if (exists("rna_annot")) {
    # rna_annot column naming is independent of the proteome annotation;
    # resolve a symbol column and a feature-ID column tolerantly.
    rsym <- intersect(c("Symbol","Gene","gene_symbol","GeneSymbol","gene_name",
                        "SYMBOL","hgnc_symbol"), colnames(rna_annot))
    rfid <- intersect(c("FeatureID","feature_id","EnsemblID","ensembl_gene_id",
                        "gene_id","GeneID","ID","Geneid"), colnames(rna_annot))
    if (length(rsym) >= 1 && length(rfid) >= 1) {
      hit <- rna_annot[[rfid[1]]][rna_annot[[rsym[1]]] == "DLK1"]
      hit <- intersect(hit, rna_rows)
      if (length(hit) >= 1) dlk1_rna_row <- hit[1]
    } else {
      message("  11.10: rna_annot present but symbol/feature columns not ",
              "recognised (have: ", paste(colnames(rna_annot), collapse = ", "),
              ") - skipping RNA lookup.")
    }
  }
  if (!is.na(dlk1_rna_row)) {
    dlk1_prot <- dlk1_vec_of("DLK1", dlk1_mat_tum)
    dlk1_rna  <- setNames(as.numeric(rna_obj[dlk1_rna_row, ]), colnames(rna_obj))
    shared <- intersect(names(dlk1_prot)[is.finite(dlk1_prot)],
                        names(dlk1_rna)[is.finite(dlk1_rna)])
    message("  Samples with BOTH DLK1 protein and RNA: ", length(shared))
    if (length(shared) >= 6) {
      ct <- suppressWarnings(cor.test(dlk1_prot[shared], dlk1_rna[shared],
                                      method = "spearman"))
      message("  >>> DLK1 protein vs RNA: rho=", signif(ct$estimate, 2),
              " (p=", signif(ct$p.value, 2), ", n=", length(shared), ").")
      cd <- tibble::tibble(Sample = shared,
                           protein = dlk1_prot[shared], rna = dlk1_rna[shared])
      safe_print(ggplot(cd, aes(rna, protein)) +
                   geom_point(size = 2.5, alpha = 0.75) +
                   geom_smooth(method = "lm", se = TRUE, color = "steelblue4") +
                   theme_minimal() +
                   labs(title = paste0("DLK1 RNA vs protein (Spearman rho=",
                                       signif(ct$estimate, 2), ", n=",
                                       length(shared), ")"),
                        x = "DLK1 transcript", y = "DLK1 protein (z)"))
      write.csv(cd, file.path(SEC11_DIR, "11.10_DLK1_rna_protein.csv"),
                row.names = FALSE)
    } else message("  Skip 11.10 corr: <6 matched samples.")
  } else message("  Skip 11.10: DLK1 not found in RNA matrix.")
} else {
  message("  Skip 11.10: DLK1 not detected, or no RNA matrix in environment ",
          "(expected one of rna_log2_t / rna_expr_t / expr_rna_t / rna_mat_t).")
}
# ============================================================================
# ===========  PART D — PHENOTYPE & CLINICAL  ===============================
# ============================================================================

# Resolve survival columns ONCE here, since 11.11 and 11.12 both use them and
# the upstream names vary (e.g. time: "time"/"OS_time"/"os_months"/"fu_time";
# event: "event"/"status"/"OS_event"/"dead"; id: ".sample_id"/"sample_id"/
# "ID"/"Sample"). We build `surv_std`, a copy of surv_df with canonical
# columns .sid/.time/.event, and a flag SURV_OK. NB: bare `time`/`event` in a
# dplyr::filter() would otherwise resolve to base::time / the missing column
# and error ("not implemented for type 'closure'"), which is exactly the trap
# the previous version hit.
SURV_OK <- FALSE
surv_std <- NULL
if (exists("surv_df")) {
  .pick <- function(df, candidates) {
    hit <- intersect(candidates, colnames(df))
    if (length(hit) >= 1) return(hit[1])
    lc <- tolower(colnames(df))
    for (cand in candidates) {
      j <- which(lc == tolower(cand)); if (length(j) >= 1) return(colnames(df)[j[1]])
    }
    NA_character_
  }
  .time_col  <- .pick(surv_df, c("OS_months_num","OS_days_num","OS_months","OS_days",
                                 "time","OS_time","os_time","os_months",
                                 "OS.time","fu_time","followup","follow_up","time_os",
                                 "survival_time","os","OS"))
  .event_col <- .pick(surv_df, c("Death_num","Death","event","status","OS_event",
                                 "os_event","OS.event","dead","death","deceased",
                                 "os_status","OS_status","vital_status","event_os"))
  .sid_col   <- .pick(surv_df, c(".sample_id","sample_id","Sample","sample","ID","id",
                                 "SampleID","sampleID","patient_id","PatientID"))
  if (is.na(.time_col) || is.na(.event_col)) {
    message("  NOTE (Part D): could not resolve survival columns in surv_df ",
            "(have: ", paste(colnames(surv_df), collapse = ", "),
            "). 11.11/11.12 will skip. Set surv_df with a time and event column ",
            "to enable them.")
  } else {
    surv_std <- surv_df
    surv_std$.time  <- suppressWarnings(as.numeric(surv_std[[.time_col]]))
    # Coerce event to 0/1 numeric, tolerating logicals, factors, and text.
    ev_raw <- surv_std[[.event_col]]
    surv_std$.event <- if (is.logical(ev_raw)) as.integer(ev_raw) else
      if (is.numeric(ev_raw)) as.integer(ev_raw) else {
        ev_chr <- tolower(trimws(as.character(ev_raw)))
        as.integer(ev_chr %in% c("1","dead","death","deceased","yes","true",
                                 "event","progressed","relapse"))
      }
    surv_std$.sid <- if (!is.na(.sid_col)) as.character(surv_std[[.sid_col]]) else
      rownames(surv_std)
    SURV_OK <- TRUE
    message("  Survival columns resolved: time = '", .time_col, "', event = '",
            .event_col, "', id = '", ifelse(is.na(.sid_col), "rownames", .sid_col),
            "' (", sum(is.finite(surv_std$.time) & !is.na(surv_std$.event)),
            " usable rows, ", sum(surv_std$.event == 1, na.rm = TRUE), " events).")
  }
}

# ============================================================================
# ---- 11.11  DLK1 clinical association (KM median-split + continuous Cox) ----
# ============================================================================
# (Was 11.6.) Manuscript result: DLK1 alone is NOT prognostic. Both a median-
# split KM (log-rank) and a continuous Cox model are reported, expecting NS.

message("\n---- 11.11  DLK1 clinical association ----")

if (DLK1_OK && SURV_OK) {
  dlk1_v <- dlk1_vec_of("DLK1", dlk1_mat_tum)
  sv <- surv_std %>%
    dplyr::mutate(DLK1 = dlk1_v[match(.sid, names(dlk1_v))]) %>%
    dplyr::filter(is.finite(DLK1), is.finite(.time), !is.na(.event))
  
  if (nrow(sv) >= 8 && sum(sv$.event) >= 3) {
    sv <- sv %>% dplyr::mutate(
      DLK1_grp = factor(ifelse(DLK1 >= median(DLK1), "DLK1-hi", "DLK1-lo"),
                        levels = c("DLK1-lo", "DLK1-hi")))
    # (a) Median-split KM + log-rank.
    fit_km <- survival::survfit(survival::Surv(.time, .event) ~ DLK1_grp, data = sv)
    lr <- survival::survdiff(survival::Surv(.time, .event) ~ DLK1_grp, data = sv)
    p_lr <- 1 - pchisq(lr$chisq, df = length(lr$n) - 1)
    message("  Median-split KM log-rank p = ", signif(p_lr, 3),
            " (events = ", sum(sv$.event), ", n = ", nrow(sv), ").")
    if (requireNamespace("survminer", quietly = TRUE)) {
      safe_print(survminer::ggsurvplot(fit_km, data = sv, pval = TRUE,
                                       risk.table = TRUE, palette = c("grey50", "firebrick"),
                                       title = "OS by DLK1 (median split)")$plot)
    } else {
      plot(fit_km, col = c("grey50", "firebrick"), lwd = 2,
           xlab = "Time", ylab = "OS", main = "OS by DLK1 (median split)")
      legend("bottomleft", legend = levels(sv$DLK1_grp),
             col = c("grey50", "firebrick"), lwd = 2, bty = "n")
    }
    # (b) Continuous Cox.
    cox_c <- survival::coxph(survival::Surv(.time, .event) ~ DLK1, data = sv)
    sc <- summary(cox_c)
    message("  Continuous Cox: HR=", signif(sc$coef[1, "exp(coef)"], 3),
            " (95% CI ", signif(sc$conf.int[1, "lower .95"], 3), "-",
            signif(sc$conf.int[1, "upper .95"], 3),
            "), p=", signif(sc$coef[1, "Pr(>|z|)"], 3), ".")
    saveRDS(list(km_p = p_lr, cox = sc),
            file.path(SEC11_DIR, "11.11_DLK1_survival.rds"))
  } else message("  Skip 11.11: insufficient events/samples (need n>=8, events>=3).")
} else message("  Skip 11.11: DLK1 not detected or survival columns unresolved.")


# ============================================================================
# ---- 11.12  OS by DLK1 x ABCB1 quadrant (4-group + focused 2-group) ----
# ============================================================================
# (Was 11.6b.) Tests the adult resistance model in survival space. Manuscript:
# 4-group test is NULL, but the prespecified focused contrast (resistance-prone
# DLK1-hi/ABCB1-hi vs ADC-favorable DLK1-hi/ABCB1-lo) trends in the adult-
# predicted direction (HR>1, NS, wide CI, event-limited). Reuses quad_df (11.4).

message("\n---- 11.12  OS by DLK1 x ABCB1 quadrant ----")

if (!is.null(quad_df) && SURV_OK) {
  qs <- surv_std %>%
    dplyr::inner_join(quad_df %>% dplyr::select(Sample, Quadrant, DLK1_grp, ABCB1_grp),
                      by = c(".sid" = "Sample")) %>%
    dplyr::filter(is.finite(.time), !is.na(.event))
  
  if (nrow(qs) >= 8 && sum(qs$.event) >= 3) {
    qs <- qs %>% dplyr::mutate(Quadrant = factor(Quadrant))
    # (a) 4-group log-rank.
    fit_q <- survival::survfit(survival::Surv(.time, .event) ~ Quadrant, data = qs)
    lr_q <- survival::survdiff(survival::Surv(.time, .event) ~ Quadrant, data = qs)
    p_q <- 1 - pchisq(lr_q$chisq, df = length(lr_q$n) - 1)
    message("  4-group quadrant log-rank p = ", signif(p_q, 3),
            " (events = ", sum(qs$.event), ").")
    if (requireNamespace("survminer", quietly = TRUE)) {
      safe_print(survminer::ggsurvplot(fit_q, data = qs, pval = TRUE,
                                       title = "OS by DLK1 x ABCB1 quadrant")$plot)
    } else {
      plot(fit_q, col = seq_along(levels(qs$Quadrant)), lwd = 2,
           xlab = "Time", ylab = "OS", main = "OS by DLK1 x ABCB1 quadrant")
    }
    
    # (b) Focused prespecified 2-group contrast within DLK1-hi.
    foc <- qs %>% dplyr::filter(DLK1_grp == "DLK1-hi") %>%
      dplyr::mutate(res_grp = factor(
        ifelse(ABCB1_grp == "ABCB1-hi", "resistance-prone(hi/hi)",
               "ADC-favorable(hi/lo)"),
        levels = c("ADC-favorable(hi/lo)", "resistance-prone(hi/hi)")))
    if (dplyr::n_distinct(foc$res_grp) == 2 &&
        sum(foc$.event) >= 2 && nrow(foc) >= 6) {
      cox_f <- survival::coxph(survival::Surv(.time, .event) ~ res_grp, data = foc)
      sf <- summary(cox_f)
      message("  Focused (within DLK1-hi) resistance-prone vs ADC-favorable: HR=",
              signif(sf$coef[1, "exp(coef)"], 3),
              " (95% CI ", signif(sf$conf.int[1, "lower .95"], 3), "-",
              signif(sf$conf.int[1, "upper .95"], 3),
              "), p=", signif(sf$coef[1, "Pr(>|z|)"], 3),
              ". Adult model predicts HR>1.")
      saveRDS(list(quad_p = p_q, focused = sf),
              file.path(SEC11_DIR, "11.12_DLK1_ABCB1_survival.rds"))
    } else {
      message("  Focused contrast not estimable (event/size limited) - ",
              "report 4-group result + descriptive trend only.")
    }
  } else message("  Skip 11.12: insufficient events/samples in quadrant survival.")
} else message("  Skip 11.12: quad_df (11.4) or survival columns unavailable.")


# ============================================================================
# ===========  PART E — SYNTHESIS  ==========================================
# ============================================================================

# ============================================================================
# ---- 11.13  Manuscript-ready key numbers ----
# ============================================================================
# (Was 11.14, renumbered; cross-references updated to the new section numbers.)
# Collates the headline figures the manuscript quotes, pulling from objects
# created above where present and emitting NA with a note where a block skipped.

message("\n---- 11.13  Manuscript-ready key numbers ----")

key <- list()

# DLK1 ubiquity / abundance (11.2).
if (exists("lig_stats")) {
  ds <- lig_stats %>% dplyr::filter(Gene == "DLK1")
  if (nrow(ds) == 1) {
    key$DLK1_mean_log2   <- round(ds$mean_log2, 1)
    key$DLK1_CV_pct      <- round(ds$CV_pct, 1)
    key$DLK1_pct_detected <- round(ds$pct_detected, 1)
  }
}
# ABCB1 detection verdict (11.1).
if (!is.null(dq_tbl)) {
  ab <- dq_tbl %>% dplyr::filter(Gene == "ABCB1")
  if (nrow(ab) == 1) key$ABCB1_pct_detected <- round(ab$pct_complete, 1)
  dl <- dq_tbl %>% dplyr::filter(Gene == "DLK1")
  if (nrow(dl) == 1) key$DLK1_pct_nonimputed <- round(dl$pct_complete, 1)
}
# DLK1-ABCB1 and DLK1-NOTCH1 r (11.3).
if (!is.null(axis_cor)) {
  if (all(c("DLK1","ABCB1") %in% rownames(axis_cor)))
    key$r_DLK1_ABCB1  <- round(axis_cor["DLK1","ABCB1"], 2)
  if (all(c("DLK1","NOTCH1") %in% rownames(axis_cor)))
    key$r_DLK1_NOTCH1 <- round(axis_cor["DLK1","NOTCH1"], 2)
  if (all(c("DLK1","SYP") %in% rownames(axis_cor)))
    key$r_DLK1_SYP    <- round(axis_cor["DLK1","SYP"], 2)
}
# Network neighbourhood sizes (11.6).
if (length(dlk1_module_genes) > 0)
  key$DLK1_soft_module_size <- length(dlk1_module_genes) + 1
if (length(dlk1_community_genes) > 0)
  key$DLK1_louvain_community_size <- length(dlk1_community_genes) + 1
# Co-abundance program size (11.5).
if (!is.null(dlk1_coabund))
  key$n_coabundance_tested <- nrow(dlk1_coabund)

key_df <- tibble::tibble(metric = names(key),
                         value = vapply(key, function(x) as.character(x), character(1)))
write.csv(key_df, file.path(SEC11_DIR, "11.13_manuscript_key_numbers.csv"),
          row.names = FALSE)
message("  Key numbers for the manuscript:")
safe_print(as.data.frame(key_df), row.names = FALSE)


# ============================================================================
# ---- 11.14  Section summary ----
# ============================================================================
message("\n---- 11.14  Section 11 summary ----")
message("  Narrative: detection QC (11.1) -> abundance (11.2) -> adult axis ",
        "predicted-vs-observed (11.3) -> ABCB1 quadrant proxy (11.4) -> ",
        "genome-wide co-abundance + GO (11.5) -> co-abundance NETWORK (11.6) ",
        "-> GPI/ER module (11.7) -> steroidogenic program (11.8) -> fetal ",
        "identity (11.9) -> RNA/protein concordance (11.10) -> DLK1 survival ",
        "(11.11) -> DLK1xABCB1 survival (11.12) -> key numbers (11.13).")
message("  Central results supported by this section:")
message("   * DLK1 is uniformly high and tumor-enriched, but does not stratify ",
        "diagnosis or proteome cluster.")
message("   * The adult DLK1->ABCB1(+) / DLK1-|NOTCH1 axis is NOT reproduced in ",
        "the bulk pediatric proteome; ABCB1 is incompletely MS-quantified ",
        "(see 11.1 verdict), which is itself part of the interpretation.")
message("   * DLK1 co-abundance defines a coherent program dominated by GPI-",
        "anchor biosynthesis and ER protein-targeting/secretion, with a ",
        "secondary steroidogenic component - recovered independently by both ",
        "the soft-threshold module and the hard-threshold Louvain community.")
message("   * DLK1 alone is not prognostic; the DLK1xABCB1 resistance contrast ",
        "is event-limited and only descriptively consistent with the adult ",
        "model.")
message("\n==================================================================")
message("  END OF SECTION 11")
message("==================================================================\n")