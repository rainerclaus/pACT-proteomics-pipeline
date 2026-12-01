##############################################################################
##  report_package_versions.R                                               ##
##                                                                          ##
##  Fills the "Software and algorithms" versions in the STAR Methods Key    ##
##  Resources Table from the R library that actually produced the figures.  ##
##                                                                          ##
##  Run it in the SAME R installation you used for Section 10 (a fresh      ##
##  session is fine - it only reads the installed library).                 ##
##                                                                          ##
##  Output:                                                                 ##
##    - a paste-ready block printed to the console                          ##
##    - Key_Resources_Software_versions.csv next to this script             ##
##                                                                          ##
##  The package list is derived from the code of Section 10, not guessed.   ##
##############################################################################

## ---- Packages used by the steroidogenesis analyses (figure-bearing) ------
## Order matches the Key Resources Table in STAR_Methods_software_filled.docx
pkgs_main <- c(
  # statistics and modelling
  "limma", "pROC", "randomForest", "nnet", "caret", "vegan", "dunn.test",
  # data handling
  "dplyr", "tidyr", "tibble", "purrr",
  # visualisation
  "ggplot2", "ggrepel", "ggnewscale", "pheatmap", "gridExtra",
  "RColorBrewer", "scales",
  # export
  "openxlsx"
)

## ---- Run by Section 10 but not shown in the final figure deck -----------
## Add these rows only if you decide to report 10.4 / 10.17 / 10.18.
pkgs_optional <- c(
  "ConsensusClusterPlus",   # 10.4  steroid-panel consensus clustering
  "clusterProfiler",        # 10.17 Hallmark GSEA
  "msigdbr",                # 10.17 gene sets
  "enrichplot",             # 10.17 dot plot
  "survival",               # 10.18 Kaplan-Meier / log-rank
  "survminer"               # 10.18 ggsurvplot
)

## ---- Helper -------------------------------------------------------------
.ver <- function(p) {
  v <- tryCatch(as.character(utils::packageVersion(p)),
                error = function(e) NA_character_)
  if (is.na(v)) "NOT INSTALLED" else v
}

.source_of <- function(p) {
  # Bioconductor packages used here; everything else is CRAN
  bioc <- c("limma", "ConsensusClusterPlus", "clusterProfiler", "enrichplot")
  if (p %in% bioc) "Bioconductor" else "CRAN"
}

.block <- function(v, label) {
  cat("\n", label, "\n", strrep("-", nchar(label)), "\n", sep = "")
  for (p in v) cat(sprintf("  %-22s %-14s v%s\n", p, .source_of(p), .ver(p)))
}

## ---- Report -------------------------------------------------------------
cat("\n==========================================================\n")
cat("  KEY RESOURCES TABLE - Software and algorithms\n")
cat("==========================================================\n")
cat("\n  R", "                     R Core Team   ", R.version.string, "\n")
cat("  Platform:            ", R.version$platform, "\n", sep = "")

.block(pkgs_main,     "Reported in the manuscript (figure-bearing)")
.block(pkgs_optional, "Optional - only if 10.4 / 10.17 / 10.18 are reported")

## ---- CSV ----------------------------------------------------------------
all_pkgs <- c(pkgs_main, pkgs_optional)
out <- data.frame(
  Package  = all_pkgs,
  Source   = vapply(all_pkgs, .source_of, character(1)),
  Version  = vapply(all_pkgs, .ver,       character(1)),
  Reported = c(rep("yes", length(pkgs_main)), rep("optional", length(pkgs_optional))),
  stringsAsFactors = FALSE
)
out <- rbind(
  data.frame(Package = "R", Source = "R Core Team",
             Version = paste(R.version$major, R.version$minor, sep = "."),
             Reported = "yes", stringsAsFactors = FALSE),
  out
)
csv_path <- file.path(getwd(), "Key_Resources_Software_versions.csv")
write.csv(out, csv_path, row.names = FALSE)
cat("\n  CSV written to: ", csv_path, "\n\n", sep = "")

## ---- Full session record (keep with the submission) ---------------------
cat("==========================================================\n")
cat("  sessionInfo()\n")
cat("==========================================================\n")
print(sessionInfo())
