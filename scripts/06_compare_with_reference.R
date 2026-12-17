# Task 6 | Compare your results with ours (reference_results/). Prints MATCH / DIFFERENT per estimate (tolerance 0.005 on OR).
# Run after tasks 1-5:  Rscript scripts/06_compare_with_reference.R
suppressPackageStartupMessages(library(data.table))
cmp <- function(label, a, b, key, col, tol = 0.005) {
  m <- merge(a, b, by = key, suffixes = c("_you", "_ref")); d <- abs(m[[paste0(col, "_you")]] - m[[paste0(col, "_ref")]])
  cat(sprintf("%-42s %d/%d match (max difference %.4f)\n", label, sum(d <= tol, na.rm = TRUE), nrow(m), max(d, na.rm = TRUE)))
  if (any(d > tol, na.rm = TRUE)) print(m[which(d > tol)])
}
f <- function(p) if (file.exists(p)) fread(p) else NULL
you <- f("my_results/mr_main.csv"); ref <- f("reference_results/Metabolic_UCEC_MR_OddsRatios_uncapped.csv")
if (!is.null(you) && !is.null(ref)) { ref$method <- ifelse(ref$method == "MR Egger", "MR Egger", ref$method)
  cmp("Univariable MR: OR (IVW/Egger/median)", you[, .(exposure, method, OR = OR)], ref[, .(exposure, method, OR = or)], c("exposure", "method"), "OR") }
you <- f("my_results/MVMR_4exposure_results.csv"); ref <- f("reference_results/MVMR_4exposure_results.csv")
if (!is.null(you) && !is.null(ref)) { ref <- ref[method %in% you$method]; cmp("Four-exposure MVMR: OR", you[, .(method, exposure, OR)], ref[, .(method, exposure, OR)], c("method", "exposure"), "OR") }
you <- f("my_results/MR_additional_estimators.csv"); ref <- f("reference_results/MR_additional_estimators.csv")
if (!is.null(you) && !is.null(ref)) cmp("Additional estimators (RAPS, mode, FE): OR", you[, .(exposure, method, OR)], ref[, .(exposure, method, OR)], c("exposure", "method"), "OR", 0.01)
you <- f("my_results/MR_pleiotropic_loci_sensitivity.csv"); ref <- f("reference_results/MR_pleiotropic_loci_sensitivity.csv")
if (!is.null(you) && !is.null(ref)) cmp("Leave-out-loci sensitivity: OR", you[, .(analysis, exposure, removed, method, OR)], ref[, .(analysis, exposure, removed, method, OR)], c("analysis", "exposure", "removed", "method"), "OR")
cat("\nMR-PRESSO and Steiger: compare by eye with reference_results/MR_uncapped_mrpresso_nb10000.csv and MR_uncapped_steiger_directionality_proper.csv\n")
