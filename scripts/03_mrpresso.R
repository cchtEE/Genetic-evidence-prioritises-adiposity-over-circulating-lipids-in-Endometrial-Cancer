# Task 3 | MR-PRESSO global/outlier test. Reproduces the MR-PRESSO column of Table 1.
# 10,000 simulations per exposure is slow (BMI, LDL and ApoB are quick; HDL, TG and total cholesterol take longer, roughly 30-90 min in total).
# Start with a quick check:  Rscript scripts/03_mrpresso.R 1000     Final run:  Rscript scripts/03_mrpresso.R 10000
suppressPackageStartupMessages({library(MRPRESSO); library(dplyr); library(readr)})
nb <- as.integer(commandArgs(TRUE)[1]); if (is.na(nb)) nb <- 1000
set.seed(42); dir.create("my_results", showWarnings = FALSE)
h <- read_csv("inputs/MR_uncapped_harmonized_data.csv", show_col_types = FALSE); out <- list()
for (ex in unique(h$exposure)) {
  d <- h %>% filter(exposure == ex, mr_keep); cat(sprintf("[%s] %s: %d SNPs\n", format(Sys.time(), "%H:%M:%S"), ex, nrow(d)))
  res <- tryCatch(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure",
                            OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = as.data.frame(d), NbDistribution = nb, SignifThreshold = 0.05),
                  error = function(e) { cat("  ERROR:", conditionMessage(e), "\n"); NULL })
  if (is.null(res)) next
  g <- res$`MR-PRESSO results`$`Global Test`; cor <- res$`Main MR results`; cor <- cor[cor$`MR Analysis` == "Outlier-corrected", ]
  dist <- res$`MR-PRESSO results`$`Distortion Test`
  out[[ex]] <- tibble(exposure = ex, nsnp = nrow(d), global_p = as.character(g$Pvalue),
                      n_outliers = if (is.null(dist$`Outliers Indices`)) 0L else length(dist$`Outliers Indices`),
                      corrected_b = if (nrow(cor)) cor$`Causal Estimate` else NA_real_, corrected_p = if (nrow(cor)) cor$`P-value` else NA_real_)
  write_csv(bind_rows(out), paste0("my_results/mrpresso_nb_1000", nb, ".csv"))
}
print(as.data.frame(bind_rows(out)), row.names = FALSE)
