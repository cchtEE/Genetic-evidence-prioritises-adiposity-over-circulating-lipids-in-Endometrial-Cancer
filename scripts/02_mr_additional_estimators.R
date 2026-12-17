# Task 2 | Additional estimators (fixed-effect IVW, MR-Egger, weighted median, weighted mode, simple mode, MR-RAPS) and per-SNP Steiger filtering.
# Reproduces: Supplementary table of additional estimators. Run: Rscript scripts/02_mr_additional_estimators.R
suppressPackageStartupMessages({library(TwoSampleMR); library(dplyr)})
set.seed(1); PARS <- default_parameters(); PARS$nboot <- 10000; dir.create("my_results", showWarnings = FALSE)
h <- read.csv("inputs/MR_uncapped_harmonized_data.csv"); h <- h[h$mr_keep == TRUE, ]; h$exposure <- as.character(h$exposure)
res <- list(); st <- list()
for (e in unique(h$exposure)) {
  d <- h[h$exposure == e, ]; d$id.exposure <- e; d$id.outcome <- "ec"; d$outcome <- "EC"
  r <- tryCatch(mr(d, method_list = c("mr_ivw", "mr_ivw_fe", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode", "mr_simple_mode", "mr_raps"), parameters = PARS), error = function(x) { cat(e, "ERR", conditionMessage(x), "\n"); NULL })
  if (!is.null(r)) res[[e]] <- r %>% transmute(exposure = e, method, nsnp, OR = round(exp(b), 3), lo = round(exp(b - 1.96 * se), 3), hi = round(exp(b + 1.96 * se), 3), P = signif(pval, 3))
  d$units.exposure <- "SD"; d$units.outcome <- "log odds"; d$prevalence.outcome <- 0.03
  d$ncase.exposure <- NA; d$ncontrol.exposure <- NA; d$ncase.outcome <- 17278; d$ncontrol.outcome <- 289180
  z <- d$beta.exposure / d$se.exposure; d$r.exposure <- sqrt(z^2 / (z^2 + d$samplesize.exposure))   # pval.exposure is floored
  s <- tryCatch(steiger_filtering(d), error = function(x) NULL)
  if (!is.null(s)) { k <- s[s$steiger_dir %in% TRUE, ]
    if (nrow(k) > 10) { r2 <- mr(k, method_list = "mr_ivw")
      st[[e]] <- data.frame(exposure = e, snps = nrow(s), wrong_direction = sum(!s$steiger_dir, na.rm = TRUE), OR_after = round(exp(r2$b), 3), P_after = signif(r2$pval, 3), n_after = r2$nsnp) } }
}
write.csv(bind_rows(res), "my_results/MR_additional_estimators.csv", row.names = FALSE)
write.csv(do.call(rbind, st), "my_results/MR_steiger_filtered.csv", row.names = FALSE)
print(bind_rows(res), row.names = FALSE); print(do.call(rbind, st), row.names = FALSE)
