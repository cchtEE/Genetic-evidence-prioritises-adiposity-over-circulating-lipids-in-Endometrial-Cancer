# Task 1 | Univariable MR of BMI and five lipid traits on endometrial cancer, from the frozen harmonised instruments.
# Reproduces: Table 1 (IVW, MR-Egger, weighted median), heterogeneity (Cochran Q), Egger intercept, Steiger directionality.
# Run from the package folder:  Rscript scripts/01_mr_univariable.R
suppressPackageStartupMessages({library(TwoSampleMR); library(dplyr); library(readr)})
dir.create("my_results", showWarnings = FALSE)
h_all <- read_csv("inputs/MR_uncapped_harmonized_data.csv", show_col_types = FALSE)   # all rows; Steiger below uses all rows, as in the manuscript script
h <- h_all %>% filter(mr_keep)
h$id.exposure <- h$exposure; h$id.outcome <- "EC"
res <- mr(as.data.frame(h), method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
res <- res %>% mutate(OR = exp(b), OR_lo = exp(b - 1.96 * se), OR_hi = exp(b + 1.96 * se))
write_csv(res, "my_results/mr_main.csv")
write_csv(mr_heterogeneity(as.data.frame(h)), "my_results/mr_heterogeneity.csv")
write_csv(mr_pleiotropy_test(as.data.frame(h)), "my_results/mr_egger_intercept.csv")
# Steiger directionality: same calls as the manuscript script (r.outcome from the log-odds, not approximated), on all harmonised rows as in the original
h <- h_all
h$units.exposure <- "SD"; h$units.outcome <- "log odds"
z <- h$beta.exposure / h$se.exposure; h$r.exposure <- sqrt(z^2 / (z^2 + h$samplesize.exposure))   # from beta/se: pval.exposure is floored at 1e-200
h$r.outcome  <- get_r_from_lor(lor = h$beta.outcome, af = h$eaf.outcome, ncase = h$ncase.outcome,
                               ncontrol = h$ncontrol.outcome, prevalence = h$ncase.outcome / h$samplesize.outcome)
write_csv(directionality_test(as.data.frame(h)), "my_results/mr_steiger.csv")
print(as.data.frame(res %>% transmute(exposure, method, nsnp, OR = round(OR, 3), lo = round(OR_lo, 3), hi = round(OR_hi, 3), P = signif(pval, 3))), row.names = FALSE)
