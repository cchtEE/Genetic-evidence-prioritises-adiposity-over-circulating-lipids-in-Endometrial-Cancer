# Task 4 | Four-exposure multivariable MR (BMI, HDL-C, LDL-C, triglycerides) from the frozen 115-variant input matrix (jointly clumped on exact P, 2026-12-09).
# Reproduces: Table 2 (MVMR-IVW, MVMR-Egger, MVMR-median, MVMR-Lasso), conditional F-statistics and Q_A.
# Run: Rscript scripts/04_mvmr_four_exposure.R
suppressPackageStartupMessages({library(MVMR); library(MendelianRandomization)})
set.seed(1); dir.create("my_results", showWarnings = FALSE)
x <- readRDS("inputs/MVMR_4exposure_inputs.rds"); labs <- colnames(x$bx)
fm <- format_mvmr(BXGs = x$bx, BYG = x$by, seBXGs = x$bxse, seBYG = x$byse, RSID = rownames(x$bx))
Fc <- strength_mvmr(fm, gencov = 0); Q <- pleiotropy_mvmr(fm, gencov = 0)
inp <- mr_mvinput(bx = x$bx, bxse = x$bxse, by = x$by, byse = x$byse)
add <- function(lab, fit) data.frame(method = lab, exposure = labs, nsnp = length(x$by), OR = exp(fit@Estimate), lo = exp(fit@CILower), hi = exp(fit@CIUpper), P = fit@Pvalue)
iv <- mr_mvivw(inp); eg <- mr_mvegger(inp, orientate = 1); md <- mr_mvmedian(inp); la <- mr_mvlasso(mr_mvinput(bx = x$bx, bxse = x$bxse, by = x$by, byse = x$byse, snps = rownames(x$bx)))
tab <- rbind(add("MVMR-IVW (MendelianRandomization)", iv),
             data.frame(method = "MVMR-Egger", exposure = labs, nsnp = length(x$by), OR = exp(eg@Estimate), lo = exp(eg@Estimate - 1.96 * eg@StdError.Est), hi = exp(eg@Estimate + 1.96 * eg@StdError.Est), P = eg@Pvalue.Est),
             add("MVMR-median", md), add("MVMR-Lasso", la))
tab[, c("OR", "lo", "hi")] <- round(tab[, c("OR", "lo", "hi")], 3); tab$P <- signif(tab$P, 3)
write.csv(tab, "my_results/MVMR_4exposure_results.csv", row.names = FALSE)
fq <- data.frame(exposure = labs, conditional_F = as.numeric(unlist(Fc)), Q_A = Q$Qstat, Q_df = nrow(x$bx) - length(labs), Q_P = Q$Qpval, nsnp = nrow(x$bx))
write.csv(fq, "my_results/MVMR_4exposure_F_Q.csv", row.names = FALSE)
cat("MVMR-Lasso kept", length(la@ValidSNPs), "of", length(x$by), "variants (reference: 105 of 115; 10 excluded)\n")
print(tab, row.names = FALSE); print(fq, row.names = FALSE)
