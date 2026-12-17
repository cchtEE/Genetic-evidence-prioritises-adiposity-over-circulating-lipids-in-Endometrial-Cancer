# Task 5 | Leave-out sensitivity: drop the 12q24 locus and/or the APOE-TOMM40-NECTIN2 region and re-estimate (univariable and four-exposure MVMR).
# Reproduces: Supplementary Table S7c; four-exposure LDL MVMR-IVW 0.81 without the APOE-region variant (rs8103315), 0.86 without 12q24 (rs11065987). Run: Rscript scripts/05_pleiotropic_loci_sensitivity.R
suppressPackageStartupMessages({library(data.table); library(TwoSampleMR); library(MendelianRandomization)})
set.seed(1); PARS <- default_parameters(); PARS$nboot <- 10000
dir.create("my_results", showWarnings = FALSE)
pos <- fread("inputs/snp_positions.csv")   # chr / bp (GRCh37, 1000 Genomes EUR) for every instrument variant
flag <- function(chr, bp) fifelse(chr == 12 & bp >= 111.3e6 & bp <= 113.2e6, "12q24", fifelse(chr == 19 & bp >= 44.9e6 & bp <= 45.9e6, "APOE", ""))
h <- as.data.table(read.csv("inputs/MR_uncapped_harmonized_data.csv"))[mr_keep == TRUE]
h[, region := flag(pos[match(h$SNP, SNP)]$chr, pos[match(h$SNP, SNP)]$bp)]
out <- list()
for (e in unique(h$exposure)) for (drop in list(character(0), "12q24", "APOE", c("12q24", "APOE"))) {
  d <- as.data.frame(h[exposure == e & !(region %in% drop)]); d$id.exposure <- e; d$id.outcome <- "ec"
  r <- mr(d, method_list = c("mr_ivw", "mr_weighted_median"), parameters = PARS)
  out[[length(out) + 1]] <- data.table(analysis = "univariable", exposure = e, removed = if (length(drop)) paste(drop, collapse = "+") else "none",
    n_removed = sum(h[exposure == e]$region %in% drop), method = r$method, OR = exp(r$b), lo = exp(r$b - 1.96 * r$se), hi = exp(r$b + 1.96 * r$se), P = r$pval)
}
x <- readRDS("inputs/MVMR_4exposure_inputs.rds"); reg <- flag(pos[match(x$snps, SNP)]$chr, pos[match(x$snps, SNP)]$bp)
for (drop in list(character(0), "12q24", "APOE", c("12q24", "APOE"))) {
  k <- which(!(reg %in% drop))
  f <- mr_mvivw(mr_mvinput(bx = x$bx[k, ], bxse = x$bxse[k, ], by = x$by[k], byse = x$byse[k]))
  out[[length(out) + 1]] <- data.table(analysis = "four-exposure MVMR", exposure = colnames(x$bx), removed = if (length(drop)) paste(drop, collapse = "+") else "none",
    n_removed = length(x$by) - length(k), method = "MVMR-IVW", OR = exp(f@Estimate), lo = exp(f@CILower), hi = exp(f@CIUpper), P = f@Pvalue)
}
o <- rbindlist(out); o[, c("OR", "lo", "hi") := lapply(.SD, round, 3), .SDcols = c("OR", "lo", "hi")]; o[, P := signif(P, 3)]
fwrite(o, "my_results/MR_pleiotropic_loci_sensitivity.csv")
print(o[grepl("LDL", exposure) | exposure %in% c("BMI", "ApoB")], row.names = FALSE)
