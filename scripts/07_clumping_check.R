# Task 7 (new, 2026-12-09) | Re-clump the lipid instruments and compare with ours (reference_results/clumped_lipid_instruments.csv).
# Why: P values of the strongest lipid variants underflow to 0 when computed as 10^(-LOG10P), so clumping on P gave ties and PLINK
# picked index variants by file order. We now rank by the exact -log10 P, using the rank-preserving pseudo-P 10^(-LOG10P/20).
# The LD reference is the 1000 Genomes EUR panel restricted to the genome-wide significant variants (inputs/clumping/),
# which gives the same clumps as the full panel.
#
# ---- PLINK 1.9 is required ---------------------------------------------------------------------------------------------
# Download: https://www.cog-genomics.org/plink/1.9/  (choose the build for your system, e.g. "Windows 64-bit", and unzip it)
# Version used for the reference results: PLINK v1.9.2 64-bit (8 Dec 2026).
# Alternative without a manual download: remotes::install_github("MRCIEU/genetics.binaRies"), which bundles a PLINK 1.9 binary.
#
# Tell the script where PLINK is, in any one of these ways (checked in this order):
#   1. Command line:      Rscript scripts/07_clumping_check.R /path/to/plink
#                         e.g. Windows: Rscript scripts/07_clumping_check.R C:/plink_win64/plink.exe   (use / not \)
#   2. From the R console / RStudio, before running or sourcing this script:
#                         Sys.setenv(PLINK_BIN = "C:/plink_win64/plink.exe")
#   3. The genetics.binaRies package, if installed.
#   4. A program called "plink" on your PATH.
# WINDOWS: PuTTY (the SSH client) also installs a program called plink.exe, which is NOT the genetics software.
# The check below stops with a clear message if the program found is not PLINK 1.9.
# -------------------------------------------------------------------------------------------------------------------------
#
# Run: Rscript scripts/07_clumping_check.R  [path/to/plink]
suppressPackageStartupMessages({library(data.table); library(ieugwasr)})

args <- commandArgs(TRUE)
plink <- if (length(args) && nzchar(args[1])) args[1] else Sys.getenv("PLINK_BIN")
if (!nzchar(plink) && requireNamespace("genetics.binaRies", quietly = TRUE)) plink <- genetics.binaRies::get_plink_binary()
if (!nzchar(plink)) plink <- unname(Sys.which("plink"))
if (!nzchar(plink) || !file.exists(plink))
  stop("PLINK 1.9 not found. Download it from https://www.cog-genomics.org/plink/1.9/ and run:\n",
       "  Rscript scripts/07_clumping_check.R /path/to/plink\n",
       "or, from the R console: Sys.setenv(PLINK_BIN = \"/path/to/plink\")", call. = FALSE)
ver <- tryCatch(suppressWarnings(system2(plink, "--version", stdout = TRUE, stderr = TRUE)), error = function(e) "")
if (!any(grepl("^PLINK v1\\.9", ver)))
  stop("The program at\n  ", plink, "\nis not PLINK 1.9 (it reported: ", paste(head(ver, 1), collapse = ""), ").\n",
       "On Windows this is often PuTTY's plink.exe. Download PLINK 1.9 from https://www.cog-genomics.org/plink/1.9/ ",
       "and give its full path.", call. = FALSE)
cat("Using", ver[grepl("^PLINK v1\\.9", ver)][1], "at", plink, "\n\n")

bfile <- "inputs/clumping/1000G_EUR_gws_subset"; panel <- fread(paste0(bfile, ".bim"), header = FALSE)$V2
ref <- fread("reference_results/clumped_lipid_instruments.csv"); out <- list(); dir.create("my_results", showWarnings = FALSE)
for (t in c("HDL_C", "LDL_C", "Total_TG", "Total_C", "ApoB")) {
  g <- fread(sprintf("inputs/clumping/%s_gws_variants.csv.gz", t))[ID %in% panel]
  cl <- ld_clump(data.frame(rsid = g$ID, pval = 10^(-g$LOG10P / 20), id = t), clump_r2 = 0.001, clump_kb = 10000, clump_p = 1,
                 bfile = bfile, plink_bin = plink)
  cl <- cl[!duplicated(cl$rsid), ]; r <- ref[exposure == t]$SNP
  cat(sprintf("%-9s GWS in panel %6d | clumped %4d | reference %4d | identical: %s\n", t, nrow(g), nrow(cl), length(r), setequal(cl$rsid, r)))
  out[[t]] <- data.table(exposure = t, SNP = cl$rsid)
  # the old (buggy) way, for comparison: P recomputed from LOG10P, floored at 1e-200 as TwoSampleMR::format_data does
  old <- ld_clump(data.frame(rsid = g$ID, pval = pmax(10^(-g$LOG10P), 1e-200), id = t), clump_r2 = 0.001, clump_kb = 10000, clump_p = 1,
                  bfile = bfile, plink_bin = plink)
  cat(sprintf("          old method would give %d instruments, %d different from the corrected set\n", nrow(old), length(setdiff(old$rsid, cl$rsid))))
}
fwrite(rbindlist(out), "my_results/clumped_lipid_instruments.csv")
ld <- out[["LDL_C"]]$SNP
cat("\nLDL index variant at APOE: rs1065853 (-log10 P 2045, proxy of rs7412) in corrected set:", "rs1065853" %in% ld,
    "| rs6857 (-log10 P 397, the old file-order pick):", "rs6857" %in% ld, "\n")
