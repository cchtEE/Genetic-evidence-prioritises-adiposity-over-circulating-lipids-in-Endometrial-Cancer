# Replication package: body mass index, circulating lipids and endometrial cancer (Mendelian randomisation)

This repository contains the R scripts used for the Mendelian randomisation (MR) analyses of the manuscript
**"Genetic Evidence Prioritises Adiposity Over Circulating Lipids in the Shared Metabolic Architecture of Endometrial
Cancer: A Mendelian Randomisation Study"**.

The analyses ask whether genetically predicted **body mass index (BMI)** and five **lipid traits** (HDL cholesterol,
LDL cholesterol, total cholesterol, triglycerides and apolipoprotein B) are causally associated with **endometrial cancer**.

The scripts start from frozen, harmonised instrument files in `inputs/`. Each script reproduces one table or check of the
manuscript, writes its output to `my_results/`, and can be compared with the authors' output in `reference_results/`.

---

## Data sources

| Data | Source |
|---|---|
| Endometrial cancer (outcome) | GWAS meta-analysis of Ramachandran et al. (2025): 17,278 cases and 289,180 controls (GWAS Catalog GCST90454186) |
| Lipid traits (exposures) | Nightingale NMR biomarkers in UK Biobank, public release of Alasoo and Rahu (Zenodo, doi:10.5281/zenodo.13821209) |
| BMI (exposure) | GIANT consortium: OpenGWAS `ieu-a-2` for the univariable MR; European-ancestry GIANT summary statistics for the multivariable MR |
| LD reference for clumping | 1000 Genomes Phase 3, European samples (n = 489), restricted to the genome-wide significant lipid variants |

All results are odds ratios (OR) per 1 SD increase in the genetically predicted exposure.

---

## Folder structure

```
scripts/              R scripts 00-07 and run_all.sh (run from the top-level folder)
inputs/               frozen input data
  MR_uncapped_harmonized_data.csv     harmonised SNP-exposure and SNP-outcome effects (scripts 01, 02, 03, 05)
  MVMR_4exposure_inputs.rds           115-variant matrix for the four-exposure MVMR (scripts 04, 05)
  snp_positions.csv                   chromosome / position (GRCh37) of every instrument (script 05)
  clumping/                           genome-wide significant lipid variants and the 1000G EUR PLINK files (script 07)
reference_results/    the authors' results, used by script 06 and for comparison by eye
my_results/           created by the scripts; your results
```

---

## Requirements

- **R** (tested with R 4.5) and the packages installed by `scripts/00_install_packages.R`:
  TwoSampleMR, MVMR, MRPRESSO, MendelianRandomization, mr.raps, ieugwasr, data.table, dplyr, readr.
- **PLINK 1.9** (script 07 only): download from <https://www.cog-genomics.org/plink/1.9/>.
  The reference results were produced with PLINK v1.9.2 64-bit (8 Dec 2026). The download is a compressed file:
  extract it and give script 07 the path to the `plink` (`plink.exe` on Windows) program inside.

---

## How to run

Open a terminal in the top-level folder of the package (the one that contains `scripts/`, `inputs/` and
`reference_results/`).

### Quick run: all analyses at once

After installing the packages (`Rscript scripts/00_install_packages.R`), run:

```
bash scripts/run_all.sh
```

This runs scripts 01, 02, 04, 05, then 03 (MR-PRESSO) with **1,000 simulations** as a quick check, and finally 06
(comparison with the reference). It stops at the first error. Script 07 is not included, because it needs PLINK; run it
separately (see below).

Note that MR-PRESSO with 1,000 simulations is not the final run: its outlier test is unstable and may not match
`reference_results/`. For the manuscript results, run script 03 with 10,000 simulations as shown below. On Windows,
`run_all.sh` needs a bash shell, such as Git Bash or WSL; otherwise run the scripts one by one.

### Step by step

```
Rscript scripts/00_install_packages.R              # once
Rscript scripts/01_mr_univariable.R
Rscript scripts/02_mr_additional_estimators.R
Rscript scripts/03_mrpresso.R 10000                # the number of simulations is required for the final run (see below)
Rscript scripts/04_mvmr_four_exposure.R
Rscript scripts/05_pleiotropic_loci_sensitivity.R
Rscript scripts/06_compare_with_reference.R
Rscript scripts/07_clumping_check.R /path/to/plink
```

Scripts 01-05 are independent of each other; script 06 must be run after them. Script 07 is a separate check.

| Script | Approximate run time |
|---|---|
| 00 | 10-15 min |
| 01, 04, 06 | < 1 min |
| 02, 05 | a few minutes (10,000 bootstraps) |
| 03 | ~30-40 min with 1,000 simulations; several hours with 10,000 |
| 07 | a few minutes |

---

## What each script does

### 00_install_packages.R: install the R packages
Installs the CRAN and GitHub packages used by the scripts. If `mr.raps` fails to install from CRAN, it is installed
from GitHub. At the end it prints `OK` and the version, or `MISSING`, for each package. **Check that none are missing**:
if `mr.raps` is missing, script 02 runs without errors but writes an empty results file.

### 01_mr_univariable.R: main univariable MR (Table 1)
For each of the six exposures separately, estimates the effect on endometrial cancer with three methods:
- **Inverse-variance weighted (IVW)**, multiplicative random effects: the primary estimate.
- **MR-Egger**: allows directional pleiotropy, provided it is independent of instrument strength.
- **Weighted median**: valid if less than half of the weight comes from invalid instruments.

It also runs three diagnostics: **Cochran's Q** (heterogeneity between instruments), the **MR-Egger intercept**
(directional pleiotropy) and the **Steiger directionality test** (whether the instruments explain more variance in the
exposure than in the outcome).

Outputs: `mr_main.csv`, `mr_heterogeneity.csv`, `mr_egger_intercept.csv`, `mr_steiger.csv`.

### 02_mr_additional_estimators.R: additional estimators and Steiger filtering (Supplementary Table S6)
Repeats the analysis with seven estimators: IVW (random and fixed effects), MR-Egger, weighted median, weighted mode,
simple mode and **MR-RAPS** (robust to many weak instruments). The standard errors of the median and mode methods use
10,000 bootstraps (`set.seed(1)`).

It then applies **per-SNP Steiger filtering**: instruments that explain more variance in endometrial cancer than in the
exposure are removed, and IVW is re-estimated (if more than 10 instruments remain).

Outputs: `MR_additional_estimators.csv`, `MR_steiger_filtered.csv`.

### 03_mrpresso.R: MR-PRESSO (Table 1, MR-PRESSO columns)
Runs MR-PRESSO for each exposure:
- **Global test**: is there more heterogeneity than expected by chance (horizontal pleiotropy)?
- **Outlier test**: which instruments are outliers?
- **Distortion test**: does removing them change the estimate significantly?

It reports the global P, the number of outliers and the outlier-corrected estimate (`corrected_b`, **on the log-odds
scale**; use `exp()` for the OR).

**Number of simulations:** given as an argument (`Rscript scripts/03_mrpresso.R 10000`). **If no number is given, for
example when the script is run line by line from the R console, it uses 1,000.** With 1,000 simulations MR-PRESSO warns
that the outlier test is unstable and may report more outliers. The manuscript uses **10,000**; from the R console, set
`nb <- 10000` instead of running the `commandArgs` line. The results file is saved after each exposure, so finished
exposures are kept if the run is interrupted.

Output: `mrpresso_nb<number of simulations>.csv`.

### 04_mvmr_four_exposure.R: four-exposure multivariable MR (Table 2)
Estimates the **direct** effect of BMI, HDL cholesterol, LDL cholesterol and triglycerides on endometrial cancer, each
conditional on the other three, using 115 jointly clumped variants. Estimators: MVMR-IVW, MVMR-Egger (oriented to BMI),
MVMR-median and MVMR-Lasso (the reference run keeps 105 of 115 variants).

It also reports **conditional F-statistics** (instrument strength for each exposure given the others; > 10 is
conventionally adequate) and the **Q_A statistic** (instrument validity). Both assume zero covariance between the
exposure effects (`gencov = 0`).

Total cholesterol and apolipoprotein B are not in this model, because they are close to linear combinations of the
other lipid fractions. The five pairwise BMI + lipid models of Table 2 are not part of this package.

Outputs: `MVMR_4exposure_results.csv`, `MVMR_4exposure_F_Q.csv`.

### 05_pleiotropic_loci_sensitivity.R: leave-out sensitivity for 12q24 and APOE (Supplementary Table S7c)
Two regions are known to be highly pleiotropic: **12q24** (chr12:111.3-113.2 Mb; SH2B3/ATXN2/BRAP) and
**APOE-TOMM40-NECTIN2** (chr19:44.9-45.9 Mb). The script repeats the univariable analysis (IVW and weighted median) and
the four-exposure MVMR-IVW after removing 12q24, APOE, or both.

Output: `MR_pleiotropic_loci_sensitivity.csv`.

### 06_compare_with_reference.R: compare your results with the reference
Compares your odds ratios with those in `reference_results/` and prints how many match within a tolerance of 0.005
(0.01 for script 02). Rows that differ are printed. Expected output:

```
Univariable MR: OR (IVW/Egger/median)      18/18 match
Four-exposure MVMR: OR                     16/16 match
Additional estimators (RAPS, mode, FE): OR 42/42 match
Leave-out-loci sensitivity: OR             64/64 match
```

Only odds ratios are compared. **MR-PRESSO and Steiger must be compared by eye**, with
`reference_results/MR_uncapped_mrpresso_nb10000.csv` and
`reference_results/MR_uncapped_steiger_directionality_proper.csv`.

### 07_clumping_check.R: re-clump the lipid instruments
Selecting independent instruments ("clumping") keeps the most significant variant in each LD region. For the strongest
lipid variants, P values computed as `10^(-LOG10P)` underflow to 0 (and TwoSampleMR floors them at 1e-200), so many
variants were tied and PLINK chose the index variant by file order instead of by strength. The corrected procedure
ranks variants by the exact -log10 P, using the rank-preserving pseudo-P `10^(-LOG10P/20)`.

The script re-clumps the five lipid traits (r² < 0.001, 10 Mb window, 1000G EUR) and, for each lipid, prints whether
your instrument set is identical to the reference. It also shows how many instruments the old method would have
changed, and checks that the LDL index variant at APOE is now rs1065853 (-log10 P 2045) rather than rs6857 (the old
file-order pick).

**Telling the script where PLINK is** (checked in this order):
1. Command line: `Rscript scripts/07_clumping_check.R /path/to/plink` (on Windows, use `/`, e.g. `C:/plink_win64/plink.exe`).
2. From the R console or RStudio: `Sys.setenv(PLINK_BIN = "/path/to/plink")` before running the script.
3. The `genetics.binaRies` package, if installed.
4. A program called `plink` on the PATH.

The script stops if the program found is not PLINK 1.9. **On Windows, PuTTY (the SSH client) installs a program also
called `plink.exe`**, which is not the genetics software and is often found first on the PATH.

Output: `clumped_lipid_instruments.csv`.

---

## Reproducibility notes

- Random seeds are fixed (`set.seed(1)` in scripts 02, 04 and 05; `set.seed(42)` in script 03), so bootstrap and
  simulation results are identical on every run.
- The weighted-median results differ slightly in the third decimal of the confidence interval between scripts 01
  (default 1,000 bootstraps) and 02/05 (10,000 bootstraps). The point estimates are identical.
- For the Steiger analyses, script 01 uses the case proportion in the GWAS sample as the prevalence, and script 02 uses
  a population prevalence of 3%.

## Scope

This package covers the MR analyses of the manuscript (Tables 1 and 2: four-exposure model; Supplementary Tables S6 and
S7c; instrument clumping). It does not include the pairwise multivariable models, leave-one-out analysis, genetic
correlation (LDSC), colocalisation and fine-mapping at 12q24, gene-level analyses (MAGMA, FUMA), TCGA analyses, or the
UK Biobank survival analysis (UK Biobank individual-level data cannot be redistributed).

## Licence and citation

The code in this repository is released under the [MIT Licence](LICENSE). The input data are derived from the public
summary statistics listed under *Data sources* and remain subject to the terms of their original providers. PLINK is not
part of this repository and is distributed under its own licence (GPLv3).

If you use this code, please cite the manuscript above.
