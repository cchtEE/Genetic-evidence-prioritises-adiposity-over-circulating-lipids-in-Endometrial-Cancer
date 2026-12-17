#!/bin/bash
# Run from the package folder:  bash scripts/run_all.sh
set -e
Rscript scripts/01_mr_univariable.R
Rscript scripts/02_mr_additional_estimators.R
Rscript scripts/04_mvmr_four_exposure.R
Rscript scripts/05_pleiotropic_loci_sensitivity.R
Rscript scripts/03_mrpresso.R 1000
Rscript scripts/06_compare_with_reference.R
# optional, needs PLINK:  Rscript scripts/07_clumping_check.R /path/to/plink
