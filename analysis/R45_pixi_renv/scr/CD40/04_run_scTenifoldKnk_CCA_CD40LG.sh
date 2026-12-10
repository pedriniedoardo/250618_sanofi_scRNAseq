#!/bin/bash
#SBATCH --job-name=simKO_CCA_CD40LG
#SBATCH --account pedrini.edoardo
#SBATCH --mem=32GB  # peak RSS in the test runs was ~13GB
#SBATCH --time=01:00:00  # test runs took ~3 min
#SBATCH --ntasks=10  # number of required cores (one per network, nNet = 10)
#SBATCH --nodes=1  # not really useful for not mpi jobs
#SBATCH --mail-type=FAIL ## BEGIN, END, FAIL or ALL
#SBATCH --error="%x_%j.err"
#SBATCH --output="%x_%j.out"

# usage (from the project root, analysis/R45_pixi_renv):
# sbatch scr/CD40/04_run_scTenifoldKnk_CCA_CD40LG.sh

GENE=CD40LG
SUBSET=CCA
PROJECT_ROOT=/beegfs/scratch/ric.cosr/pedrini.edoardo/project_edoardo/250618_sanofi_scRNAseq/analysis/R45_pixi_renv

echo "my job start now: KO ${GENE} in ${SUBSET}"
date

# select R via pixi, then run from the project root so .Rprofile activates renv
cd ${PROJECT_ROOT}
pixi run Rscript scr/CD40/04_run_scTenifoldKnk_CCA_CD40LG.R

date
