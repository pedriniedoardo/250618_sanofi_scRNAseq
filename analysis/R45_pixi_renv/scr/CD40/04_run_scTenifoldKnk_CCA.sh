#!/bin/bash
#SBATCH --job-name=simKO_CCA
#SBATCH --account pedrini.edoardo
#SBATCH --mem=128GB  # amout of RAM in MB required (and max ram available).
#SBATCH --time=INFINITE  ## OR #SBATCH --time=10:00 means 10 minutes OR --time=01:00:00 means 1 hour
#SBATCH --ntasks=30  # number of required cores
#SBATCH --nodes=1  # not really useful for not mpi jobs
#SBATCH --mail-type=FAIL ## BEGIN, END, FAIL or ALL
#SBATCH --error="%x_%j.err"
#SBATCH --output="%x_%j.out"

# usage (from the project root, analysis/R45_pixi_renv):
# sbatch --job-name=simKO_CCA_CD40 scr/CD40/04_run_scTenifoldKnk_CCA.sh CD40
# sbatch --job-name=simKO_CCA_CD40LG scr/CD40/04_run_scTenifoldKnk_CCA.sh CD40LG

GENE=${1:-CD40}
SUBSET=CCA
PROJECT_ROOT=/beegfs/scratch/ric.cosr/pedrini.edoardo/project_edoardo/250618_sanofi_scRNAseq/analysis/R45_pixi_renv

echo "my job start now: KO ${GENE} in ${SUBSET}"
date

# select R via pixi, then run from the project root so .Rprofile activates renv
cd ${PROJECT_ROOT}
pixi run Rscript scr/CD40/04_run_scTenifoldKnk_CCA.R ${GENE}

date
