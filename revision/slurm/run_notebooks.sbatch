#!/bin/bash
#SBATCH --job-name=rev_nbexec
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/run_notebooks_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/run_notebooks_%j.err
# Usage: sbatch slurm/run_notebooks.sbatch 01_metadata_covariates.ipynb [more.ipynb ...]
set -uo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/notebooks
for nb in "$@"; do
  echo "== $nb"
  ~/miniconda3/envs/rapids_singlecell/bin/jupyter nbconvert --to notebook --execute --inplace \
     --ExecutePreprocessor.timeout=-1 --ExecutePreprocessor.kernel_name=rapids "$nb" && echo "OK $nb" || echo "FAIL $nb"
done
