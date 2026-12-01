#!/bin/bash
#SBATCH --job-name=rev12_cov
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/12_covariates_explain_groups_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/12_covariates_explain_groups_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
~/miniconda3/envs/rapids_singlecell/bin/python analysis/06_donor_stratification/12_covariates_explain_groups.py
