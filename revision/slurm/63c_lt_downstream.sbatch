#!/bin/bash
#SBATCH --job-name=63c_lt_downstream
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/63c_lt_downstream_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/63c_lt_downstream_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python scripts/32_sex_upr_external.py
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python scripts/34a_state_fractions_by_region.py
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python scripts/40_upr_reactive_covariates.py fullard2024_multiregion
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python scripts/10_report_figures.py
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python scripts/62_extended_data_tables_revision.py
