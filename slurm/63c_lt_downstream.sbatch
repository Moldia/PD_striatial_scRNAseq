#!/bin/bash
#SBATCH --job-name=63c_lt_downstream
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/63c_lt_downstream_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/63c_lt_downstream_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python analysis/11_neuropathology_and_clinical/32_sex_upr_external.py
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python analysis/04_composition/34a_state_fractions_by_region.py
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python analysis/06_donor_stratification/40_upr_reactive_covariates.py fullard2024_multiregion
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python analysis/16_figures_tables_reports/10_report_figures.py
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python analysis/16_figures_tables_reports/62_extended_data_tables_revision.py
