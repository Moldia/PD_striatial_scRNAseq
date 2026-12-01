#!/bin/bash
#SBATCH --job-name=rev_report
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/finalize_report_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/finalize_report_%j.err
# Rebuild DE summary, report figures and the HTML report (run after the MAST array finishes).
set -uo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
P=~/miniconda3/envs/rapids_singlecell/bin/python
$P analysis/07_differential_expression/05c_summarise_de.py && $P analysis/16_figures_tables_reports/10_report_figures.py && $P analysis/16_figures_tables_reports/11_build_report_html.py
