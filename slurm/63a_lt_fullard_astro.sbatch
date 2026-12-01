#!/bin/bash
#SBATCH --job-name=63a_lt_fullard_astro
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --time=12:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/63a_lt_fullard_astro_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/63a_lt_fullard_astro_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
/home/icb/sergio.salas/miniconda3/envs/rapids_singlecell/bin/python analysis/13_multiregion_and_external_cohorts/14_fullard_projection_robustness.py Astrocytes
