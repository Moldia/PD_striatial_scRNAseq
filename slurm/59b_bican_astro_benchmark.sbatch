#!/bin/bash
#SBATCH --job-name=rev59b_bican
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=180G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/59b_bican_astro_benchmark_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/59b_bican_astro_benchmark_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
~/miniconda3/envs/rapids_singlecell/bin/python analysis/03_subclustering_and_annotation/59b_bican_astro_benchmark.py
