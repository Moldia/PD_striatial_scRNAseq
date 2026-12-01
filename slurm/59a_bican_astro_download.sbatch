#!/bin/bash
#SBATCH --job-name=rev59a_bican
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/59a_bican_astro_download_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/59a_bican_astro_download_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
~/miniconda3/envs/rapids_singlecell/bin/python analysis/03_subclustering_and_annotation/59a_bican_astro_download.py
