#!/bin/bash
#SBATCH --job-name=rev59c_bican
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/59c_bican_astro_figure_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/59c_bican_astro_figure_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
~/miniconda3/envs/rapids_singlecell/bin/python analysis/03_subclustering_and_annotation/59c_bican_astro_figure.py
