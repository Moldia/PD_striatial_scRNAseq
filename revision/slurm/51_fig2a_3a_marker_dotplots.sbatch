#!/bin/bash
#SBATCH --job-name=rev51_dots
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=01:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/51_fig2a_3a_marker_dotplots_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/51_fig2a_3a_marker_dotplots_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
~/miniconda3/envs/rapids_singlecell/bin/python scripts/51_fig2a_3a_marker_dotplots.py
