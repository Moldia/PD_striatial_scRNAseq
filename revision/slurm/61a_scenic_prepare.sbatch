#!/bin/bash
#SBATCH --job-name=61a_scenic_prep
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/61a_scenic_prep_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/61a_scenic_prep_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
~/miniconda3/envs/rapids_singlecell/bin/python scripts/61a_scenic_prepare.py
