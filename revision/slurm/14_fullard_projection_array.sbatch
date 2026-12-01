#!/bin/bash
#SBATCH --job-name=rev14_proj
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --time=12:00:00
#SBATCH --array=0-1
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/14_proj_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/14_proj_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
CT=(Microglia Astrocytes)
~/miniconda3/envs/rapids_singlecell/bin/python scripts/14_fullard_projection_robustness.py ${CT[$SLURM_ARRAY_TASK_ID]}
