#!/bin/bash
#SBATCH --job-name=rev_liana
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/run_liana_%x_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/run_liana_%x_%j.err
# Runs a script in the liana environment (LIANA 1.7, decoupler, pydeseq2). Usage: sbatch -J <name> slurm/run_liana.sbatch <script.py> [args...]
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
~/miniconda3/envs/liana/bin/python "$@"
