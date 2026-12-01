#!/bin/bash
#SBATCH --job-name=rev_py
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/run_py_%x_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/logs/run_py_%x_%j.err
# Generic runner for light scripts. Usage: sbatch -J <name> slurm/run_py.sbatch <script.py> [args...]
# Set ENV=deck to use the deck_rev env (pymupdf, python-pptx) instead of rapids_singlecell.
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision
if [ "${ENV:-rapids}" = "deck" ]; then P=~/.local/share/mamba/envs/deck_rev/bin/python; else P=~/miniconda3/envs/rapids_singlecell/bin/python; fi
$P "$@"
