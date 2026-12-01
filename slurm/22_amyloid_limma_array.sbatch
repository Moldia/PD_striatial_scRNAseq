#!/bin/bash
#SBATCH --job-name=rev22_amyde
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --array=0-3
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/22_amyloid_limma_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/22_amyloid_limma_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
CT=(Astrocytes Microglia Oligodendrocytes OPCs)
~/.local/share/mamba/envs/mast_rev/bin/Rscript analysis/11_neuropathology_and_clinical/22_amyloid_de_limma.R ${CT[$SLURM_ARRAY_TASK_ID]} results/20_amyloid/donor_amyloid.csv results/20_amyloid/limma
