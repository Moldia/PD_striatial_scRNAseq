#!/bin/bash
#SBATCH --job-name=rev24b_stage
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --array=0-3
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/24b_braak_stage_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/24b_braak_stage_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
CT=(Astrocytes Microglia Oligodendrocytes OPCs)
~/.local/share/mamba/envs/mast_rev/bin/Rscript analysis/11_neuropathology_and_clinical/24b_braak_stage_de.R ${CT[$SLURM_ARRAY_TASK_ID]} results/24_braak_stage/donor_stage.csv results/24_braak_stage/limma
