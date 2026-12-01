#!/bin/bash
#SBATCH --job-name=rev20b_amy
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --array=0-7
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/20b_amyloid_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/20b_amyloid_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
DS=(Astrocytes_Putamen Astrocytes_Caudate Microglia_Putamen Microglia_Caudate Oligodendrocytes_Putamen Oligodendrocytes_Caudate OPCs_Putamen OPCs_Caudate)
E=~/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/11_neuropathology_and_clinical/20b_amyloid_edger.R results/05_de/inputs/${DS[$SLURM_ARRAY_TASK_ID]} results/20_amyloid/donor_amyloid.csv results/20_amyloid/edger
