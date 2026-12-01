#!/bin/bash
#SBATCH --job-name=rev13a_pdctrl
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --array=0-7
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/13a_pdctrl_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/13a_pdctrl_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
DS=(Astrocytes_Putamen Astrocytes_Caudate Microglia_Putamen Microglia_Caudate Oligodendrocytes_Putamen Oligodendrocytes_Caudate OPCs_Putamen OPCs_Caudate)
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/07_differential_expression/13a_pd_vs_control_edger_variants.R results/05_de/inputs/${DS[$SLURM_ARRAY_TASK_ID]} results/13_pd_vs_control
