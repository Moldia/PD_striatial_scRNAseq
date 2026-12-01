#!/bin/bash
#SBATCH --job-name=rev13c_mastfast
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=23:00:00
#SBATCH --array=0-3
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/13c_mastfast_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/13c_mastfast_%A_%a.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
DS=(Astrocytes_Putamen Astrocytes_Caudate Microglia_Putamen Microglia_Caudate)
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/07_differential_expression/13c_mast_fast.R results/05_de/inputs/${DS[$SLURM_ARRAY_TASK_ID]} PD_vs_Control results/13_pd_vs_control/mast_fast $SLURM_CPUS_PER_TASK
