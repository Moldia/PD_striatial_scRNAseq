#!/bin/bash
#SBATCH --job-name=rev13d_mastvar
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=23:00:00
#SBATCH --array=0-39
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/13d_mastvar_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/13d_mastvar_%A_%a.err
# 8 datasets x 5 variants = 40 tasks (MAST fixed first, then the donor x region random-effect model)
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
DS=(Astrocytes_Putamen Astrocytes_Caudate Microglia_Putamen Microglia_Caudate Oligodendrocytes_Putamen Oligodendrocytes_Caudate OPCs_Putamen OPCs_Caudate)
VAR=(V2_nocov V3_PDother_vs_ctrl V4_PDupr_vs_ctrl V5_PDreactive_vs_ctrl V6_PD_vs_ctrlOther)
d=${DS[$((SLURM_ARRAY_TASK_ID % 8))]}; v=${VAR[$((SLURM_ARRAY_TASK_ID / 8))]}
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/07_differential_expression/13d_mast_variants.R results/05_de/inputs/$d $v results/13_pd_vs_control/mast_variants $SLURM_CPUS_PER_TASK
