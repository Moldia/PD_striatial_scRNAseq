#!/bin/bash
#SBATCH --job-name=rev05b_mast
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=23:59:00
#SBATCH --array=0-23%8
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/05b_mast_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/05b_mast_%A_%a.err
# 4 cell types x 2 regions x 3 comparisons = 24 tasks
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
CTS=(Astrocytes Microglia Oligodendrocytes OPCs); REG=(Putamen Caudate); CMP=(PD_vs_Control UPR_vs_Other Reactive_vs_Other)
i=$SLURM_ARRAY_TASK_ID; ct=${CTS[$((i/6))]}; rg=${REG[$(((i/3)%2))]}; cp=${CMP[$((i%3))]}
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/07_differential_expression/05b_mast_edger.R results/05_de/inputs/${ct}_${rg} $cp results/05_de/out $SLURM_CPUS_PER_TASK
