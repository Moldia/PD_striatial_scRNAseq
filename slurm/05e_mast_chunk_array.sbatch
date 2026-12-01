#!/bin/bash
#SBATCH --job-name=rev05e_mastre
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=23:59:00
#SBATCH --array=0-59
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/05e_mastre_%A_%a.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/05e_mastre_%A_%a.err
# MAST_RE for the PD vs Control datasets that exceed 24 h in 05b: 5 datasets x 12 gene chunks = 60 tasks.
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
DS=(Astrocytes_Putamen Astrocytes_Caudate Oligodendrocytes_Putamen Oligodendrocytes_Caudate OPCs_Putamen); N=12
i=$SLURM_ARRAY_TASK_ID; ds=${DS[$((i/N))]}; ch=$((i%N))
E=/ictstr01/home/icb/sergio.salas/.local/share/mamba/envs/mast_rev
$E/bin/Rscript analysis/07_differential_expression/05e_mast_chunk.R results/05_de/inputs/$ds PD_vs_Control results/05_de/out $SLURM_CPUS_PER_TASK re $ch $N
