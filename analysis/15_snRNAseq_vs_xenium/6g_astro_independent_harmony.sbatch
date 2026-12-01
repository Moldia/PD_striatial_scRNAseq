#!/bin/bash
#SBATCH --job-name=astro_harm_cmp
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=150G
#SBATCH --time=3:00:00
#SBATCH --output=logs/slurm_astro_harmony_%j.out
#SBATCH --error=logs/slurm_astro_harmony_%j.err
#SBATCH --nice=10000
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal

source $(conda info --base)/etc/profile.d/conda.sh
conda activate rapids_singlecell

cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/analysis/15_snRNAseq_vs_xenium
python 6g_astro_independent_harmony_run.py
