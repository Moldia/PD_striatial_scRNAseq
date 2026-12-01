#!/bin/bash
#SBATCH --job-name=comp_div_glia
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=2:00:00
#SBATCH --output=logs/slurm_composition_divergence_glia_%j.out
#SBATCH --error=logs/slurm_composition_divergence_glia_%j.err
#SBATCH --nice=10000
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal

source $(conda info --base)/etc/profile.d/conda.sh
conda activate rapids_singlecell

cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/analysis/15_snRNAseq_vs_xenium
python 8b_composition_divergence_glia_run.py
