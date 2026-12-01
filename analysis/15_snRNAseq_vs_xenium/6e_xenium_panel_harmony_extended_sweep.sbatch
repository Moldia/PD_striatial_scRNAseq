#!/bin/bash
#SBATCH --job-name=panel_harm_ext
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=150G
#SBATCH --time=3:00:00
#SBATCH --output=logs/slurm_panel_harmony_ext_%j.out
#SBATCH --error=logs/slurm_panel_harmony_ext_%j.err
#SBATCH --nice=10000
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal

source $(conda info --base)/etc/profile.d/conda.sh
conda activate rapids_singlecell

cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/analysis/15_snRNAseq_vs_xenium
python 6e_xenium_panel_harmony_extended_sweep.py
