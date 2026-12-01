#!/bin/bash
#SBATCH --job-name=panel_suff
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=180G
#SBATCH --time=10:00:00
#SBATCH --output=logs/slurm_panel_sufficiency_%j.out
#SBATCH --error=logs/slurm_panel_sufficiency_%j.err
#SBATCH --nice=10000
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal

source $(conda info --base)/etc/profile.d/conda.sh
conda activate rapids_singlecell

cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/analysis/15_snRNAseq_vs_xenium
python 6_xenium_panel_sufficiency_run.py
