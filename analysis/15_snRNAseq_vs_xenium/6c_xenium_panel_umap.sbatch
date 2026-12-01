#!/bin/bash
#SBATCH --job-name=panel_umap
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=2:00:00
#SBATCH --output=logs/slurm_panel_umap_%j.out
#SBATCH --error=logs/slurm_panel_umap_%j.err
#SBATCH --nice=10000
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal

source $(conda info --base)/etc/profile.d/conda.sh
conda activate rapids_singlecell

cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/analysis/15_snRNAseq_vs_xenium
python 6c_xenium_panel_umap_run.py
