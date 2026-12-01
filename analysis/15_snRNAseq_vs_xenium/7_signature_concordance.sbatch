#!/bin/bash
#SBATCH --job-name=sig_concord
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=150G
#SBATCH --time=1:30:00
#SBATCH --output=logs/slurm_sig_concordance_%j.out
#SBATCH --error=logs/slurm_sig_concordance_%j.err
#SBATCH --nice=10000
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal

source $(conda info --base)/etc/profile.d/conda.sh
conda activate rapids_singlecell

cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/analysis/15_snRNAseq_vs_xenium
python 7_signature_concordance_run.py
