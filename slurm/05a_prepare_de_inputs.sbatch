#!/bin/bash
#SBATCH --job-name=rev05a_prep
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=160G
#SBATCH --time=04:00:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/05a_prepare_de_inputs_%j.out
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/logs/05a_prepare_de_inputs_%j.err
set -euo pipefail
cd /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum
~/miniconda3/envs/rapids_singlecell/bin/python analysis/07_differential_expression/05a_prepare_de_inputs.py
