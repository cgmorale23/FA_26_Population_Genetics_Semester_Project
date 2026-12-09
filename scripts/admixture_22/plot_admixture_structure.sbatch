#!/usr/bin/env bash
#SBATCH --job-name=admx22_plot
#SBATCH --account=r01340
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/plot_%j.out
#SBATCH --error=/N/scratch/xta1/ZambiaElephants/slurm/logs/admixture_22/plot_%j.err

set -euo pipefail

ROOT="/N/scratch/xta1/ZambiaElephants"
module purge
module load gnu/14.2.0
module load python/3.12.4
python3 "$ROOT/slurm/scripts/admixture_22/plot_admixture_structure.py"
