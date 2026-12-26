#!/bin/bash
#SBATCH -J chk132
#SBATCH -p 128x24
#SBATCH -N 1
#SBATCH -c 24
#SBATCH --mem=100G
#SBATCH --time=3-12:00:00
#SBATCH --array=0-2
#SBATCH -o slurm_%A_%a.out
cd "$SLURM_SUBMIT_DIR"; python3 -u chk.py run 24
