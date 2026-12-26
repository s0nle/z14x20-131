#!/bin/bash
#SBATCH -J z132
#SBATCH -p 128x24
#SBATCH -N 1
#SBATCH -c 24
#SBATCH --mem=100G
#SBATCH --time=4-12:00:00
#SBATCH --array=0-2
#SBATCH -o logs/z132_%A_%a.out
# 3 nodes x 24 cores = the 72-core limit for open-access users. Each array task runs 24 chunks at a time.
cd "$SLURM_SUBMIT_DIR"; python3 -u run132.py run 24
