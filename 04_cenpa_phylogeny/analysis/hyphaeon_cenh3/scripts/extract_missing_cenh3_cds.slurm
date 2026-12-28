#!/bin/bash
#SBATCH -J cenh3_cds_missing
#SBATCH -A HENDERSON-SL3-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH -o %x_%j.out
#SBATCH -e %x_%j.out
set -euo pipefail
cd "$HOME/rds/hpc-work/cenh3_cds_missing_20261228"
python3 extract_missing_cenh3_cds.py
