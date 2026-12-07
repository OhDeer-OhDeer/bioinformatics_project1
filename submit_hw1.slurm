#!/bin/bash
#SBATCH --job-name=cbb
#SBATCH --account=dspg_viz
#SBATCH --partition=normal_q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:15:00

source ~/miniconda3/bin/activate
conda activate bioinformatics

python project_runner.py