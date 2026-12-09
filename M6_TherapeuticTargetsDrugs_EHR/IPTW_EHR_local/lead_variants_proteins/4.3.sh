#!/bin/bash
#SBATCH --job-name=coloc
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=1-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2013,cpu2019,theia,bigmem

module load R/4.2.0
python 4.3.coloc_qing_script.R
