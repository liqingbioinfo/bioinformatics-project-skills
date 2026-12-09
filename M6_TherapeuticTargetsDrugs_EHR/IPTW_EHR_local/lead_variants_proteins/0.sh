#!/bin/bash
#SBATCH --job-name=curate
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=60G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=1-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2013,cpu2019,theia,bigmem

python 0.Qing_SUSIE_results_Curate.py $1
