#!/bin/bash
#SBATCH --job-name=merge
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=48G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=1-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2013,cpu2019,theia,bigmem

python 3.1.Merge_GWAS_PQTLs_results.py $1
