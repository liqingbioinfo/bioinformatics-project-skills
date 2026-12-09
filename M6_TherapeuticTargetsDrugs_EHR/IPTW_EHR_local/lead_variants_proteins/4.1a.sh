#!/bin/bash
#SBATCH --job-name=coloc_p
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=80G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=1-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2013,cpu2019,theia,bigmem,mtst

python 4.1a.pqtls.tss500k.py
