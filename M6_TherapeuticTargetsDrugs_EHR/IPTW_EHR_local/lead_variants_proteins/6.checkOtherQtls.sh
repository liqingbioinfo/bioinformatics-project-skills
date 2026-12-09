#!/bin/bash
#SBATCH --job-name=xqtl
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2023,theia,mtst

#conda activate IOBR
Rscript 6.checkOtherQtls.r
