#!/bin/bash
#SBATCH --job-name=decode1
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2019,theia,mtst

#conda activate MR
Rscript MR-V1.decode.r $1
#Rscript MR-V2.decode.r $1
#Rscript MR-V3.decode.r $1
