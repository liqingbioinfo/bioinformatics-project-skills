#!/bin/bash
#SBATCH --job-name=meta1
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=40G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2013,cpu2019,theia

python meta_removenocommon1.py $1
