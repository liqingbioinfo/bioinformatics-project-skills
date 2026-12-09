#!/bin/bash
#SBATCH --job-name=cochran_Q
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0

#conda activate polyfun
#python $1 $2 $3 # $1 = 4.2.xqtls.meta.py, $2=[0,6] for tissue, $3=[0,2] for xqtl

Rscript Heterogenity_I2_Q_pQTLs.R $1
