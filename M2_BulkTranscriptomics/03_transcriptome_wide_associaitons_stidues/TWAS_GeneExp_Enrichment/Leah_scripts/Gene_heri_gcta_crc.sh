#!/bin/bash
#SBATCH --job-name=h2_gtex
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=7-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2023,cpu2019,theia

#Rscript Gene_heri_gcta_crc_eur.R $1 $2

#Rscript Gene_heri_gcta_crc_asian.R $1 $2

Rscript Gene_heri_gcta_gtex.R $1 $2
