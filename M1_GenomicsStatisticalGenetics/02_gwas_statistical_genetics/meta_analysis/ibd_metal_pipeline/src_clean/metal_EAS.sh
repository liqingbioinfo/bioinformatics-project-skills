#!/bin/bash

#SBATCH --job-name=EASmeta
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=40G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0

/path/to/generic-metal/metal      metal_EAS_cd.txt
/path/to/generic-metal/metal      metal_EAS_uc.txt
/path/to/generic-metal/metal      metal_EAS_ibd.txt