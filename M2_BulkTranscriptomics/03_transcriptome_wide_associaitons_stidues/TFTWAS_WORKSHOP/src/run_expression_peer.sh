module load swig/4.2.1
module load gcc/10.3.0
module load StdEnv/2020
module load python/2.7.18


# Building PEER from scratch
cd /nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/build
cmake .. -DCMAKE_INSTALL_PREFIX=/nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/install
make install
export LD_LIBRARY_PATH=/nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/install/lib:$LD_LIBRARY_PATH
export PATH=/nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/install/bin:$PATH 




#!/bin/bash
#SBATCH --job-name=PEER
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0

#conda activate beforetwas
Rscript run_expression_peer.R 
