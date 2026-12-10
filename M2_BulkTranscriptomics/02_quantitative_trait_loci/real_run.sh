#!/usr/bin/env bash
#load the available python module from HPC
module load python/3.12.4 arrow
bash setup_env.sh                             # should print "Package mode: flex (cluster wheelhouse detected: yes)"
module load plink2                            # name may differ: module spider plink
bash tests/run_test.sh "$PWD/work"            # should end with PASS