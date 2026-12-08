#!/bin/bash
#SBATCH -n 1
#SBATCH -c 10
#SBATCH --time=02:00:00
#SBATCH -A account
#SBATCH -p partition
#SBATCH --cluster cluster
#SBATCH --job-name=consensus_noBL
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

apptainer run -B /data -B /path/to/scratch/ -B /path/to/project/ \
/path/to/pycistopic_2.0a.sif python /path/to/project/atac/revision/mappability/mappability_consensus_noblacklist.py
