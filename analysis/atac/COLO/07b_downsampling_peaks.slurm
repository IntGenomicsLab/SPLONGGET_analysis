#!/usr/bin/env bash
#SBATCH -n 1
#SBATCH -c 20
#SBATCH -A account
#SBATCH -p partition
#SBATCH --mem 80G
#SBATCH --time=04:00:00
#SBATCH --cluster cluster
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=mail@mail.mail
#SBATCH --output=logs/R-%x.%A_%a.out
#SBATCH --error=logs/R-%x.%A_%a.err
#SBATCH --job-name=ATAC-downsampling-peaks
#SBATCH --array=0-35

# Reviewer Q3, step 2: one task per draw (row of /atac/COLO/downsampling/draws.tsv):
# pseudobulk -> MACS2 (same parameters as 03_pycistopic.ipynb) -> consensus peaks.
# 36 tasks = 1 full draw + 7 cell numbers x 5 replicates.

apptainer run -B /data -B /path/to/scratch/ -B /path/to/project/ \
/path/to/pycistopic_2.0a.sif python /path/to/project/atac/revision/COLO/07_downsampling.py call --task $SLURM_ARRAY_TASK_ID
