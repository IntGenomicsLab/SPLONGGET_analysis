#!/usr/bin/env bash
#SBATCH -n 1
#SBATCH -c 10
#SBATCH -A account
#SBATCH -p partition
#SBATCH --mem 100G
#SBATCH --time=04:00:00
#SBATCH --cluster cluster
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=mail@mail.mail
#SBATCH --output=logs/R-%x.%j.out
#SBATCH --error=logs/R-%x.%j.err
#SBATCH --job-name=ATAC-downsampling-prep

# Reviewer2 Q3, step 1: extract fragments of the 4831 QC-passing COLO829 cells and
# write the seeded cell draws (4000, 3000, 1000, 500, 200, 100, 50 cells x 5 reps + full).
#
# Submit both steps with:
#   jid=$(sbatch --parsable 07a_downsampling_prep.slurm)
#   sbatch --dependency=afterok:$jid 07b_downsampling_peaks.slurm
set -e 

apptainer run -B /data -B /path/to/scratch/ -B /path/to/project/ \
/path/to/pycistopic_2.0a.sif python /path/to/project/atac/revision/COLO/07_downsampling.py prep


# main-pipeline reference without COLO829BL (consensus of existing rep1 + rep2 MACS peaks)
apptainer run -B /data -B /path/to/scratch/ -B /path/to/project/ \
/path/to/pycistopic_2.0a.sif python /path/to/project/atac/revision/COLO/07_downsampling.py reference