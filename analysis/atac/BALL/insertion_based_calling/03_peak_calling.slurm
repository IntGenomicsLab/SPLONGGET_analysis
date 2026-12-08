#!/bin/bash
#SBATCH -n 1
#SBATCH -c 10
##SBATCH -mem 100G
#SBATCH --time=02:00:00
#SBATCH -A account
#SBATCH -p partition
#SBATCH --cluster cluster
#SBATCH --job-name=macs3
#SBATCH --array=1-10
#SBATCH -o logs/macs3_%x_%j_%a.out
#SBATCH -e logs/macs3_%x_%j_%a.err



# run code for different cell types 
BAM_LIST=(
CD16pos_NK_cells
Classical_monocytes
Naive_B_cells
Non-classical_monocytes
Pro-B_cells_D0
Pro-B_cells_Q1
Pro-B_cells_Q2
Pro-B_cells_Q3
Tcm_Naive_helper_T_cells
Tem_Trm_cytotoxic_T_cells
)

bam=${BAM_LIST[$SLURM_ARRAY_TASK_ID-1]}

# activate env
source /path/to/pycisTopic/.venv/bin/activate

macs3 callpeak -f BAM -t /path/to/project/atac/revision/macs3_calling/bam_sep/${bam}.bam \
-g hs -n /path/to/project/atac/revision/macs3_calling/peak_calls/$bam -B -q 0.05 --shift -50 --extsize 100  --call-summits --nomodel

