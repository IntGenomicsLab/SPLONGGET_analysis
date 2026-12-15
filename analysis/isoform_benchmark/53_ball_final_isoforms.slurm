#!/bin/bash -l
#SBATCH --job-name=ib53_ball_final_isoforms
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=200G
#SBATCH --time=6:00:00

# B-ALL final isoform set: IsoQuant support table (per-timepoint from the
# file_name-grouped table), then the SQANTI3 rules (optional read cutoff MIN_READS, default 0 = none;
# the published set uses no cutoff).
# Outputs in $DATA/final/ (see R/53_ball_final_isoforms.R).

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"
DATA=${DATA_BALL}
name=B_ALL
min_reads=${MIN_READS:-0}

echo "[$(date)] support table"
"${RSCRIPT}" "${SCRIPTS}/R/isoquant_support.R" "${DATA}/isoquant/${name}/${name}" "${name}" "${DATA}/${name}_support.tsv"
echo "[$(date)] final set (min_reads=${min_reads})"
"${RSCRIPT}" "${SCRIPTS}/R/53_ball_final_isoforms.R" "${DATA}/sqanti3_isoquant/${name}" "${DATA}/${name}_support.tsv" \
    "${DATA}/final" "${name}" "${min_reads}"
echo "[$(date)] done"
