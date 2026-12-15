#!/bin/bash -l
#SBATCH --job-name=pb_gene_counts
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=02:00:00

# SPLONGGET pseudobulk gene counts (scnanoseq IsoQuant gene x cell matrices),
# used to restrict recall to genes expressed in the single-cell data.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

IN=${SCNANOSEQ_COLO}
OUT=${DATA_COLO}/sc_gene_counts
mkdir -p "${OUT}"

"${RSCRIPT}" "${SCRIPTS}/R/pseudobulk_gene_counts.R" \
    "${OUT}/COLO829_pseudobulk_gene_counts.tsv" \
    "${IN}/COLO829_rep1/isoquant/COLO829_rep1.gene_counts.tsv" \
    "${IN}/COLO829_rep2/isoquant/COLO829_rep2.gene_counts.tsv"

"${RSCRIPT}" "${SCRIPTS}/R/pseudobulk_gene_counts.R" \
    "${OUT}/COLO829BL_pseudobulk_gene_counts.tsv" \
    "${IN}/COLO829BL/isoquant/COLO829BL.gene_counts.tsv"
