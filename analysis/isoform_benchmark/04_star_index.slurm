#!/bin/bash -l
#SBATCH --job-name=star_index_grch38_2020A
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#
# Build a STAR 2.7.11b index for the 10x refdata-gex-GRCh38-2020-A genome +
# annotation (identical to the long-read pipeline reference). The existing
# .../star/ index in that refdata was built by STAR 2.7.1a and is not reused.
# sjdbOverhang 150 = read length (151) - 1.
# Output lives on GPFS scratch (purge-subject; rebuild with this script if purged).

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

FASTA=${REF_FASTA}
GTF=${REF_GTF}
IDX=${TMP_ROOT}/star_index_GRCh38-2020-A_STAR2.7.11b_sjdb150
TMP=${TMP_ROOT}/star_index_tmp_${SLURM_JOB_ID:-manual}

if [[ -f $IDX/.done ]]; then
    echo "Index already complete at $IDX; nothing to do."
    exit 0
fi

rm -rf "$IDX" "$TMP"
mkdir -p "$IDX"

"${ENV_RUN[@]}" STAR --version

"${ENV_RUN[@]}" STAR \
    --runMode genomeGenerate \
    --runThreadN "${SLURM_CPUS_PER_TASK:-32}" \
    --genomeDir "$IDX" \
    --genomeFastaFiles "$FASTA" \
    --sjdbGTFfile "$GTF" \
    --sjdbOverhang 150 \
    --limitGenomeGenerateRAM 80000000000 \
    --outTmpDir "$TMP" \
    --outFileNamePrefix "$IDX/"

rm -rf "$TMP"
touch "$IDX/.done"
echo "[$(date)] STAR index done: $IDX"
