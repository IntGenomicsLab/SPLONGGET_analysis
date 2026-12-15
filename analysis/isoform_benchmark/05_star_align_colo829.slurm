#!/bin/bash -l
#SBATCH --job-name=star_align_colo829
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --array=0-1
#
# STAR 2-pass alignment of COLO829 bulk Illumina RNA-seq, one run per array task.
#   task 0 = SRR28254418 (COLO829_1_RNASeq), task 1 = SRR28254417 (COLO829_2_RNASeq)
# Key outputs per run in $DATA/shortread_colo829/star/<run>/:
#   SJ.out.tab (junctions; SQANTI3 --coverage input), Aligned.sortedByCoord.out.bam(.bai)
# Submit with: --dependency=afterok:<download_job>:<index_job>

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

RUNS=(SRR28254418 SRR28254417)
RUN=${RUNS[${SLURM_ARRAY_TASK_ID:?must run as array task}]}

DATA=${DATA_COLO}
FQ=$DATA/shortread_colo829/fastq
OUT=$DATA/shortread_colo829/star/$RUN
IDX=${TMP_ROOT}/star_index_GRCh38-2020-A_STAR2.7.11b_sjdb150
TMP=${TMP_ROOT}/star_tmp_${RUN}_${SLURM_JOB_ID}
THREADS=${SLURM_CPUS_PER_TASK:-32}

[[ -f $IDX/.done ]] || { echo "STAR index not complete: $IDX" >&2; exit 1; }
for r in 1 2; do [[ -s $FQ/${RUN}_${r}.fastq.gz ]] || { echo "missing $FQ/${RUN}_${r}.fastq.gz" >&2; exit 1; }; done

# Coordinate sorting with many threads opens many temp files
ulimit -n "$(ulimit -Hn)" || true

mkdir -p "$OUT"
rm -rf "$TMP"   # STAR requires outTmpDir not to exist

"${ENV_RUN[@]}" STAR \
    --runThreadN "$THREADS" \
    --genomeDir "$IDX" \
    --readFilesIn "$FQ/${RUN}_1.fastq.gz" "$FQ/${RUN}_2.fastq.gz" \
    --readFilesCommand gunzip -c \
    --outFileNamePrefix "$OUT/" \
    --outTmpDir "$TMP" \
    --outSAMtype BAM SortedByCoordinate \
    --limitBAMsortRAM 60000000000 \
    --twopassMode Basic \
    --outSJfilterReads Unique \
    --outSAMstrandField intronMotif \
    --outSAMattributes NH HI AS nM NM XS \
    --outSAMattrRGline ID:"$RUN" SM:COLO829 PL:ILLUMINA \
    --outSAMunmapped Within \
    --quantMode GeneCounts

"${ENV_RUN[@]}" samtools index -@ 8 "$OUT/Aligned.sortedByCoord.out.bam"
"${ENV_RUN[@]}" samtools flagstat -@ 8 "$OUT/Aligned.sortedByCoord.out.bam" > "$OUT/Aligned.sortedByCoord.out.flagstat.txt"

rm -rf "$TMP" "$OUT/_STARgenome" "$OUT/_STARpass1"
echo "[$(date)] $RUN done; junctions: $(wc -l < "$OUT/SJ.out.tab")"
