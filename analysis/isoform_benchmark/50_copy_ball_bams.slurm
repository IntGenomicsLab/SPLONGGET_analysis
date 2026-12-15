#!/bin/bash -l
#SBATCH --job-name=ib50_copy_ball_bams
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00

# Copy the B-ALL (D0, Q1, Q2, Q3) scnanoseq dedup BAMs (+ .bai) from Lustre staging
# to GPFS so the Mindwell jobs (joint IsoQuant run) read from GPFS.
# cp (not mv / rsync -a); sizes verified afterwards; job fails on any mismatch.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

SRC=${SCNANOSEQ_BALL}
DATA=${DATA_BALL}
DEST=${DATA}/bams
mkdir -p "${DEST}"

samples=(D0 Q1 Q2 Q3)

pids=()
for s in "${samples[@]}"; do
    (
        for ext in bam bam.bai; do
            f=${SRC}/${s}/bam/dedup/${s}.dedup.sorted.${ext}
            echo "[$(date)] cp ${f} -> ${DEST}/"
            cp "${f}" "${DEST}/${s}.dedup.sorted.${ext}.part"
            mv "${DEST}/${s}.dedup.sorted.${ext}.part" "${DEST}/${s}.dedup.sorted.${ext}"
        done
    ) &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "${p}"; done

# The index must not be older than the BAM, otherwise samtools/pysam warn.
for s in "${samples[@]}"; do touch "${DEST}/${s}.dedup.sorted.bam.bai"; done

fail=0
for s in "${samples[@]}"; do
    for ext in bam bam.bai; do
        a=$(stat -c %s "${SRC}/${s}/bam/dedup/${s}.dedup.sorted.${ext}")
        b=$(stat -c %s "${DEST}/${s}.dedup.sorted.${ext}")
        if [[ "${a}" == "${b}" ]]; then
            echo "OK   ${s}.${ext} ${a}"
        else
            echo "FAIL ${s}.${ext} src=${a} dest=${b}"; fail=1
        fi
    done
done
[[ ${fail} -eq 0 ]] || { echo "Size verification failed"; exit 1; }
echo "[$(date)] All BAMs copied and verified."
