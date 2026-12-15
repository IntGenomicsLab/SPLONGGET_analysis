#!/bin/bash -l
#SBATCH --job-name=ib10_copy_colo_bams
#SBATCH --clusters=mindwell
#SBATCH --partition=interactive
#SBATCH --account=lp_lig
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00

# Copy the COLO829 / COLO829BL scnanoseq dedup BAMs (+ .bai) from Lustre staging
# to GPFS so the Mindwell jobs (IsoQuant) read from GPFS.
# cp (not mv / rsync -a); sizes verified afterwards; job fails on any mismatch.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

SRC=${SCNANOSEQ_COLO}
DATA=${DATA_COLO}
DEST=${DATA}/bams
mkdir -p "${DEST}"

samples=(COLO829_rep1 COLO829_rep2 COLO829BL)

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
