#!/bin/bash -l
#SBATCH --job-name=dl_colo829_rnaseq
#SBATCH --clusters=mindwell
#SBATCH --partition=interactive
#SBATCH --account=lp_lig
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=14:00:00
#
# Download COLO829 bulk Illumina RNA-seq (ENA PRJNA1085067) and verify md5.
#   SRR28254418 = COLO829_1_RNASeq, SRR28254417 = COLO829_2_RNASeq
#   Paired-end, 151 bp reads (~82M / ~86M pairs).
# URLs + md5 taken from the ENA filereport API (2026-11-09):
#   https://www.ebi.ac.uk/ena/portal/api/filereport?accession=<SRR>&result=read_run&fields=fastq_ftp,fastq_md5,fastq_bytes
# Re-running is safe: files whose md5 already matches are skipped.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

DATA=${DATA_COLO}
OUT=$DATA/shortread_colo829/fastq
mkdir -p "$OUT"
cd "$OUT"

# file  md5  bytes
cat > ena_md5.tsv <<'EOF'
SRR28254418_1.fastq.gz	a20a4fbe0bddff14b2d2aa469393c87c	7192407422	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR282/018/SRR28254418/SRR28254418_1.fastq.gz
SRR28254418_2.fastq.gz	6a1c2bc581f0817380e2c408f3ac6623	7216186615	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR282/018/SRR28254418/SRR28254418_2.fastq.gz
SRR28254417_1.fastq.gz	8bcb4e35f8b5aa6fa0e9803d5fc3d193	7153291308	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR282/017/SRR28254417/SRR28254417_1.fastq.gz
SRR28254417_2.fastq.gz	5dd6d37df28277ae4fba7eb28c4b34ae	7133327773	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR282/017/SRR28254417/SRR28254417_2.fastq.gz
EOF

fetch_one() {
    local f=$1 md5=$2 bytes=$3 url=$4
    if [[ -s $f ]] && [[ $(md5sum "$f" | cut -d' ' -f1) == "$md5" ]]; then
        echo "[skip] $f already present with correct md5"
        return 0
    fi
    for attempt in 1 2 3; do
        echo "[$(date)] downloading $f (attempt $attempt)"
        # -C - resumes a partial file
        if curl -fsSL --retry 10 --retry-delay 30 --retry-all-errors -C - -o "$f.part" "$url"; then
            local got
            got=$(md5sum "$f.part" | cut -d' ' -f1)
            if [[ $got == "$md5" ]]; then
                mv "$f.part" "$f"
                echo "[ok] $f md5 $got ($(stat -c %s "$f") bytes, expected $bytes)"
                return 0
            fi
            echo "[md5 mismatch] $f got $got expected $md5; restarting from scratch" >&2
            rm -f "$f.part"
        fi
    done
    echo "[FAIL] $f could not be downloaded with matching md5" >&2
    return 1
}
export -f fetch_one

# 4 files in parallel
rc=0
while IFS=$'\t' read -r f md5 bytes url; do
    fetch_one "$f" "$md5" "$bytes" "$url" &
done < ena_md5.tsv
for job in $(jobs -p); do wait "$job" || rc=1; done

# Final verification of all four files
awk -F'\t' '{print $2"  "$1}' ena_md5.tsv > ena_md5.md5sum
md5sum -c ena_md5.md5sum | tee md5_verification.txt
[[ $rc -eq 0 ]] || { echo "One or more downloads failed" >&2; exit 1; }
echo "[$(date)] all FASTQs downloaded and md5-verified"
