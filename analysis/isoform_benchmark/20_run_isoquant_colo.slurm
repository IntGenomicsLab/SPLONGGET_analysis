#!/bin/bash -l
#SBATCH --job-name=ib20_isoquant_colo
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=512G
#SBATCH --time=7-00:00:00
#SBATCH --array=0-1

# IsoQuant 3.11.1 de novo transcript models for COLO829 and COLO829BL
# (same flags as the B-ALL run, 51_run_isoquant_ball.slurm).
#   array 0: COLO829   = rep1 + rep2 as ONE experiment with two replicate files.
#            In 3.11 `--bam a b` makes each file a separate sample, so a --yaml
#            experiment is used instead (labels rep1, rep2). Extra grouping
#            `file_name` gives per-replicate count tables; `--use_replicas false`
#            keeps model construction on the pooled reads (otherwise file_name
#            grouping would require every novel transcript in both replicates),
#            matching the published single pooled-BAM run.
#   array 1: COLO829BL = single BAM, published flags unchanged.
# The BAMs carry a CB:Z tag on every read -> --read_group tag:CB as published.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

DATA=${DATA_COLO}
bam_dir=${DATA}/bams
out_root=${DATA}/isoquant
ref=${REF_FASTA}
gtf=${REF_GTF}
img=${ISOQUANT_IMG}

names=(COLO829 COLO829BL)
i=${SLURM_ARRAY_TASK_ID:-0}
name=${names[$i]}
outdir=${out_root}/${name}
tmpdir=${TMP_ROOT}/isoquant/${name}_${SLURM_JOB_ID:-local}
mkdir -p "${outdir}" "${tmpdir}/numba" "${tmpdir}/home"

# numba needs a writable cache dir inside the container (import fails otherwise)
export APPTAINERENV_NUMBA_CACHE_DIR=${tmpdir}/numba
export APPTAINERENV_TMPDIR=${tmpdir}

common_args=(
    --complete_genedb
    --stranded none
    --gene_quantification all
    --transcript_quantification all
    --splice_correction_strategy default_ont
    --model_construction_strategy sensitive_ont
    --data_type nanopore
    --threads "${SLURM_CPUS_PER_TASK:-8}"
    --output "${outdir}"
    --reference "${ref}"
    --genedb "${gtf}"
    --sqanti_output
)

if [[ "${name}" == "COLO829" ]]; then
    rep1=${bam_dir}/COLO829_rep1.dedup.sorted.bam
    rep2=${bam_dir}/COLO829_rep2.dedup.sorted.bam
    for b in "${rep1}" "${rep2}"; do [[ -s "${b}" && -s "${b}.bai" ]] || { echo "Missing ${b}(.bai)"; exit 1; }; done
    yaml=${outdir}/${name}_input.yaml
    cat > "${yaml}" <<EOF
[
  data format: "bam",
  {
    name: "${name}",
    long read files: [
      "${rep1}",
      "${rep2}"
    ],
    labels: [
      "rep1",
      "rep2"
    ]
  }
]
EOF
    input_args=(--yaml "${yaml}" --read_group tag:CB file_name --use_replicas false)
else
    bl=${bam_dir}/COLO829BL.dedup.sorted.bam
    [[ -s "${bl}" && -s "${bl}.bai" ]] || { echo "Missing ${bl}(.bai)"; exit 1; }
    input_args=(--prefix "${name}" --bam "${bl}" --labels "${name}" --read_group tag:CB)
fi

echo "[$(date)] IsoQuant ${name} on $(hostname)"
# $HOME/.config is a symlink to /data (not bound); IsoQuant writes $HOME/.config/IsoQuant,
# so give the container a writable scratch home.
singularity run --home "${tmpdir}/home" "${ISOQUANT_BINDS[@]}" \
    "${img}" \
        isoquant.py \
            "${common_args[@]}" \
            "${input_args[@]}"
echo "[$(date)] IsoQuant ${name} finished"
ls -la "${outdir}/${name}"
