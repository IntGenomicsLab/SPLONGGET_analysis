#!/bin/bash -l
#SBATCH --job-name=ib51_isoquant_ball
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=512G
#SBATCH --time=7-00:00:00

# B-ALL: one joint IsoQuant 3.11.1 run over the four timepoints (D0, Q1, Q2, Q3)
# as ONE experiment (--yaml, labels = timepoints), flags identical to
# 20_run_isoquant_colo.slurm array 0. `file_name` grouping gives per-timepoint
# count tables; `--use_replicas false` builds models on the pooled reads.
# NB: cell barcodes can collide across timepoints, so CB-grouped tables merge
# such cells -- use the file_name-grouped tables for per-timepoint counts.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

DATA=${DATA_BALL}
bam_dir=${DATA}/bams
out_root=${DATA}/isoquant
ref=${REF_FASTA}
gtf=${REF_GTF}
img=${ISOQUANT_IMG}

name=B_ALL
timepoints=(D0 Q1 Q2 Q3)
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

for t in "${timepoints[@]}"; do
    b=${bam_dir}/${t}.dedup.sorted.bam
    [[ -s "${b}" && -s "${b}.bai" ]] || { echo "Missing ${b}(.bai)"; exit 1; }
done

yaml=${outdir}/${name}_input.yaml
cat > "${yaml}" <<EOF
[
  data format: "bam",
  {
    name: "${name}",
    long read files: [
      "${bam_dir}/D0.dedup.sorted.bam",
      "${bam_dir}/Q1.dedup.sorted.bam",
      "${bam_dir}/Q2.dedup.sorted.bam",
      "${bam_dir}/Q3.dedup.sorted.bam"
    ],
    labels: [
      "D0",
      "Q1",
      "Q2",
      "Q3"
    ]
  }
]
EOF
input_args=(--yaml "${yaml}" --read_group tag:CB file_name --use_replicas false)
# chrM holds 12-27% of reads per timepoint (~40 M in total) and took 4.5 h in the
# published merged run; IsoQuant runs on this data have stalled for days, so skip it.
# Override with DISCARD_CHR="" to keep chrM.
discard_chr=${DISCARD_CHR-chrM}
[[ -n "${discard_chr}" ]] && input_args+=(--discard_chr ${discard_chr})
# Skip the single-threaded linear -> matrix/MTX conversion of grouped counts: ~6.5 h
# of the 15 h published merged run (11,917 CB groups). The *.linear.tsv tables are
# always written and are all that isoquant_support.R needs; matrices can be made
# later with src/convert_grouped_counts.py if ever required.
input_args+=(--counts_format none)

echo "[$(date)] IsoQuant ${name} on $(hostname)"
cat "${yaml}"
# $HOME/.config is a symlink to /data (not bound); IsoQuant writes $HOME/.config/IsoQuant,
# so give the container a writable scratch home.
singularity run --home "${tmpdir}/home" "${ISOQUANT_BINDS[@]}" \
    "${img}" \
        isoquant.py \
            "${common_args[@]}" \
            "${input_args[@]}"
echo "[$(date)] IsoQuant ${name} finished"
ls -la "${outdir}/${name}"
n_models=$(awk '$3 == "transcript"' "${outdir}/${name}/${name}.transcript_models.gtf" | wc -l)
echo "Transcript models: ${n_models}"
