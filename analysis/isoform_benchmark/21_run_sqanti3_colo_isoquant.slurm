#!/bin/bash -l
#SBATCH --job-name=ib21_sqanti3_colo_isoquant
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --time=72:00:00
#SBATCH --array=0-1

# SQANTI3 qc + rules filter (filter_default_adapted.json) on the IsoQuant de novo
# transcript models of COLO829 / COLO829BL (20_*). Same config template and rules
# JSON as for the bulk Kinnex (07_*) and B-ALL (52_*) runs; no fl_count.
#   array 0: COLO829   <- $DATA/isoquant/COLO829/COLO829/COLO829.transcript_models.gtf
#   array 1: COLO829BL <- $DATA/isoquant/COLO829BL/COLO829BL/COLO829BL.transcript_models.gtf

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

DATA=${DATA_COLO}

names=(COLO829 COLO829BL)
i=${SLURM_ARRAY_TASK_ID:-0}
name=${names[$i]}
gtf_file=${DATA}/isoquant/${name}/${name}/${name}.transcript_models.gtf
sqanti_dir=${DATA}/sqanti3_isoquant/${name}

ref_gtf=${REF_GTF}
ref_fasta=${REF_FASTA}
json_filter=${SCRIPTS}/filter_default_adapted.json
template=${SCRIPTS}/sqanti3_config.template.yaml

export XDG_CACHE_HOME=${TMP_ROOT}/xdg_cache/${SLURM_JOB_ID:-nojob}_${SLURM_ARRAY_TASK_ID:-0}_$$
mkdir -p "${XDG_CACHE_HOME}"

[[ -s "${gtf_file}" ]] || { echo "Missing ${gtf_file}"; exit 1; }
mkdir -p "${sqanti_dir}"
cd "${sqanti_dir}"

config=${sqanti_dir}/sqanti3_config_${name}.yaml
sed -e "s#__REFGTF__#${ref_gtf}#g" \
    -e "s#__REFFASTA__#${ref_fasta}#g" \
    -e "s#__CPUS__#${SLURM_CPUS_PER_TASK:-16}#g" \
    -e "s#__DIR__#${sqanti_dir}#g" \
    -e "s#__ISOFORMS__#${gtf_file}#g" \
    -e "s#__FLCOUNT__##g" \
    -e "s#__JSON__#${json_filter}#g" \
    "${template}" > "${config}"
if grep -q "__[A-Z]*__" "${config}"; then echo "Unfilled placeholder in ${config}"; exit 1; fi

echo "[$(date)] Running SQANTI3 for ${name} (IsoQuant models)"
if ! "${ENV_RUN[@]}" "${SQANTI3}" all -c "${config}"; then
    if grep -q "Something went wrong during SQANTI3 report" "${sqanti_dir}/logs/sqanti3_qc.log" 2>/dev/null; then
        echo "[$(date)] WARNING: SQANTI3 QC report failed; rerunning with report: skip"
        sed -i 's/^    report: html$/    report: skip/' "${config}"
        "${ENV_RUN[@]}" "${SQANTI3}" all -c "${config}"
    else
        echo "SQANTI3 failed"; exit 1
    fi
fi

[[ -s "${sqanti_dir}/isoforms_classification.txt" && -s "${sqanti_dir}/isoforms_RulesFilter_result_classification.txt" ]] \
    || { echo "SQANTI3 key outputs missing"; exit 1; }
echo "[$(date)] Finished SQANTI3 for ${name}"
