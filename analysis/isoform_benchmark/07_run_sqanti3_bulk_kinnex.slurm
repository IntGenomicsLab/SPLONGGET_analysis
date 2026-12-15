#!/bin/bash -l
#SBATCH --job-name=sqanti3_kinnex
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --time=24:00:00

# SQANTI3 (5.5.4) qc + rules filter on the SMaHT bulk Kinnex isoforms of
# COLO829T / COLO829BL (06_download_bulk_kinnex.slurm), with the same reference
# (CellRanger GRCh38-2020-A / GENCODE v32), config template and rules JSON as the
# single-cell runs (sqanti3_config.template.yaml; output prefix "isoforms").
#
# Inputs prepared here:
#   input/<sample>.gtf          pigeon isoform GFF (GTF-formatted), restricted to contigs
#                               present in the reference FASTA
#   input/<sample>_fl_count.tsv single-sample SQANTI3 FL format "pbid<TAB>count_fl",
#                               from the pigeon classification FL.<sample> column
#                               (not FL_TPM), restricted to the transcripts in the GTF

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

SAMPLES=(COLO829T COLO829BL)
SAMPLE=${SAMPLES[${SLURM_ARRAY_TASK_ID:-0}]}

DATA=${DATA_COLO}
RAW=${DATA}/bulk_kinnex_smaht/raw
OUT=${DATA}/bulk_kinnex_smaht/sqanti3_${SAMPLE}

ref_gtf=${REF_GTF}
ref_fasta=${REF_FASTA}
json_filter=${SCRIPTS}/filter_default_adapted.json
template=${SCRIPTS}/sqanti3_config.template.yaml
cpus=${SLURM_CPUS_PER_TASK:-16}

export XDG_CACHE_HOME=${TMP_ROOT}/xdg_cache/${SLURM_JOB_ID:-nojob}_${SLURM_ARRAY_TASK_ID:-0}_$$
export TMPDIR=${TMP_ROOT}/sqanti3_kinnex_${SLURM_JOB_ID:-nojob}_${SAMPLE}
mkdir -p "${XDG_CACHE_HOME}" "${TMPDIR}" "${OUT}/input"

gff=${RAW}/${SAMPLE}.pigeon_isoform.gff
cls=${RAW}/${SAMPLE}.pigeon_classification.txt
[[ -s ${gff} && -s ${cls} ]] || { echo "Missing ${gff} or ${cls}"; exit 1; }

# ---- prepare inputs ----------------------------------------------------------
gtf=${OUT}/input/${SAMPLE}.gtf
fl=${OUT}/input/${SAMPLE}_fl_count.tsv
echo "[$(date)] Preparing inputs for ${SAMPLE}"
awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR{keep[$1]=1; next}
	/^#/{next}
	($1 in keep){print; next}
	{drop++; if($3=="transcript") dtx++}
	END{printf "dropped %d records (%d transcripts) on non-reference contigs\n", drop, dtx > "/dev/stderr"}' \
	"${ref_fasta}.fai" "${gff}" > "${gtf}"

awk -F'\t' 'BEGIN{OFS="\t"}
	NR==FNR{if($3=="transcript"){match($0, /transcript_id "[^"]+"/); id=substr($0, RSTART+15, RLENGTH-16); tx[id]=1; ntx++}; next}
	FNR==1{for(i=1;i<=NF;i++){if($i=="isoform") ci=i; if($i ~ /^FL\./ && $i !~ /^FL_TPM/) cf=i}
	       if(!ci || !cf){print "isoform/FL column not found" > "/dev/stderr"; exit 1}
	       print "pbid","count_fl"; next}
	($ci in tx){print $ci,$cf; n++; s+=$cf; seen[$ci]=1}
	END{miss=0; for(t in tx) if(!(t in seen)) miss++
	    printf "GTF transcripts %d, with FL %d, missing FL %d, FL sum %d\n", ntx, n, miss, s > "/dev/stderr"
	    if(miss>0) exit 2}' \
	"${gtf}" "${cls}" > "${fl}"

# ---- SQANTI3 qc + filter (rules) + rescue --------------------------------------
cd "${OUT}"
config=${OUT}/sqanti3_config_${SAMPLE}.yaml
sed -e "s#__REFGTF__#${ref_gtf}#g" \
    -e "s#__REFFASTA__#${ref_fasta}#g" \
    -e "s#__CPUS__#${cpus}#g" \
    -e "s#__DIR__#${OUT}#g" \
    -e "s#__ISOFORMS__#${gtf}#g" \
    -e "s#__FLCOUNT__#${fl}#g" \
    -e "s#__JSON__#${json_filter}#g" \
    -e "s#^    chunks: 1\$#    chunks: ${cpus}#" \
    "${template}" > "${config}"
if grep -q "__[A-Z]*__" "${config}"; then echo "Unfilled placeholder in ${config}"; exit 1; fi

echo "[$(date)] Running SQANTI3 for ${SAMPLE} (Kinnex bulk)"
if ! "${ENV_RUN[@]}" "${SQANTI3}" all -c "${config}"; then
    if grep -q "Something went wrong during SQANTI3 report" "${OUT}/logs/sqanti3_qc.log" 2>/dev/null; then
        echo "[$(date)] WARNING: SQANTI3 QC report failed; rerunning with report: skip"
        sed -i 's/^    report: html$/    report: skip/' "${config}"
        "${ENV_RUN[@]}" "${SQANTI3}" all -c "${config}"
    else
        echo "SQANTI3 failed"; exit 1
    fi
fi

[[ -s "${OUT}/isoforms_classification.txt" && -s "${OUT}/isoforms_RulesFilter_result_classification.txt" ]] \
    || { echo "SQANTI3 key outputs missing"; exit 1; }

# T1 summary (FL >= 2 and passes the rules), as used by compare_to_bulk.R
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="FL") cf=i; if($i=="filter_result") cr=i; if($i=="structural_category") cs=i}; next}
	{n++; if($cr=="Isoform"){k++; if($cf>=2){t1++; if($cs=="full-splice_match") fsm++}}}
	END{printf "isoforms %d, pass rules %d, T1 %d (FSM %.1f%%)\n", n, k, t1, 100*fsm/t1}' \
	"${OUT}/isoforms_RulesFilter_result_classification.txt"
echo "[$(date)] Finished SQANTI3 for ${SAMPLE}"
rm -rf "${TMPDIR}"
