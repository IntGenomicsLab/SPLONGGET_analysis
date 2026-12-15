#!/bin/bash -l
#SBATCH --job-name=ib40_benchmark_vs_bulk
#SBATCH --clusters=mindwell
#SBATCH --partition=dedicated_big_bigmem
#SBATCH --account=lp_big_mindwell_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=12:00:00

# Benchmark the SPLONGGET COLO829 / COLO829BL isoforms (IsoQuant -> SQANTI3 rules, 20_/21_)
# against the SMaHT bulk Kinnex truth set (06_/07_).
#   COLO829   vs COLO829T bulk, orthogonal support from bulk long-read + Illumina junctions (05_)
#   COLO829BL vs COLO829BL bulk, orthogonal support from bulk long-read junctions only
# Recall is restricted to genes expressed in the single-cell data (30_, >= 10 pseudobulk reads).
# Outputs in $DATA_COLO/benchmark_kinnex/isoquant/ (see R/compare_to_bulk.R), among them
#   <sample>_isoquant_summary.tsv, <sample>_isoquant_query_annotated.tsv.gz and
#   <sample>_isoquant_truth_annotated.tsv.gz, the inputs of R/fig2g_kinnex_metrics_by_expression.R.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

DATA=${DATA_COLO}
bulk=${DATA}/bulk_kinnex_smaht
out=${DATA}/benchmark_kinnex/isoquant
sr="${DATA}/shortread_colo829/star/SRR28254418/SJ.out.tab,${DATA}/shortread_colo829/star/SRR28254417/SJ.out.tab"
mkdir -p "${out}"

for name in COLO829 COLO829BL; do
    if [[ ${name} == COLO829 ]]; then truth=COLO829T; sr_arg=(--sr_sj "${sr}"); else truth=COLO829BL; sr_arg=(); fi
    tpre=${bulk}/sqanti3_${truth}/isoforms
    sq=${DATA}/sqanti3_isoquant/${name}
    support=${out}/${name}_support.tsv

    # IsoQuant read and cell support per transcript model
    "${RSCRIPT}" "${SCRIPTS}/R/isoquant_support.R" \
        "${DATA}/isoquant/${name}/${name}" "${name}" "${support}"

    "${RSCRIPT}" "${SCRIPTS}/R/compare_to_bulk.R" \
        --label "${name}_isoquant" \
        --query_gtf "${sq}/isoforms_corrected.gtf" \
        --query_class "${sq}/isoforms_RulesFilter_result_classification.txt" \
        --query_support "${support}" \
        --truth_gtf "${tpre}_corrected.gtf" \
        --truth_class "${tpre}_RulesFilter_result_classification.txt" \
        "${sr_arg[@]}" \
        --gene_counts "${DATA}/sc_gene_counts/${name}_pseudobulk_gene_counts.tsv" \
        --min_gene_count 10 \
        --outdir "${out}"
done
echo "[$(date)] done"
