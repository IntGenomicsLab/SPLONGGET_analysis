# Isoform identification and benchmark

Code for the isoform panels of Fig. 2:

| Figure | What | Script |
|---|---|---|
| Fig. 2f | Structural categories of the B-ALL isoforms (D0, Q1, Q2, Q3; n = 53,814) | `R/fig2f_isoform_categories.R` |
| Fig. 2g | Precision, recall and orthogonal support of the COLO829 / COLO829BL isoforms against bulk Kinnex, by expression, with the number of isoforms per bin | `R/fig2g_kinnex_metrics_by_expression.R` |

The same pipeline produces the numbers in the Results and Methods: the bulk truth set sizes (169,648 and 161,692 isoforms), 45.6% exact bulk matches and 80.3% orthogonal support. `fig2g_kinnex_metrics_by_expression.R` prints the last two.

## Setup

All paths and tools are set in `config.sh`. Edit it first. Every `*.slurm` script sources it, so submit them from the repository root:

```bash
sbatch analysis/isoform_benchmark/<script>.slurm
```

Tools: IsoQuant 3.11.1 (container `depot.galaxyproject.org/singularity/isoquant:3.11.1--hdfd78af_0`), SQANTI3 5.5.4 (git commit d7dacf9), STAR 2.7.11b and samtools 1.21 (one conda env), and R with data.table, ggplot2, cowplot and patchwork. The reference is the 10x Genomics refdata-gex-GRCh38-2020-A (GENCODE v32). The inputs are the deduplicated, barcode-tagged BAMs and IsoQuant gene counts from nf-core/scnanoseq.

`filter_default_adapted.json` holds the SQANTI3 rules: the default rules without the short-read requirement. `sqanti3_config.template.yaml` is the SQANTI3 config, with placeholders that each SQANTI3 script fills in. Every SQANTI3 run (single-cell and bulk) uses both files.

## Run order

Steps on one line can run in parallel. Array jobs run one task per sample.

### Bulk truth set and short reads (COLO829 / COLO829BL)

| Step | Script | Output (in `$DATA_COLO`) |
|---|---|---|
| 1 | `06_download_bulk_kinnex.slurm`: SMaHT bulk Kinnex isoforms (isoseq 4.2.0 + pigeon 1.3.0) for COLO829T and COLO829BL, md5-checked | `bulk_kinnex_smaht/raw/` |
| 2 | `07_run_sqanti3_bulk_kinnex.slurm`: SQANTI3 QC and rules filter on the bulk isoforms, with per-isoform full-length counts | `bulk_kinnex_smaht/sqanti3_<sample>/` |
| 1 | `03_download_colo829_shortread.slurm`: COLO829 Illumina RNA-seq (SRR28254417, SRR28254418), md5-checked | `shortread_colo829/fastq/` |
| 1 | `04_star_index.slurm`: STAR index of the reference | `$TMP_ROOT/star_index_*` |
| 2 | `05_star_align_colo829.slurm`: STAR two-pass alignment | `shortread_colo829/star/<run>/SJ.out.tab` |

### SPLONGGET isoforms (COLO829 / COLO829BL)

| Step | Script | Output (in `$DATA_COLO`) |
|---|---|---|
| 1 | `10_copy_colo_bams.slurm`: copy the scnanoseq dedup BAMs to the working directory | `bams/` |
| 2 | `20_run_isoquant_colo.slurm`: IsoQuant de novo transcript models (COLO829 = rep1 + rep2 as one experiment) | `isoquant/<sample>/` |
| 3 | `21_run_sqanti3_colo_isoquant.slurm`: SQANTI3 QC and rules filter on the IsoQuant models | `sqanti3_isoquant/<sample>/` |
| 1 | `30_pseudobulk_gene_counts.slurm`: pseudobulk gene counts, used to restrict recall to genes expressed in the single-cell data (≥ 10 reads) | `sc_gene_counts/` |

### Benchmark and Fig. 2g

| Step | Script | Output |
|---|---|---|
| 4 | `40_benchmark_vs_bulk.slurm`: needs all steps above. Runs `R/isoquant_support.R` (reads per model), then `R/compare_to_bulk.R` (matching by intron chain, or ≥ 50% reciprocal overlap for mono-exonic isoforms; functions in `R/match_functions.R`) | `$DATA_COLO/benchmark_kinnex/isoquant/` |
| 5 | `Rscript analysis/isoform_benchmark/R/fig2g_kinnex_metrics_by_expression.R $DATA_COLO/benchmark_kinnex/isoquant $DATA_COLO/bulk_kinnex_smaht <plot_dir>` | `<plot_dir>/kinnex_metrics_by_expression_both_lines{.png,_cairo_pdf.pdf,.tsv}` |

Definitions, as in the Methods:
- **Truth set (T1):** bulk isoforms with ≥ 2 full-length reads that pass the SQANTI3 rules.
- **Recall:** the share of T1 isoforms in genes expressed in the single-cell data that are matched exactly. Isoforms are binned by bulk full-length TPM.
- **Precision:** the share of SPLONGGET isoforms that match a bulk isoform exactly. Isoforms are binned by SPLONGGET pseudobulk TPM.
- **Orthogonal support:** an exact bulk match or, for multi-exon isoforms, every splice junction seen in bulk long reads. For COLO829 only, short-read junctions also count (≥ 1 uniquely mapped read).

### B-ALL isoforms and Fig. 2f

| Step | Script | Output (in `$DATA_BALL`) |
|---|---|---|
| 1 | `50_copy_ball_bams.slurm`: copy the D0, Q1, Q2 and Q3 scnanoseq dedup BAMs | `bams/` |
| 2 | `51_run_isoquant_ball.slurm`: one joint IsoQuant run over the four time points (chrM excluded) | `isoquant/B_ALL/` |
| 3 | `52_run_sqanti3_ball_isoquant.slurm`: SQANTI3 QC and rules filter | `sqanti3_isoquant/B_ALL/` |
| 4 | `53_ball_final_isoforms.slurm`: support table plus `R/53_ball_final_isoforms.R`, which writes the final isoform set (no read cutoff) | `final/B_ALL_{classification_final,category_by_exon,per_timepoint,summary}.tsv`, `final/B_ALL_isoforms_final.gtf` |
| 5 | `Rscript analysis/isoform_benchmark/R/fig2f_isoform_categories.R $DATA_BALL/final/B_ALL_category_by_exon.tsv <plot_dir>/isoform_quantification_transcript_types` | `.png`, `_cairo_pdf.pdf` |
