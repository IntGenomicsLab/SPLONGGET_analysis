# Benchmark one SPLONGGET isoform set (query) against the bulk Iso-Seq truth set.
#
# Usage (all paths; optional args may be omitted):
#   Rscript compare_to_bulk.R \
#     --label COLO829_tama \
#     --query_gtf  <SPLONGGET SQANTI3 isoforms_corrected.gtf or IsoQuant transcript_models.gtf> \
#     --query_class <SPLONGGET SQANTI3 *_RulesFilter_result_classification.txt>   (optional) \
#     --query_support <TSV with columns tx, n_reads, n_cells [, ...]>             (optional) \
#     --truth_gtf  <bulk SQANTI3 isoforms_corrected.gtf> \
#     --truth_class <bulk SQANTI3 *_RulesFilter_result_classification.txt> \
#     --truth_fl   <bulk fl_count CSV/TSV: id,count>                              (optional if FL in class) \
#     --sr_sj      <comma-separated STAR SJ.out.tab files>                        (optional) \
#     --gene_counts <TSV gene_id, count: SPLONGGET pseudobulk gene counts>        (optional) \
#     --min_gene_count 10 \
#     --outdir <dir>
#
# Outputs (in outdir, prefixed with label):
#   *_query_annotated.tsv.gz   one row per query isoform: structure, match class vs bulk,
#                              matched bulk tx + FL + tier, junction support, SQANTI3 columns
#   *_truth_annotated.tsv.gz   one row per bulk isoform: tier, FL, recovered (full / any)
#   *_precision.tsv            precision by strata (filter_result x category x exon type x support)
#   *_recall.tsv               recall of bulk T1 by bulk FL bin and exon type
#   *_summary.tsv              headline numbers

script_dir = dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "match_functions.R"))

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
parse_args = function(args) {
  keys = grep("^--", args)
  out = list()
  for (k in keys) out[[sub("^--", "", args[k])]] = args[k + 1]
  out
}
a = parse_args(commandArgs(trailingOnly = TRUE))
req = c("label", "query_gtf", "truth_gtf", "truth_class", "outdir")
miss = setdiff(req, names(a))
if (length(miss)) stop("Missing arguments: ", paste(miss, collapse = ", "))
min_gene_count = if (is.null(a$min_gene_count)) 10 else as.numeric(a$min_gene_count)
dir.create(a$outdir, recursive = TRUE, showWarnings = FALSE)
outp = function(x) file.path(a$outdir, paste0(a$label, "_", x))

support_bins = function(n) {
  cut(n, breaks = c(0, 1, 2, 4, 9, Inf), labels = c("1", "2", "3-4", "5-9", ">=10"), right = TRUE)
}

# ---------------------------------------------------------------------------
# Truth set (bulk)
# ---------------------------------------------------------------------------
message("Reading truth")
t_ex = read_gtf_exons(a$truth_gtf)
t_cls = fread(a$truth_class)
t_cls = t_cls[, intersect(c("isoform", "structural_category", "associated_gene", "exons",
                             "FL", "filter_result"), names(t_cls)), with = FALSE]
setnames(t_cls, "isoform", "tx")
if (!is.null(a$truth_fl)) {
  fl = fread(a$truth_fl)
  setnames(fl, 1:2, c("tx", "FL_file"))
  t_cls = merge(t_cls, fl[, .(tx, FL_file)], by = "tx", all.x = TRUE)
  if (!"FL" %in% names(t_cls) || all(is.na(t_cls$FL))) t_cls[, FL := FL_file]
  t_cls[, FL_file := NULL]
}
t_cls[is.na(FL), FL := 0]
# Bulk txs absent from the classification (should not happen) are dropped
t_ex = t_ex[tx %in% t_cls$tx]
# Tiers. T1: FL >= 2 and passes the same SQANTI3 rules; T1_loose: any bulk isoform
t_cls[, tier := fifelse(FL >= 2 & filter_result == "Isoform", "T1", "T1_loose_only")]
message(sprintf("Truth: %d isoforms, %d T1", nrow(t_cls), t_cls[tier == "T1", .N]))

t_struct = tx_structure(t_ex)
t_struct = merge(t_struct, t_cls[, .(tx, FL, tier)], by = "tx")
# Prefer T1 then higher FL when a query matches several bulk isoforms
t_struct[, priority := (tier == "T1") * 1e9 + FL]

# ---------------------------------------------------------------------------
# Query set (SPLONGGET)
# ---------------------------------------------------------------------------
message("Reading query")
q_ex = read_gtf_exons(a$query_gtf)
sr = if (!is.null(a$sr_sj)) read_sj_tabs(strsplit(a$sr_sj, ",")[[1]]) else NULL

message("Matching (strand-aware)")
q_struct = tx_structure(q_ex)
mm = match_multi(q_struct, t_struct, strand_aware = TRUE)
mo = match_mono(q_struct, t_ex, t_struct, strand_aware = TRUE)
m = rbind(mm[, .(tx, match_class = multi_class, truth_tx)],
          mo[, .(tx, match_class = mono_class, truth_tx)])

message("Matching (strand-agnostic)")
mm_u = match_multi(q_struct, t_struct, strand_aware = FALSE)
mo_u = match_mono(q_struct, t_ex, t_struct, strand_aware = FALSE)
m_u = rbind(mm_u[, .(tx, match_class_unstranded = multi_class)],
            mo_u[, .(tx, match_class_unstranded = mono_class)])

message("Junction support")
js = junction_support(tx_junctions(q_ex), truth_junc = tx_junctions(t_ex), sr = sr)

q = merge(q_struct[, .(tx, chr, strand, gene, tx_start, tx_end, tx_len, n_exons)], m, by = "tx", all.x = TRUE)
q = merge(q, m_u, by = "tx", all.x = TRUE)
q = merge(q, js, by = "tx", all.x = TRUE)
q = merge(q, t_cls[, .(truth_tx = tx, truth_FL = FL, truth_tier = tier,
                       truth_category = structural_category)], by = "truth_tx", all.x = TRUE)
q[, exon_type := fifelse(n_exons > 1, "multi-exon", "mono-exon")]
q[, matched_any := match_class %in% c("full", "partial", "mono_match", "exon_overlap")]
q[, matched_exact := match_class %in% c("full", "mono_match")]
q[, matched_exact_T1 := matched_exact & truth_tier %in% "T1"]

if (!is.null(a$query_class)) {
  qc = fread(a$query_class)
  keep = intersect(c("isoform", "structural_category", "subcategory", "associated_gene",
                     "associated_transcript", "all_canonical", "RTS_stage",
                     "perc_A_downstream_TTS", "within_CAGE_peak", "dist_to_CAGE_peak",
                     "polyA_motif_found", "coding", "min_cov", "FL", "filter_result",
                     "diff_to_TSS", "diff_to_TTS"), names(qc))
  qc = qc[, keep, with = FALSE]
  setnames(qc, "isoform", "tx")
  q = merge(q, qc, by = "tx", all.x = TRUE)
} else {
  q[, `:=`(structural_category = NA_character_, filter_result = "unfiltered")]
}
if (!is.null(a$query_support)) {
  sup = fread(a$query_support)
  # First column is the isoform ID (tx / isoform_id); keep only numeric n_* support columns
  setnames(sup, 1, "tx")
  sup = sup[, c("tx", setdiff(grep("^n_", names(sup), value = TRUE), names(q))), with = FALSE]
  q = merge(q, sup, by = "tx", all.x = TRUE)
  q[, support_bin := support_bins(n_reads)]
} else {
  q[, support_bin := NA]
}

# Filter variants evaluated side by side (logical pass_* columns):
#   pass_none                 every candidate (unfiltered)
#   pass_published            SQANTI3 rules with filter_default_adapted.json (as in the manuscript)
#   pass_sqanti_default_sr    SQANTI3 filter_default.json incl. its short-read branch:
#                             FSM: perc_A_downstream_TTS <= 59
#                             rest: perc_A <= 59 & !RTS & (all canonical | min junction SR cov >= 3)
#                             (min SR coverage computed here from STAR SJ.out.tab, equivalent to
#                             SQANTI3 min_cov with --coverage)
q[, pass_none := TRUE]
if (!is.null(a$query_class)) {
  q[, pass_published := filter_result == "Isoform"]
  if ("min_junc_sr" %in% names(q)) {
    polyA_ok = suppressWarnings(as.numeric(q$perc_A_downstream_TTS)) <= 59
    polyA_ok[is.na(polyA_ok)] = FALSE
    rts = toupper(as.character(q$RTS_stage)) == "TRUE"
    sr3 = !is.na(q$min_junc_sr) & q$min_junc_sr >= 3
    q[, pass_sqanti_default_sr := fifelse(structural_category == "full-splice_match", polyA_ok,
                                          polyA_ok & !rts & (all_canonical %in% "canonical" | sr3))]
  }
}
pass_cols = grep("^pass_", names(q), value = TRUE)

# Bulk sampling depth of the query's gene (sum of bulk FL over the gene's bulk isoforms):
# exact-match precision is bounded by how deeply bulk Iso-Seq sampled that gene.
if ("associated_gene" %in% names(q)) {
  gfl = t_cls[, .(bulk_gene_FL = sum(FL)), by = associated_gene]
  q = merge(q, gfl, by = "associated_gene", all.x = TRUE)
  q[is.na(bulk_gene_FL), bulk_gene_FL := 0]
  q[, bulk_gene_FL_bin := cut(bulk_gene_FL, breaks = c(-Inf, 0, 9, 49, 199, Inf),
                              labels = c("0", "1-9", "10-49", "50-199", ">=200"))]
}
# Orthogonal support: exact bulk match, or (multi-exon) every junction seen in
# bulk long reads or short reads
q[, all_junc_lr_or_sr := if ("all_junc_sr" %in% names(q)) (all_junc_truth %in% TRUE) | (all_junc_sr %in% TRUE) else all_junc_truth %in% TRUE]
q[, supported_orthogonal := matched_exact | (exon_type == "multi-exon" & all_junc_lr_or_sr)]
fwrite(q, outp("query_annotated.tsv.gz"), sep = "\t")

# ---------------------------------------------------------------------------
# Precision
# ---------------------------------------------------------------------------
prec_fun = function(d) {
  d[, .(n = .N,
        prec_exact_T1 = mean(matched_exact_T1),
        prec_exact_any = mean(matched_exact),
        prec_any = mean(matched_any),
        frac_partial = mean(match_class == "partial"),
        frac_junc_truth = mean(frac_junc_truth, na.rm = TRUE),
        frac_all_junc_sr = if ("all_junc_sr" %in% names(d)) mean(all_junc_sr, na.rm = TRUE) else NA_real_,
        frac_supported_orthogonal = mean(supported_orthogonal))]
}
strata = list(
  overall = character(),
  filter = "filter_result",
  filter_exon = c("filter_result", "exon_type"),
  filter_category = c("filter_result", "structural_category"),
  filter_category_exon = c("filter_result", "structural_category", "exon_type"),
  filter_support = c("filter_result", "exon_type", "support_bin"),
  filter_bulkdepth = c("filter_result", "exon_type", "bulk_gene_FL_bin"),
  filter_category_bulkdepth = c("filter_result", "structural_category", "bulk_gene_FL_bin")
)
prec = rbindlist(lapply(names(strata), function(s) {
  by = strata[[s]]
  if (length(by) && !all(by %in% names(q))) return(NULL)
  res = if (length(by)) q[, prec_fun(.SD), by = by] else prec_fun(q)
  res[, stratum := s]
  res
}), fill = TRUE)
setcolorder(prec, "stratum")
fwrite(prec, outp("precision.tsv"), sep = "\t")

# ---------------------------------------------------------------------------
# Recall of bulk isoforms
# ---------------------------------------------------------------------------
t_ann = merge(t_struct[, .(tx, chr, strand, n_exons, FL, tier)],
              t_cls[, .(tx, structural_category, associated_gene)], by = "tx")
t_ann[, exon_type := fifelse(n_exons > 1, "multi-exon", "mono-exon")]
# recovered_<variant>: bulk isoform exactly matched by >= 1 query isoform passing that filter
for (v in pass_cols) {
  rv = paste0("recovered_", sub("^pass_", "", v))
  hit = unique(q[matched_exact == TRUE & get(v) == TRUE, truth_tx])
  t_ann[, (rv) := tx %in% hit]
}
t_ann[, recovered_anyclass_none := tx %in% unique(q[matched_any == TRUE, truth_tx])]
rec_cols = grep("^recovered_", names(t_ann), value = TRUE)

if (!is.null(a$gene_counts)) {
  gc = fread(a$gene_counts)
  setnames(gc, 1:2, c("associated_gene", "sc_gene_count"))
  t_ann = merge(t_ann, gc[, .(associated_gene, sc_gene_count)], by = "associated_gene", all.x = TRUE)
  t_ann[is.na(sc_gene_count), sc_gene_count := 0]
  t_ann[, gene_expressed_sc := sc_gene_count >= min_gene_count]
} else {
  t_ann[, gene_expressed_sc := TRUE]
}
t_ann[, FL_bin := cut(FL, breaks = c(-Inf, 0, 1, 2, 4, 9, 49, Inf),
                      labels = c("0", "1", "2", "3-4", "5-9", "10-49", ">=50"))]
fwrite(t_ann, outp("truth_annotated.tsv.gz"), sep = "\t")

rec_fun = function(d) d[, c(list(n = .N), lapply(.SD, mean)), .SDcols = rec_cols]
rec = rbindlist(list(
  t_ann[tier == "T1", rec_fun(.SD), by = .(exon_type)][, `:=`(stratum = "T1_all_genes")],
  t_ann[tier == "T1" & gene_expressed_sc == TRUE, rec_fun(.SD), by = .(exon_type)][, `:=`(stratum = "T1_expressed_genes")],
  t_ann[tier == "T1" & gene_expressed_sc == TRUE, rec_fun(.SD), by = .(exon_type, FL_bin)][, `:=`(stratum = "T1_expressed_by_FL")],
  t_ann[tier == "T1" & gene_expressed_sc == TRUE, rec_fun(.SD), by = .(exon_type, structural_category)][, `:=`(stratum = "T1_expressed_by_bulk_category")]
), fill = TRUE)
setcolorder(rec, "stratum")
fwrite(rec, outp("recall.tsv"), sep = "\t")

# ---------------------------------------------------------------------------
# Headline summary
# ---------------------------------------------------------------------------
tt = t_ann[tier == "T1" & gene_expressed_sc == TRUE]
summ = rbindlist(lapply(pass_cols, function(v) {
  d = q[get(v) == TRUE]
  rv = paste0("recovered_", sub("^pass_", "", v))
  data.table(label = a$label, filter = sub("^pass_", "", v), n_query = nrow(d),
             n_multi = d[exon_type == "multi-exon", .N],
             n_mono = d[exon_type == "mono-exon", .N],
             prec_exact_T1 = d[, mean(matched_exact_T1)],
             prec_exact_any = d[, mean(matched_exact)],
             prec_any = d[, mean(matched_any)],
             prec_exact_any_multi = d[exon_type == "multi-exon", mean(matched_exact)],
             prec_exact_any_mono = d[exon_type == "mono-exon", mean(matched_exact)],
             frac_supported_orthogonal = d[, mean(supported_orthogonal)],
             prec_exact_any_multi_bulkgene200 = d[exon_type == "multi-exon" & bulk_gene_FL >= 200, mean(matched_exact)],
             n_T1_expressed = nrow(tt),
             recall_T1_expressed = tt[, mean(get(rv))],
             recall_T1_expressed_multi = tt[exon_type == "multi-exon", mean(get(rv))])
}))
# Candidates removed by the published filter: how often do they match bulk?
if ("pass_published" %in% pass_cols) {
  d = q[pass_published == FALSE]
  summ = rbind(summ, data.table(label = a$label, filter = "removed_by_published", n_query = nrow(d),
                                n_multi = d[exon_type == "multi-exon", .N],
                                n_mono = d[exon_type == "mono-exon", .N],
                                prec_exact_T1 = d[, mean(matched_exact_T1)],
                                prec_exact_any = d[, mean(matched_exact)],
                                prec_any = d[, mean(matched_any)],
                                prec_exact_any_multi = d[exon_type == "multi-exon", mean(matched_exact)],
                                prec_exact_any_mono = d[exon_type == "mono-exon", mean(matched_exact)],
                                frac_supported_orthogonal = d[, mean(supported_orthogonal)],
                                prec_exact_any_multi_bulkgene200 = d[exon_type == "multi-exon" & bulk_gene_FL >= 200, mean(matched_exact)],
                                n_T1_expressed = nrow(tt), recall_T1_expressed = NA_real_,
                                recall_T1_expressed_multi = NA_real_))
}
fwrite(summ, outp("summary.tsv"), sep = "\t")
print(summ)
message("Done")
