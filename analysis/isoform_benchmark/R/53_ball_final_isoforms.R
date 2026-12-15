# Final isoform set for an IsoQuant -> SQANTI3-rules run:
#   keep = SQANTI3 rules (filter_default_adapted.json) pass  [AND n_reads >= min_reads, default 0 = no cutoff]
# Re-applies the JSON rules from the classification as a sanity check, and writes
# the tables used for Fig. 2f and the numbers quoted in the Results.
#
# Usage: Rscript 53_ball_final_isoforms.R <sqanti_dir> <support.tsv> <outdir> <name> [<min_reads>=0]
#   sqanti_dir : SQANTI3 output dir (isoforms_RulesFilter_result_classification.txt, isoforms_corrected.gtf)
#   support.tsv: output of isoquant_support.R (tx, n_reads, n_cells, n_reads_<label> ...)
# Outputs (in <outdir>):
#   <name>_classification_final.tsv  kept isoforms: SQANTI3 columns + support + category_label
#   <name>_isoforms_final.gtf        kept isoforms, subset of isoforms_corrected.gtf
#   <name>_category_by_exon.tsv      category_label x exon_type counts (all 9 labels)
#   <name>_per_timepoint.tsv         per label: isoforms with >= 1 and >= 5 reads
#   <name>_summary.tsv               metric / value pairs quoted in the text

require(data.table)
args = commandArgs(trailingOnly = TRUE)
sqanti_dir = args[1]
support_file = args[2]
outdir = args[3]
name = args[4]
min_reads = if (length(args) >= 5) as.numeric(args[5]) else 0
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat_labels = c("full-splice_match" = "FSM", "incomplete-splice_match" = "ISM",
               "novel_in_catalog" = "NIC", "novel_not_in_catalog" = "NNC",
               "genic" = "Genic", "antisense" = "Antisense", "fusion" = "Genic fusion",
               "intergenic" = "Intergenic", "genic_intron" = "Genic intron")

cls = fread(file.path(sqanti_dir, "isoforms_RulesFilter_result_classification.txt"))
sup = fread(support_file)
setnames(sup, 1, "isoform")

# --- Sanity check: re-apply filter_default_adapted.json --------------------------
#   FSM : perc_A_downstream_TTS in [0, 59]
#   rest: perc_A_downstream_TTS in [0, 59] & all_canonical == "canonical" & RTS_stage == FALSE
polyA_ok = !is.na(cls$perc_A_downstream_TTS) & cls$perc_A_downstream_TTS >= 0 & cls$perc_A_downstream_TTS <= 59
canon_ok = !is.na(cls$all_canonical) & cls$all_canonical == "canonical"
rts_ok = !is.na(cls$RTS_stage) & toupper(as.character(cls$RTS_stage)) == "FALSE"
cls[, rules_reapplied := fifelse(structural_category == "full-splice_match", polyA_ok,
                                 polyA_ok & canon_ok & rts_ok)]
n_rules_sqanti = cls[filter_result == "Isoform", .N]
n_rules_reapplied = cls[rules_reapplied == TRUE, .N]
n_disagree = cls[(filter_result == "Isoform") != rules_reapplied, .N]
message(sprintf("Rules pass: SQANTI3 %d, re-applied %d, disagreeing %d", n_rules_sqanti, n_rules_reapplied, n_disagree))

# --- Final set ----------------------------------------------------------------------
missing_support = cls[!isoform %in% sup$isoform, .N]
if (missing_support > 0) warning(sprintf("%d SQANTI3 isoforms have no support row (treated as 0 reads)", missing_support))
d = merge(cls, sup, by = "isoform", all.x = TRUE)
num_sup = setdiff(names(sup), "isoform")
for (v in num_sup) set(d, which(is.na(d[[v]])), v, 0)
d[, exon_type := fifelse(exons > 1, "multi-exon", "mono-exon")]
d[, category_label := factor(cat_labels[structural_category], levels = cat_labels)]
if (d[is.na(category_label), .N] > 0) stop("Unmapped structural categories: ",
                                           paste(unique(d[is.na(category_label), structural_category]), collapse = ", "))
d[, keep := filter_result == "Isoform" & n_reads >= min_reads]
fin = d[keep == TRUE]
fin[, keep := NULL]
fwrite(fin, file.path(outdir, paste0(name, "_classification_final.tsv")), sep = "\t")

# GTF subset (isoforms_corrected.gtf carries the same IDs as the classification)
gtf = fread(file.path(sqanti_dir, "isoforms_corrected.gtf"), sep = "\t", header = FALSE, quote = "")
gtf[, tid := sub('.*transcript_id "([^"]+)".*', "\\1", V9)]
gtf_fin = gtf[tid %in% fin$isoform]
if (uniqueN(gtf_fin$tid) != nrow(fin)) stop("GTF subset does not contain every kept isoform")
gtf_fin[, tid := NULL]
fwrite(gtf_fin, file.path(outdir, paste0(name, "_isoforms_final.gtf")), sep = "\t",
       col.names = FALSE, quote = FALSE)

# Category x exon type (all 9 categories, both exon types, zeros kept)
cx = fin[, .N, by = .(category_label, exon_type)]
cx = merge(CJ(category_label = factor(cat_labels, levels = cat_labels),
              exon_type = c("multi-exon", "mono-exon")),
           cx, by = c("category_label", "exon_type"), all.x = TRUE)
cx[is.na(N), N := 0]
setnames(cx, "N", "count")
fwrite(cx, file.path(outdir, paste0(name, "_category_by_exon.tsv")), sep = "\t")

# Per-timepoint (file_name-grouped counts; CB tables can merge colliding barcodes)
tp_cols = grep("^n_reads_", names(fin), value = TRUE)
tp_cols = setdiff(tp_cols, "n_reads_qc")
tp = rbindlist(lapply(tp_cols, function(v) data.table(
  timepoint = sub("^n_reads_", "", v),
  n_isoforms_ge1_read = sum(fin[[v]] >= 1),
  n_isoforms_ge5_reads = sum(fin[[v]] >= 5),
  n_FSM_ge1_read = sum(fin[[v]] >= 1 & fin$category_label == "FSM"),
  n_NIC_NNC_ge1_read = sum(fin[[v]] >= 1 & fin$category_label %in% c("NIC", "NNC")))))
fwrite(tp, file.path(outdir, paste0(name, "_per_timepoint.tsv")), sep = "\t")

# Summary numbers for the text
n_fin = nrow(fin)
cnt = function(lab) fin[category_label == lab, .N]
s = data.table(metric = c(
  "min_reads", "n_models", "n_rules_pass_sqanti3", "n_rules_pass_reapplied", "n_rules_disagree",
  "n_rules_pass_lt_min_reads", "n_final", "pct_final_of_models",
  "n_FSM", "pct_FSM", "n_ISM", "n_NIC", "n_NNC", "n_NIC_NNC", "pct_NIC_NNC",
  "n_other_categories", "n_categories_present", "n_multi_exon", "n_mono_exon", "pct_multi_exon",
  "n_mono_exon_FSM", "n_genes", "n_novel_genes",
  "pct_FSM_among_multi_exon"),
  value = c(
    min_reads, nrow(cls), n_rules_sqanti, n_rules_reapplied, n_disagree,
    d[filter_result == "Isoform" & n_reads < min_reads, .N], n_fin, 100 * n_fin / nrow(cls),
    cnt("FSM"), 100 * cnt("FSM") / n_fin, cnt("ISM"), cnt("NIC"), cnt("NNC"),
    cnt("NIC") + cnt("NNC"), 100 * (cnt("NIC") + cnt("NNC")) / n_fin,
    fin[!category_label %in% c("FSM", "ISM", "NIC", "NNC"), .N],
    uniqueN(fin$category_label), fin[exon_type == "multi-exon", .N], fin[exon_type == "mono-exon", .N],
    100 * fin[exon_type == "multi-exon", .N] / n_fin,
    fin[exon_type == "mono-exon" & category_label == "FSM", .N],
    uniqueN(fin$associated_gene), uniqueN(fin[grepl("^novel", associated_gene), associated_gene]),
    100 * fin[exon_type == "multi-exon" & category_label == "FSM", .N] / fin[exon_type == "multi-exon", .N]))
s[, value := round(value, 2)]
fwrite(s, file.path(outdir, paste0(name, "_summary.tsv")), sep = "\t")
print(s)
print(dcast(cx, category_label ~ exon_type, value.var = "count"))
print(tp)
