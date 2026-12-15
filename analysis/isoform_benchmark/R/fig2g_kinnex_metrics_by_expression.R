# Fig. 2g: SPLONGGET isoforms vs the SMaHT bulk Kinnex reference. Precision, recall and orthogonal
# support by isoform expression (TPM bins), COLO829 (solid) and COLO829BL (dashed) in one panel,
# with the number of isoforms per bin underneath.
#
#   Recall: bulk Kinnex isoforms (T1: >= 2 full-length reads and passing the SQANTI3 rules, in genes
#           expressed in the single-cell data) binned by their bulk full-length (FL) TPM; fraction
#           recovered exactly by the SPLONGGET isoforms passing the published filter.
#   Precision / orthogonal support: SPLONGGET isoforms passing the published filter, binned by their
#           own pseudobulk TPM (IsoQuant read count / all IsoQuant reads of the sample * 1e6).
#           Unmatched SPLONGGET isoforms have no bulk TPM, so each side is binned by its own expression.
#   Bins: <1, 1-5, 5-10, 10-50, 50-100, >=100 TPM (right-closed, as in cut()).
#
# Usage: Rscript fig2g_kinnex_metrics_by_expression.R <benchmark_dir> <bulk_kinnex_dir> <plot_dir>
#   <benchmark_dir>    output of 40_benchmark_vs_bulk.slurm ($DATA_COLO/benchmark_kinnex/isoquant):
#                        <sample>_isoquant_summary.tsv              overall metrics (used as a check)
#                        <sample>_isoquant_query_annotated.tsv.gz   one row per SPLONGGET isoform
#                        <sample>_isoquant_truth_annotated.tsv.gz   one row per bulk isoform
#   <bulk_kinnex_dir>  output of 07_run_sqanti3_bulk_kinnex.slurm ($DATA_COLO/bulk_kinnex_smaht):
#                        sqanti3_<bulk sample>/isoforms_RulesFilter_result_classification.txt (FL totals)
# Writes <plot_dir>/kinnex_metrics_by_expression_both_lines{.png,_cairo_pdf.pdf,.tsv}

require(data.table)
require(ggplot2)
require(cowplot)
require(patchwork)

args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
bdir = args[1]
kdir = args[2]
pdir = args[3]
script_dir = dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "..", "..", "..", "functions", "save_and_plot.R"))

samples = c(COLO829 = "COLO829T", COLO829BL = "COLO829BL")   # SPLONGGET sample -> bulk sample
tpm_breaks = c(-Inf, 1, 5, 10, 50, 100, Inf)
tpm_levels = c("<1", "1-5", "5-10", "10-50", "50-100", ">=100")
tpm_labels = c("<1", "1–5", "5–10", "10–50", "50–100", "≥100")
bin_tpm = function(tpm) factor(cut(tpm, breaks = tpm_breaks, labels = tpm_levels), levels = tpm_levels,
                               labels = tpm_labels)

# ---------------------------------------------------------------------------
# Overall metrics (published filter), used to check the per-isoform table
# ---------------------------------------------------------------------------
sm = rbindlist(lapply(names(samples), function(s)
  fread(file.path(bdir, paste0(s, "_isoquant_summary.tsv")))[filter == "published"][, sample := s]))
stopifnot(nrow(sm) == 2)
# overall numbers quoted in the Results (both cell lines pooled)
message(sprintf("Exact bulk match: %.1f%%; orthogonal support: %.1f%% (n = %d isoforms)",
                100 * sm[, sum(prec_exact_any * n_query) / sum(n_query)],
                100 * sm[, sum(frac_supported_orthogonal * n_query) / sum(n_query)], sum(sm$n_query)))

# ---------------------------------------------------------------------------
# Recall by bulk isoform expression (bulk FL TPM = FL / all FL reads of the bulk sample * 1e6)
# ---------------------------------------------------------------------------
rt = rbindlist(lapply(names(samples), function(s) {
  cls = fread(file.path(kdir, paste0("sqanti3_", samples[[s]]), "isoforms_RulesFilter_result_classification.txt"),
              select = c("isoform", "FL"))
  cls[is.na(FL), FL := 0]
  fl_total = sum(cls$FL)
  ta = fread(file.path(bdir, paste0(s, "_isoquant_truth_annotated.tsv.gz")))[tier == "T1" & gene_expressed_sc == TRUE]
  stopifnot(nrow(ta) > 0, !anyNA(ta$recovered_published))
  ta[, tpm_bin := bin_tpm(FL / fl_total * 1e6)]
  ta[, .(n = .N, value = mean(recovered_published)), by = tpm_bin][, `:=`(sample = s, metric = "Recall")]
}))
stopifnot(nrow(rt) == 12, !anyNA(rt$tpm_bin))

# ---------------------------------------------------------------------------
# Precision and orthogonal support by SPLONGGET isoform expression
# ---------------------------------------------------------------------------
qb = rbindlist(lapply(names(samples), function(s) {
  q = fread(file.path(bdir, paste0(s, "_isoquant_query_annotated.tsv.gz")),
            select = c("n_reads", "pass_published", "matched_exact", "supported_orthogonal"))
  stopifnot(!anyNA(q$n_reads), is.logical(q$pass_published))
  q[, tpm := n_reads / sum(n_reads) * 1e6]
  q = q[pass_published == TRUE]
  # the per-isoform flags must reproduce the overall precision and orthogonal support
  r = sm[sample == s]
  stopifnot(nrow(q) == r$n_query, !anyNA(q$matched_exact), !anyNA(q$supported_orthogonal),
            abs(mean(q$matched_exact) - r$prec_exact_any) < 1e-9,
            abs(mean(q$supported_orthogonal) - r$frac_supported_orthogonal) < 1e-9)
  q[, tpm_bin := bin_tpm(tpm)]
  q[, .(n = .N, Precision = mean(matched_exact), `Orthogonal support` = mean(supported_orthogonal)),
    by = tpm_bin][, sample := s]
}))

mx = rbind(melt(qb, id.vars = c("sample", "tpm_bin", "n"), variable.name = "metric",
                value.name = "value", variable.factor = FALSE),
           rt[, .(sample, tpm_bin, n, metric, value)],
           use.names = TRUE)
mx[, metric := factor(metric, levels = c("Precision", "Recall", "Orthogonal support"))]
mx[, sample := factor(sample, levels = names(samples))]
stopifnot(nrow(mx) == 36, !anyNA(mx$tpm_bin), !anyNA(mx$metric))
setorder(mx, sample, metric, tpm_bin)
print(dcast(mx, sample + tpm_bin ~ metric, value.var = "value"))
dir.create(pdir, showWarnings = FALSE, recursive = TRUE)
fwrite(mx, file.path(pdir, "kinnex_metrics_by_expression_both_lines.tsv"), sep = "\t")

# ---------------------------------------------------------------------------
# Top: metrics. Colour-blind safe Okabe-Ito colours plus a point shape per metric;
# line type per cell line.
# ---------------------------------------------------------------------------
metric_cols = setNames(c("#E69F00", "#0072B2", "#009E73"), levels(mx$metric))
metric_shapes = setNames(c(16, 17, 15), levels(mx$metric))
sample_lty = setNames(c("solid", "22"), names(samples))

pf = ggplot(mx, aes(x = tpm_bin, y = value, colour = metric, shape = metric, linetype = sample,
                    group = interaction(metric, sample))) +
  geom_line(linewidth = 1) +
  geom_point(size = 3.2) +
  scale_colour_manual(values = metric_cols, name = NULL) +
  scale_shape_manual(values = metric_shapes, name = NULL) +
  scale_linetype_manual(values = sample_lty, name = NULL) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02)), labels = scales::percent) +
  guides(linetype = guide_legend(override.aes = list(shape = NA, colour = "grey20"), order = 2),
         colour = guide_legend(order = 1), shape = guide_legend(order = 1)) +
  labs(x = "Isoform expression (TPM)", y = "SPLONGGET vs bulk Kinnex") +
  theme_cowplot(font_size = 14) +
  theme(text = element_text(family = "Helvetica"), legend.position = "top", legend.justification = "left",
        axis.text.x = element_text(size = 12), legend.key.width = unit(1.6, "cm"),
        legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0, "pt"))

# ---------------------------------------------------------------------------
# Bottom: isoforms per bin. SPLONGGET isoforms (precision / orthogonal support denominator) and
# bulk isoforms (recall denominator), per cell line; taken from mx itself.
# ---------------------------------------------------------------------------
n_rows = c("SPLONGGET COLO829", "SPLONGGET COLO829BL", "Bulk COLO829", "Bulk COLO829BL")
nt = rbind(mx[metric == "Precision", .(row = paste("SPLONGGET", sample), tpm_bin, n)],
           mx[metric == "Recall", .(row = paste("Bulk", sample), tpm_bin, n)])
nt[, row := factor(row, levels = n_rows)]
stopifnot(nrow(nt) == 24, all(mx[metric == "Orthogonal support", n] == mx[metric == "Precision", n]),
          min(nt$n) > 100)
# bar colours kept clear of the metric colours: purple = SPLONGGET, grey = bulk; dark = COLO829, light = COLO829BL
n_cols = setNames(c("#A8417F", "#E3B3CF", "#4D4D4D", "#C4C4C4"), n_rows)
kfmt = function(x) ifelse(x >= 1e3, paste0(x / 1e3, "k"), as.character(x))
ptab = ggplot(nt, aes(x = tpm_bin, y = n, fill = row)) +
  geom_col(position = position_dodge(0.85), width = 0.8, colour = "grey20", linewidth = 0.2) +
  scale_x_discrete(drop = FALSE) +
  scale_fill_manual(values = n_cols, name = NULL) +
  scale_y_log10(breaks = c(100, 1e3, 1e4, 1e5), labels = kfmt, expand = expansion(mult = c(0, 0.05))) +
  coord_cartesian(ylim = c(100, 2e5)) +
  labs(x = NULL, y = "Isoforms") +
  guides(fill = guide_legend(nrow = 1)) +
  theme_cowplot(font_size = 12) +
  theme(text = element_text(family = "Helvetica"), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom", legend.justification = "left", legend.key.size = unit(0.4, "cm"),
        legend.text = element_text(size = 10))

pf_n = (pf / ptab) + plot_layout(heights = c(1, 0.3)) +
  plot_annotation(caption = paste0("Recall: bulk Kinnex isoforms binned by bulk full-length TPM.\n",
                                   "Precision, orthogonal support: SPLONGGET isoforms binned by pseudobulk TPM.\n",
                                   "COLO829BL has no matched short reads; its orthogonal support uses bulk long-read junctions only."),
                  theme = theme(plot.caption = element_text(size = 10, hjust = 0, colour = "grey30", family = "Helvetica")))

save_and_plot(pf_n, file.path(pdir, "kinnex_metrics_by_expression_both_lines"), width = 8.6, height = 8,
              output = c("png", "cairo_pdf"))
message("done")
