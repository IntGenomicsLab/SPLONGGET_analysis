# Per-model support table for IsoQuant de novo transcript models:
# tx, n_reads (IsoQuant count, may be fractional), n_cells (barcodes with count > 0),
# and per-replicate counts when a file_name-grouped table exists.
# Optionally restrict cells to a QC-pass barcode list.
#
# Usage: Rscript isoquant_support.R <isoquant_prefix_dir> <name> <out.tsv> [<qc_cells.txt>]
#   e.g. .../isoquant/COLO829/COLO829 COLO829 out.tsv

require(data.table)
args = commandArgs(trailingOnly = TRUE)
d = args[1]
name = args[2]
out = args[3]
qc_cells = if (length(args) >= 4) fread(args[4], header = FALSE)[[1]] else NULL

tot = fread(file.path(d, paste0(name, ".discovered_transcript_counts.tsv")))
setnames(tot, c("tx", "n_reads"))

cb = fread(file.path(d, paste0(name, ".discovered_transcript_grouped_tag_CB_counts.linear.tsv")))
setnames(cb, c("tx", "CB", "count"))
cb = cb[count > 0]
cells = cb[, .(n_cells = uniqueN(CB)), by = tx]
if (!is.null(qc_cells)) {
  cells_qc = cb[CB %in% qc_cells, .(n_cells_qc = uniqueN(CB), n_reads_qc = sum(count)), by = tx]
  cells = merge(cells, cells_qc, by = "tx", all.x = TRUE)
}
res = merge(tot, cells, by = "tx", all.x = TRUE)

fn = file.path(d, paste0(name, ".discovered_transcript_grouped_file_name_counts.tsv"))
fn_lin = sub("\\.tsv$", ".linear.tsv", fn)
reps = NULL
if (file.exists(fn)) {
  reps = fread(fn)
  setnames(reps, 1, "tx")
} else if (file.exists(fn_lin)) {
  # IsoQuant run with --counts_format none: only the linear table exists
  lin = fread(fn_lin)
  setnames(lin, c("tx", "group", "count"))
  reps = dcast(lin, tx ~ group, value.var = "count", fill = 0)
}
if (!is.null(reps)) {
  setnames(reps, -1, paste0("n_reads_", names(reps)[-1]))
  res = merge(res, reps, by = "tx", all.x = TRUE)
}
for (v in setdiff(names(res), "tx")) set(res, which(is.na(res[[v]])), v, 0)
fwrite(res, out, sep = "\t")

# Long isoform x cell table for cell-saturation analysis
fwrite(cb, sub("\\.tsv$", "_cell_counts.tsv.gz", out), sep = "\t")
message(sprintf("%s: %d models, %d with >= 2 reads, %d cells", name, nrow(res), res[n_reads >= 2, .N], uniqueN(cb$CB)))
