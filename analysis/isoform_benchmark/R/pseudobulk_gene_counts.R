# Pseudobulk SPLONGGET gene counts (sum over all cell columns) from the
# nf-core/scnanoseq IsoQuant gene x cell count matrices. Several inputs
# (replicates) are summed into one table.
#
# Usage: Rscript pseudobulk_gene_counts.R <out.tsv> <gene_counts.tsv> [<gene_counts.tsv> ...]

require(data.table)
args = commandArgs(trailingOnly = TRUE)
out = args[1]
inputs = args[-1]

res = rbindlist(lapply(inputs, function(f) {
  message("Reading ", f)
  d = fread(f)
  setnames(d, 1, "gene_id")
  cells = setdiff(names(d), "gene_id")
  data.table(gene_id = d$gene_id, count = rowSums(d[, ..cells]), n_cells_detected = rowSums(d[, ..cells] > 0))
}))
res = res[, .(count = sum(count), n_cells_detected = sum(n_cells_detected)), by = gene_id]
fwrite(res, out, sep = "\t")
message(sprintf("Wrote %d genes; %d with count >= 10", nrow(res), res[count >= 10, .N]))
