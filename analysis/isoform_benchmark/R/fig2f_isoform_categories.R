# Fig. 2f: structural categories of the final B-ALL isoform set
# (joint IsoQuant models -> SQANTI3 rules, filter_default_adapted.json; no read cutoff).
# Counts are read from the table written by R/53_ball_final_isoforms.R (53_ball_final_isoforms.slurm).
#
# Usage: Rscript fig2f_isoform_categories.R <B_ALL_category_by_exon.tsv> <out_basename>
#   e.g. $DATA_BALL/final/B_ALL_category_by_exon.tsv $DATA_BALL/plots/isoform_quantification_transcript_types

require(data.table)
require(ggplot2)
require(cowplot)

args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
in_file = args[1]
bname = args[2]

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])),
                 "..", "..", "..", "functions", "save_and_plot.R"))

type_levels = c("FSM", "ISM", "NIC", "NNC", "Genic", "Antisense", "Genic fusion", "Intergenic", "Genic intron")
dt = fread(in_file)
setnames(dt, "category_label", "type")
stopifnot(setequal(unique(dt$type), type_levels))
dt[, type := factor(type, levels = type_levels)]
dt[, exon_type := factor(exon_type, levels = c("mono-exon", "multi-exon"))]
tot = dt[, .(count = sum(count)), by = type]
message(sprintf("Total isoforms plotted: %s", format(sum(tot$count), big.mark = ",")))
print(dcast(dt, type ~ exon_type, value.var = "count"))

# Plot: bars stacked by exon type (mono-exon lighter), total on top
plt = ggplot(dt, aes(x = type, y = count, fill = type)) +
	geom_col(aes(alpha = exon_type), position = "stack") +
	geom_text(data = tot, aes(x = type, y = count, label = scales::comma(count)), inherit.aes = FALSE,
						vjust = -0.4, size = 3.5, show.legend = FALSE) +
	scale_fill_brewer(palette = "Paired", guide = "none") +
	scale_alpha_manual(values = c("mono-exon" = 0.45, "multi-exon" = 1), name = NULL) +
	theme_cowplot() +
	labs(y = "Number of transcripts", x = "") +
	scale_y_continuous(expand = expansion(mult = c(0, 0.08)), labels = scales::comma_format()) +
	theme(legend.position = c(0.6, 0.85),
				text = element_text(family = "Helvetica"),
				axis.text.x = element_text(angle = 45, hjust = 1))

save_and_plot(plt, bname, width = 8, height = 6, output = c("cairo_pdf", "png"))
