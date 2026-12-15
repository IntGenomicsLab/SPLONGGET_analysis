# Structure-level matching of query isoforms (SPLONGGET) against a truth set
# (bulk Iso-Seq), plus splice-junction support. Pure data.table / GenomicRanges.
#
# Conventions: GTF coordinates are 1-based inclusive. An intron (junction) is
# (exon_end + 1, next_exon_start - 1), which is the convention of STAR SJ.out.tab.

require(data.table)
require(GenomicRanges)

# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

# Read exon records of a GTF/GFF (GTF-style attributes) into a data.table with
# columns chr, start, end, strand, tx, gene.
read_gtf_exons = function(path) {
  gtf = fread(cmd = paste("grep -v '^#'", shQuote(path)), sep = "\t", header = FALSE,
              quote = "", col.names = c("chr", "source", "feature", "start", "end",
                                        "score", "strand", "frame", "attr"))
  gtf = gtf[feature == "exon"]
  gtf[, tx := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
  gtf[, gene := sub('.*gene_id "([^"]+)".*', "\\1", attr)]
  gtf[, c("source", "feature", "score", "frame", "attr") := NULL]
  setkey(gtf, tx, start)
  gtf[]
}

# Read STAR SJ.out.tab files; returns unique junctions with summed unique reads.
read_sj_tabs = function(paths) {
  sj = rbindlist(lapply(paths, function(p) {
    fread(p, header = FALSE, col.names = c("chr", "istart", "iend", "strand_code",
                                           "motif", "annotated", "n_unique",
                                           "n_multi", "max_overhang"))
  }))
  sj[, .(sr_unique = sum(n_unique), sr_multi = sum(n_multi)), by = .(chr, istart, iend)]
}

# Vectorised fixed-string containment: does haystack[i] contain needle[i]?
stringi_contains = function(haystack, needle) {
  if (length(haystack) == 0) return(logical())
  if (requireNamespace("stringi", quietly = TRUE)) {
    return(stringi::stri_detect_fixed(haystack, needle))
  }
  mapply(function(h, n) grepl(n, h, fixed = TRUE), haystack, needle, USE.NAMES = FALSE)
}

# ---------------------------------------------------------------------------
# Transcript structure
# ---------------------------------------------------------------------------

# Per-transcript summary: n_exons, span, length, intron-chain key.
tx_structure = function(exons) {
  ex = copy(exons)
  setorder(ex, tx, start)
  ex[, .(chr = chr[1], strand = strand[1], gene = gene[1],
         tx_start = min(start), tx_end = max(end),
         tx_len = sum(end - start + 1L), n_exons = .N,
         chain = if (.N > 1) paste((end[-.N] + 1L), (start[-1] - 1L), sep = "-", collapse = ",")
                 else NA_character_),
     by = tx]
}

# Long table of introns per transcript.
tx_junctions = function(exons) {
  ex = copy(exons)
  setorder(ex, tx, start)
  ex[, if (.N > 1) .(chr = chr[1], strand = strand[1],
                     istart = end[-.N] + 1L, iend = start[-1] - 1L,
                     jidx = seq_len(.N - 1L)),
     by = tx]
}

# ---------------------------------------------------------------------------
# Matching
# ---------------------------------------------------------------------------

# Multi-exon matching on intron chains.
#   full    : identical intron chain (same chr, strand)
#   partial : query chain is a contiguous sub-chain of a truth chain
#             (e.g. 3'-truncated reads; analogous to ISM vs the truth set)
# Returns one row per multi-exon query tx: tx, multi_class, truth_tx.
# strand_aware = FALSE ignores strand (ONT cDNA strand can be ambiguous).
match_multi = function(q_struct, t_struct, strand_aware = TRUE) {
  q = q_struct[n_exons > 1, .(tx, chr, strand, chain)]
  # Optional 'priority' column on t_struct (e.g. bulk FL count): when a query
  # matches several truth txs, the highest-priority one is reported.
  if (!"priority" %in% names(t_struct)) t_struct = copy(t_struct)[, priority := 0]
  t = t_struct[n_exons > 1, .(truth_tx = tx, chr, strand, chain, priority)]
  keys = if (strand_aware) c("chr", "strand", "chain") else c("chr", "chain")

  # Full matches: keep one truth tx per query (truth sets can carry duplicates)
  full = t[q, on = keys, nomatch = NULL, .(tx = i.tx, truth_tx = x.truth_tx, priority = x.priority)]
  full = full[order(-priority), .(truth_tx = truth_tx[1]), by = tx]
  full[, multi_class := "full"]

  # Partial matches for the rest: candidate truth txs share the query's first
  # junction; then check delimited substring containment of the chain.
  rest = q[!tx %in% full$tx]
  rest[, first_j := sub(",.*", "", chain)]
  tj = t[, .(j = strsplit(chain, ",", fixed = TRUE)[[1]]), by = .(truth_tx, chr, strand, chain, priority)]
  # on = c(x_col = "i_col"): tj (x) column j joined to rest (i) column first_j
  jkeys = if (strand_aware) c("chr", "strand", j = "first_j") else c("chr", j = "first_j")
  cand = tj[rest, on = jkeys, nomatch = NULL, allow.cartesian = TRUE,
            .(tx = i.tx, q_chain = i.chain, truth_tx = x.truth_tx, t_chain = x.chain,
              priority = x.priority)]
  cand = cand[q_chain != t_chain]
  cand = cand[stringi_contains(paste0(",", t_chain, ","), paste0(",", q_chain, ","))]
  partial = cand[order(-priority), .(truth_tx = truth_tx[1]), by = tx]
  partial[, multi_class := "partial"]

  out = rbind(full, partial)
  out = merge(q[, .(tx)], out, by = "tx", all.x = TRUE)
  out[is.na(multi_class), multi_class := "none"]
  out[]
}

# Mono-exon matching.
#   mono_match   : >= min_recip reciprocal overlap with a mono-exonic truth tx
#   exon_overlap : >= min_q of the query lies within one exon of any truth tx
#   none
match_mono = function(q_struct, t_exons, t_struct, strand_aware = TRUE,
                      min_recip = 0.5, min_q = 0.5) {
  q = q_struct[n_exons == 1]
  if (nrow(q) == 0) return(data.table(tx = character(), mono_class = character(),
                                      truth_tx = character()))
  qg = GRanges(q$chr, IRanges(q$tx_start, q$tx_end),
               strand = if (strand_aware) q$strand else "*")
  mono_t = t_struct[n_exons == 1]
  tg = GRanges(mono_t$chr, IRanges(mono_t$tx_start, mono_t$tx_end),
               strand = if (strand_aware) mono_t$strand else "*")
  hits = suppressWarnings(findOverlaps(qg, tg, ignore.strand = !strand_aware))
  ov = width(suppressWarnings(pintersect(qg[queryHits(hits)], tg[subjectHits(hits)], ignore.strand = TRUE)))
  recip = pmin(ov / width(qg[queryHits(hits)]), ov / width(tg[subjectHits(hits)]))
  mm = data.table(qi = queryHits(hits), truth_tx = mono_t$tx[subjectHits(hits)], recip)
  mm = mm[recip >= min_recip][order(qi, -recip)][, .SD[1], by = qi]

  eg = GRanges(t_exons$chr, IRanges(t_exons$start, t_exons$end),
               strand = if (strand_aware) t_exons$strand else "*")
  hits2 = suppressWarnings(findOverlaps(qg, eg, ignore.strand = !strand_aware))
  ov2 = width(suppressWarnings(pintersect(qg[queryHits(hits2)], eg[subjectHits(hits2)], ignore.strand = TRUE)))
  eo = data.table(qi = queryHits(hits2), truth_tx = t_exons$tx[subjectHits(hits2)],
                  fq = ov2 / width(qg[queryHits(hits2)]))
  eo = eo[fq >= min_q][order(qi, -fq)][, .SD[1], by = qi]

  out = data.table(qi = seq_len(nrow(q)), tx = q$tx, mono_class = "none", truth_tx = NA_character_)
  out[eo, on = "qi", `:=`(mono_class = "exon_overlap", truth_tx = i.truth_tx)]
  out[mm, on = "qi", `:=`(mono_class = "mono_match", truth_tx = i.truth_tx)]
  out[, qi := NULL]
  out[]
}

# Junction support per query transcript: fraction / all of junctions found in
# (a) the truth long-read junction set and (b) short-read SJ.out.tab
# (>= min_sr unique reads). Strand-agnostic on purpose (SJ strand can be 0).
junction_support = function(q_junc, truth_junc = NULL, sr = NULL, min_sr = 1L) {
  j = copy(q_junc)
  if (!is.null(truth_junc)) {
    tj = unique(truth_junc[, .(chr, istart, iend)])
    tj[, in_truth := TRUE]
    j = merge(j, tj, by = c("chr", "istart", "iend"), all.x = TRUE)
    j[is.na(in_truth), in_truth := FALSE]
  }
  if (!is.null(sr)) {
    j = merge(j, sr[, .(chr, istart, iend, sr_unique)], by = c("chr", "istart", "iend"), all.x = TRUE)
    j[is.na(sr_unique), sr_unique := 0L]
    j[, in_sr := sr_unique >= min_sr]
  }
  agg = list(n_junc = quote(.N))
  if (!is.null(truth_junc)) agg = c(agg, list(frac_junc_truth = quote(mean(in_truth)),
                                              all_junc_truth = quote(all(in_truth))))
  if (!is.null(sr)) agg = c(agg, list(frac_junc_sr = quote(mean(in_sr)),
                                      all_junc_sr = quote(all(in_sr)),
                                      min_junc_sr = quote(min(sr_unique))))
  j[, eval(as.call(c(quote(list), agg))), by = tx]
}

# Convenience: full match table for a query vs truth.
match_isoforms = function(q_exons, t_exons, strand_aware = TRUE, sr = NULL) {
  qs = tx_structure(q_exons)
  ts = tx_structure(t_exons)
  mm = match_multi(qs, ts, strand_aware = strand_aware)
  mo = match_mono(qs, t_exons, ts, strand_aware = strand_aware)
  m = rbind(mm[, .(tx, match_class = multi_class, truth_tx)],
            mo[, .(tx, match_class = mono_class, truth_tx)])
  js = junction_support(tx_junctions(q_exons), truth_junc = tx_junctions(t_exons), sr = sr)
  out = merge(qs[, .(tx, chr, strand, gene, tx_start, tx_end, tx_len, n_exons)], m, by = "tx", all.x = TRUE)
  out = merge(out, js, by = "tx", all.x = TRUE)
  out[, exon_type := fifelse(n_exons > 1, "multi-exon", "mono-exon")]
  out[]
}
