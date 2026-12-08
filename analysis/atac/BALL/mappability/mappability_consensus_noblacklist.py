# Re-derive consensus peaks WITHOUT blacklist filtering for the three peak sets
# compared in mappability.ipynb. The blacklist is only applied in get_consensus_peaks,
# so the existing MACS narrowPeak files are reused (MACS output is unaffected by it).
#
# For verification, the consensus is also recomputed WITH the blacklist and its size
# compared to the original consensus_regions.bed.

import glob
import os

import pandas as pd
import pyranges as pr
from pycisTopic.iterative_peak_calling import get_consensus_peaks

base = "/path/to/project"
blacklist = "/path/to/hg38-blacklist.v2.bed"

# name: (narrowPeak dir, output consensus_peak_calling dir)
peak_sets = {
    "insertion_based": (f"{base}/atac/revision/macs3_calling/peak_calls",
                        f"{base}/atac/revision/macs3_calling/outs_custom_all_reads/consensus_peak_calling"),
    "splongget_1kbp": (f"{base}/atac/Q3_subset/outs/consensus_peak_calling/MACS",
                       f"{base}/atac/Q3_subset/outs/consensus_peak_calling"),
    "short_read": (f"{base}/shortread_atac/outs/consensus_peak_calling/MACS",
                   f"{base}/shortread_atac/outs/consensus_peak_calling"),
}
peak_half_width = 250

chromsizes = pd.read_table(
    "http://hgdownload.cse.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes",
    header=None, names=["Chromosome", "End"],
)
chromsizes.insert(1, "Start", 0)


def load_narrow_peak(file_path):
    if os.path.getsize(file_path) == 0:
        return None
    df = pd.read_csv(file_path, sep="\t", header=None)
    df.columns = ["Chromosome", "Start", "End", "Name", "Score", "Strand",
                  "FC_summit", "-log10_pval", "-log10_qval", "Summit"]
    return pr.PyRanges(df)


def write_sorted_bed(gr, path):
    gr.to_bed(path=path, keep=True, compression="infer", chain=False)
    df = pd.read_csv(path, sep="\t", header=None)
    df.sort_values([0, 1, 2]).to_csv(path, sep="\t", header=False, index=False)


for name, (peak_dir, out_dir) in peak_sets.items():
    narrow_peak_dict = {}
    for f in sorted(glob.glob(os.path.join(peak_dir, "*_peaks.narrowPeak"))):
        gr = load_narrow_peak(f)
        if gr is None:
            print(f"[{name}] {os.path.basename(f)} is empty, skipping")
            continue
        narrow_peak_dict[os.path.basename(f).replace("_peaks.narrowPeak", "")] = gr
    print(f"[{name}] {len(narrow_peak_dict)} pseudobulks: {list(narrow_peak_dict)}")

    # Verification: with blacklist should reproduce the original consensus size
    with_bl = get_consensus_peaks(narrow_peak_dict, peak_half_width,
                                  chromsizes=chromsizes, path_to_blacklist=blacklist)
    orig = os.path.join(out_dir, "consensus_regions.bed")
    n_orig = sum(1 for _ in open(orig)) if os.path.exists(orig) else "n/a"
    print(f"[{name}] with blacklist: {len(with_bl)} regions (original file: {n_orig})")

    no_bl = get_consensus_peaks(narrow_peak_dict, peak_half_width,
                                chromsizes=chromsizes, path_to_blacklist=None)
    out = os.path.join(out_dir, "consensus_regions.noblacklist.sort.bed")
    write_sorted_bed(no_bl, out)
    print(f"[{name}] without blacklist: {len(no_bl)} regions -> {out}")
