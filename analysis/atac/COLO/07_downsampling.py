"""
Reviewer Q3: how many single cells are needed to recover bulk ATAC-seq peaks?

Cells (QC-passing COLO829_rep1 + COLO829_rep2 = 4831 cells from cistopic_obj.pkl)
are randomly subsampled to 4000, 3000, 1000, 500, 200, 100 and 50 cells
(N_REPS seeded draws each), plus one "full" draw with all 4831 cells.
Each draw is aggregated into a pseudobulk and peaks are called with the same
pycisTopic/MACS2 parameters and consensus-peak step as 03_pycistopic.ipynb.

Two steps (run inside the pycistopic apptainer image):
    python 07_downsampling.py prep              # once: QC fragments -> parquet, draw table
    python 07_downsampling.py call --task $i    # per draw (SLURM array)
Recovery metrics and plots: 07c_downsampling_recovery.ipynb
"""
import argparse
import os

import numpy as np
import pandas as pd
import polars as pl

# ------------------------------------------------------------------ #
# Parameters
# ------------------------------------------------------------------ #
BASE_DIR = "/path/to/project/atac/revision/COLO"
CISTOPIC_OBJ = f"{BASE_DIR}/outs/cistopic_obj.pkl"
FRAGMENTS = {
    "COLO829_rep1": f"{BASE_DIR}/fragments/COLO829_rep1_corrected.tsv.gz",
    "COLO829_rep2": f"{BASE_DIR}/fragments/COLO829_rep2_corrected.tsv.gz",
}
BLACKLIST = "/path/to/hg38-blacklist.v2.bed"
CHROMSIZES_TSV = "/path/to/project/atac/revision/COLO/outs/qc/hg38.chrom_sizes_and_alias.tsv"  # existing cached file - UPDATE PATH if needed
OUT_DIR = f"{BASE_DIR}/downsampling"

CELL_NUMBERS = [4000, 3000, 1000, 500, 200, 100, 50]
N_REPS = 5
BASE_SEED = 2026

# identical to 03_pycistopic.ipynb
MACS_PARAMS = dict(
    macs_path="macs2",
    genome_size="hs",
    input_format="BEDPE",
    shift=73,
    ext_size=146,
    keep_dup="all",
    q_value=0.05,
)
PEAK_HALF_WIDTH = 250

FRAG_PARQUET = f"{OUT_DIR}/qc_cell_fragments.parquet"
DRAWS_TSV = f"{OUT_DIR}/draws.tsv"            # draw_id, n_cells, replicate, seed
DRAW_CELLS_TSV = f"{OUT_DIR}/draw_cells.tsv"  # draw_id, cell_id (long format)

# MACS narrowPeaks of the main analysis (03_pycistopic.ipynb: per-sample pseudobulk, all barcodes)
MAIN_MACS_DIR = f"{BASE_DIR}/outs/consensus_peak_calling/MACS"
NARROWPEAK_COLS = ["Chromosome", "Start", "End", "Name", "Score", "Strand",
                   "FC_summit", "-log10_pval", "-log10_qval", "Summit"]  # as loaded by pycisTopic


def load_chromsizes():
    # first two columns only (file has extra alias columns); drop header/non-numeric rows
    cs = pd.read_table(CHROMSIZES_TSV, header=None, usecols=[0, 1], names=["Chromosome", "End"], comment="#")
    cs["End"] = pd.to_numeric(cs["End"], errors="coerce")
    return cs.dropna().astype({"End": int}).reset_index(drop=True)


def prep():
    import pickle

    os.makedirs(OUT_DIR, exist_ok=True)

    # --- QC-passing cells of the two COLO829 replicates ---
    with open(CISTOPIC_OBJ, "rb") as f:
        cistopic_obj = pickle.load(f)
    cells = cistopic_obj.cell_data[["sample_id"]].copy()
    cells = cells[cells["sample_id"].isin(FRAGMENTS)]
    # pycisTopic cell names are "<barcode>[-suffix]___<sample>"; match on the barcode core
    # (before the first "-") because suffixes differ between cistopic_obj and fragment files
    cells["barcode"] = cells.index.str.rsplit("___", n=1).str[0].str.split("-").str[0]
    cells["cell_id"] = cells.index
    print(cells["sample_id"].value_counts())
    all_cells = np.sort(cells["cell_id"].to_numpy())
    print(f"{len(all_cells)} QC-passing cells")

    chromsizes = load_chromsizes()

    # --- fragments of QC cells only, one parquet for fast per-draw filtering ---
    frags = []
    for sample, path in FRAGMENTS.items():
        bc = cells.loc[cells["sample_id"] == sample, ["barcode", "cell_id"]]
        df = pl.read_csv(path, separator="\t", has_header=False,
                         new_columns=["Chromosome", "Start", "End", "barcode", "count"])
        n_bc = df["barcode"].n_unique()
        df = df.with_columns(pl.col("barcode").str.split("-").list.first())
        assert df["barcode"].n_unique() == n_bc, f"{sample}: barcode core not unique in fragment file"
        df = df.join(pl.from_pandas(bc), on="barcode", how="inner")
        n_found = df["cell_id"].n_unique()
        print(f"{sample}: {n_found}/{len(bc)} QC barcodes found among {n_bc} fragment-file barcodes")
        if n_found != len(bc):
            print("  cistopic barcodes e.g.:", bc["cell_id"].head(3).tolist())
            print("  fragment barcodes e.g.:", pl.read_csv(path, separator="\t", has_header=False, n_rows=3)[:, 3].to_list())
            raise SystemExit("QC barcodes missing from fragment file - check barcode naming")
        frags.append(df.select(["Chromosome", "Start", "End", "cell_id"]))
    frags = pl.concat(frags).filter(pl.col("Chromosome").is_in(chromsizes["Chromosome"].tolist()))
    frags.write_parquet(FRAG_PARQUET)
    print(f"{frags.height:,} fragments written to {FRAG_PARQUET}")

    # --- seeded draws: draw 0 = all cells (full pseudobulk reference) ---
    draws = [dict(draw_id="full", n_cells=len(all_cells), replicate=1, seed=-1)]
    draw_cells = [pd.DataFrame({"draw_id": "full", "cell_id": all_cells})]
    for n in CELL_NUMBERS:
        for rep in range(1, N_REPS + 1):
            seed = BASE_SEED + 1000 * rep + n
            draw_id = f"n{n}_rep{rep}"
            chosen = np.random.default_rng(seed).choice(all_cells, size=n, replace=False)
            draws.append(dict(draw_id=draw_id, n_cells=n, replicate=rep, seed=seed))
            draw_cells.append(pd.DataFrame({"draw_id": draw_id, "cell_id": np.sort(chosen)}))
    pd.DataFrame(draws).to_csv(DRAWS_TSV, sep="\t", index=False)
    pd.concat(draw_cells).to_csv(DRAW_CELLS_TSV, sep="\t", index=False)
    print(f"{len(draws)} draws -> SLURM array 0-{len(draws) - 1}")


def call(task):
    from pycisTopic.iterative_peak_calling import get_consensus_peaks
    from pycisTopic.pseudobulk_peak_calling import peak_calling

    draw = pd.read_table(DRAWS_TSV).iloc[task]
    draw_id = draw["draw_id"]
    cell_ids = pd.read_table(DRAW_CELLS_TSV).query("draw_id == @draw_id")["cell_id"].tolist()
    assert len(cell_ids) == draw["n_cells"]
    print(f"task {task}: {draw_id} ({len(cell_ids)} cells, seed {draw['seed']})")

    bed_dir = f"{OUT_DIR}/pseudobulk_bed"
    macs_dir = f"{OUT_DIR}/MACS"
    cons_dir = f"{OUT_DIR}/consensus"
    for d in (bed_dir, macs_dir, cons_dir, f"{OUT_DIR}/stats"):
        os.makedirs(d, exist_ok=True)

    # --- pseudobulk fragment bed ---
    frags = (pl.scan_parquet(FRAG_PARQUET)
             .filter(pl.col("cell_id").is_in(cell_ids))
             .collect()
             .sort(["Chromosome", "Start"])
             .to_pandas())
    bed_path = f"{bed_dir}/{draw_id}.bed.gz"
    frags[["Chromosome", "Start", "End", "cell_id"]].to_csv(
        bed_path, sep="\t", header=False, index=False, compression="gzip")
    frags_per_cell = frags["cell_id"].value_counts()

    # --- MACS2 via pycisTopic, same parameters as the main analysis ---
    narrow_peak_dict = peak_calling(
        bed_paths={draw_id: bed_path},
        outdir=macs_dir,
        n_cpu=1,
        _temp_dir=f"/tmp/ray_ds{task}",
        **MACS_PARAMS,
    )

    chromsizes = load_chromsizes()
    chromsizes.insert(1, "Start", 0)
    consensus = get_consensus_peaks(
        narrow_peaks_dict=narrow_peak_dict,
        peak_half_width=PEAK_HALF_WIDTH,
        chromsizes=chromsizes,
        path_to_blacklist=BLACKLIST,
    )
    consensus.to_bed(path=f"{cons_dir}/{draw_id}.bed", keep=True, compression="infer", chain=False)

    pd.DataFrame([dict(
        draw_id=draw_id,
        n_cells=draw["n_cells"],
        replicate=draw["replicate"],
        seed=draw["seed"],
        n_fragments=len(frags),
        median_fragments_per_cell=float(frags_per_cell.median()),
        n_macs_peaks=len(narrow_peak_dict[draw_id]),
        n_consensus_peaks=len(consensus),
    )]).to_csv(f"{OUT_DIR}/stats/{draw_id}.tsv", sep="\t", index=False)
    print("done")


def reference():
    """Main-pipeline reference without COLO829BL: consensus of the rep1 + rep2 MACS peaks."""
    import pyranges as pr
    from pycisTopic.iterative_peak_calling import get_consensus_peaks

    narrow_peak_dict = {
        s: pr.PyRanges(pd.read_table(f"{MAIN_MACS_DIR}/{s}_peaks.narrowPeak", header=None,
                                     names=NARROWPEAK_COLS))
        for s in FRAGMENTS
    }
    for s, p in narrow_peak_dict.items():
        print(f"{s}: {len(p):,} MACS peaks")

    chromsizes = load_chromsizes()
    chromsizes.insert(1, "Start", 0)
    consensus = get_consensus_peaks(
        narrow_peaks_dict=narrow_peak_dict,
        peak_half_width=PEAK_HALF_WIDTH,
        chromsizes=chromsizes,
        path_to_blacklist=BLACKLIST,
    )
    os.makedirs(f"{OUT_DIR}/consensus", exist_ok=True)
    consensus.to_bed(path=f"{OUT_DIR}/consensus/reps_main.bed", keep=True, compression="infer", chain=False)
    print(f"{len(consensus):,} rep1+rep2 consensus peaks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("step", choices=["prep", "call", "reference"])
    parser.add_argument("--task", type=int)
    args = parser.parse_args()
    if args.step == "prep":
        prep()
    elif args.step == "reference":
        reference()
    else:
        call(args.task)