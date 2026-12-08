# ATAC analysis

### file list and description 

All paths below are relative to `analysis/atac/`.

#### B-ALL - main pipeline (`BALL/`)
- `BALL/01_bam_filtering.ipynb` - filtering the bam files based on the sequence length <br>
- `BALL/02_fragment_creation.ipynb` - running SnapATAC2 <br>
- `BALL/02b_fragment_wrangling.ipynb` - wrangling the SnapATAC2 fragment files to make them compatible with pycistopic <br>
- `BALL/03_pycistopic.ipynb` - running pycistopic up to topic modelling  <br>
- `BALL/03a_pycistopic_modelling.slurm` - topic modelling slurm submission file <br>
- `BALL/03b_pycistopic_modelling.py` - topic modelling script <br>
- `BALL/04_pycistopic_post_modelling.ipynb` - post topic modelling analysis <br>
- `BALL/pycistopic_visualisation.ipynb` - pycistopic figures for the manuscript (QC stats, clustering, topic heatmap, number of DARs) <br>
- `BALL/dar_chr7_visualisation.ipynb` - R (karyoploteR) notebook plotting the chr7 DARs between D0 and Q1 tumour cells <br>

#### B-ALL - D0 and Q1 subset (`BALL/D0_Q1_subset/`)
- `BALL/D0_Q1_subset/01_subset_cistopic.ipynb` - subsetting the cells from D0 and Q1 <br>
- `BALL/D0_Q1_subset/02_pycistopic_modelling.py` - topic modelling for subset cells <br>
- `BALL/D0_Q1_subset/02_pycistopic_modelling.slurm` - topic modelling submission script for subset cells <br>
- `BALL/D0_Q1_subset/03_pycistopic_post_modelling.ipynb` - post topic modelling analysis <br>

#### B-ALL - Q3 subset (`BALL/Q3_subset/`)
- `BALL/Q3_subset/01_pycistopic.ipynb` - pycistopic running from scratch for Q3 cells <br>
- `BALL/Q3_subset/02_pycistopic_modelling.py` - topic modelling script <br>
- `BALL/Q3_subset/02_pycistopic_modelling.slurm` - topic modelling submission file <br>
- `BALL/Q3_subset/03_pycistopic_post_modelling.ipynb` - analysis post topic modelling <br>
- `BALL/Q3_subset/umap_coordinates_extraction.ipynb` - extract UMAP coordinates for plotting <br>

#### B-ALL - insertion-based peak calling (`BALL/insertion_based_calling/`)
Alternative peak calling on Tn5 cut sites (MACS3) per cell type, compared with the pycistopic/MACS2 pseudobulk approach.
- `BALL/insertion_based_calling/01_prepare_input_files.ipynb` - create the barcode / cell type annotation and sample-to-BAM tables used to split the BAM per cell type (v2: all normal cells pooled together) <br>
- `BALL/insertion_based_calling/02_separate_bams.txt` - command to split the BAMs per cell type with `split_bams_per_cluster_htslib` ([single_cell_toolkit](https://github.com/aertslab/single_cell_toolkit)) <br>
- `BALL/insertion_based_calling/03_peak_calling.slurm` - MACS3 cut-site peak calling per cell type (slurm array, one task per cell type) <br>
- `BALL/insertion_based_calling/04_pycistopic-custom1000.ipynb` - pycistopic on the MACS3 peaks, using the fragment files restricted to reads below 1 kbp <br>
- `BALL/insertion_based_calling/04_pycistopiccustom-all-reads-macs3-all-reads.ipynb` - pycistopic on the MACS3 peaks, using the fragment files with all reads <br>
- `BALL/insertion_based_calling/xx_nano_atac_style_fragment_file.slurm` - nanoATAC-style fragment files per sample (slurm array): for each read with a valid barcode and MAPQ >= 30, a 30 bp fragment at each Tn5 insertion site (read start and end); output is a sorted, bgzipped and tabix-indexed `fragments.tsv.gz` (`fragments_custom/`), used as input for `04_pycistopiccustom-all-reads-macs3-all-reads.ipynb` <br>

#### B-ALL - mappability (`BALL/mappability/`)
Compares the insertion-based, SPLONGGET 1 kbp (Q3 subset) and short-read consensus peak sets.
- `BALL/mappability/mappability_consensus_noblacklist.py` - re-derive the consensus peaks of the three peak sets without blacklist filtering <br>
- `BALL/mappability/mappability_consensus_noblacklist.slurm` - submission file for `mappability_consensus_noblacklist.py` <br>
- `BALL/mappability/mappability.ipynb` - mean multi-read mappability of the consensus peaks of the three peak sets, with and without blacklist filtering <br>
- `BALL/mappability/cistopic_qc_summary.ipynb` - summary of the pycistopic QC metrics for the three peak sets <br>

#### COLO829 (`COLO/`)
- `COLO/01_bam_filtering.slurm` - filtering the bam files based on the sequence length <br>
- `COLO/02_fragment_creation.ipynb` - running SnapATAC2 <br>
- `COLO/02b_fragment_wrangling.slurm`  - wrangling the SnapATAC2 fragment files to make them compatible with pycistopic <br>
- `COLO/03_pycistopic-Copy-for-IDR.ipynb` - getting peaks without any filetring based on p-values <br>
- `COLO/03_pycistopic.ipynb`  - running pycistopic up to topic modelling  <br>
- `COLO/03a_pycistopic_modelling.slurm`  - topic modelling  <br>
- `COLO/03b_pycistopic_modelling.py`  -  topic modelling  <br>
- `COLO/04_pycistopic_post_modelling.ipynb` - post topic modelling analysis <br>
- `COLO/05_jaccard_similarity.ipynb` - compare IDR and DNAsee I <br>
- `COLO/DARs_bw.R` - plotting DARs in COLO <br>
- `COLO/kneeplot.ipynb` - kneeplot for COLO <br>
- `COLO/06_COLO_flagstat.sh` - bases coverage extraction <br>
- `COLO/06_bases_covered.ipynb` - bases covered plot <br>
- `COLO/07_downsampling.py` - cell-number downsampling: subsample the QC-passing cells (4000 to 50 cells, 5 seeded draws each, plus all cells), make pseudobulks and call peaks with the same parameters as `03_pycistopic.ipynb` <br>
- `COLO/07a_downsampling_prep.slurm` - step 1: extract fragments and write the cell draws (`07_downsampling.py prep`) <br>
- `COLO/07b_downsampling_peaks.slurm` - step 2: peak calling per draw, slurm array (`07_downsampling.py call`) <br>
- `COLO/07c_downsampling_recovery.ipynb` - peak recovery per cell number against the full scATAC and the bulk DNase reference peak sets, and figure <br>

#### Genome track plots
- `bw_vis_with_genes.R` - pseudobulk bigwig tracks per cell type with gene annotation <br>
- `visualise_bigwigs.R` - pseudobulk bigwig tracks per cell type <br>
- `visualise_bw_per_cell_type_short_vs_long.R` - bigwig tracks per cell type, SPLONGGET vs short-read ATAC <br>



### The details on environment <br>
- `requirements_snapatac2.txt` for `02_fragment_creation.ipynb`
- `requirements_pycistopic.txt` for all the other notebooks and the python scripts (including `COLO/07_downsampling.py`)
- `requirements_plotting_R_SessionInfo.txt` for `bw_vis_with_genes.R`, `visualise_bigwigs.R` and `visualise_bw_per_cell_type_short_vs_long.R`


### Input files <br>
- the blacklist region for the ATAC analysis can be downloaded from here: https://github.com/aertslab/pycisTopic/blob/main/blacklist/hg38-blacklist.v2.bed


> **_NOTE:_**  Paths in the scripts are placeholders (`/path/to/...`, `/path/to/project/...`) and need to be updated to your own input/output directories. Slurm headers (`account`, `partition`, `cluster`, `mail@mail.mail`) need to be set for your cluster.
