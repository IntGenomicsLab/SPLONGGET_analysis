# Paths and tools shared by the isoform benchmark scripts.
# Every *.slurm script sources this file. Submit the scripts from the repository root,
#   sbatch analysis/isoform_benchmark/<script>.slurm
# and adapt the paths below to your system first. The defaults are the ones used for the paper.

# This folder (scripts, R/, rules JSON, SQANTI3 config template)
SCRIPTS=${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark

# Reference: 10x Genomics refdata-gex-GRCh38-2020-A (GENCODE v32), as used by nf-core/scnanoseq
REF_DIR=/gpfs1/project/prj_00009/references/10X_CellRanger_refdata-gex-GRCh38-2020-A
REF_FASTA=${REF_DIR}/fasta/genome.fa
REF_GTF=${REF_DIR}/genes/genes.gtf

# nf-core/scnanoseq results: <sample>/bam/dedup/<sample>.dedup.sorted.bam and
# <sample>/isoquant/<sample>.gene_counts.tsv
SCNANOSEQ_COLO=/staging/leuven/stg_00096/home/projects/2023_Cools_B-ALL/scnanoseq/COLO_data/results
SCNANOSEQ_BALL=/staging/leuven/stg_00096/home/projects/2023_Cools_B-ALL/scnanoseq/results

# Working directories: COLO829(BL) benchmark and B-ALL isoform set
DATA_COLO=/gpfs1/project/prj_00009/home/lharbers/projects/JD_DEV/SPLONGGET/revision_2/isoform_benchmark_COLO
DATA_BALL=/gpfs1/project/prj_00009/home/lharbers/projects/JD_DEV/SPLONGGET/revision_2/isoform_BALL

# Temporary files (STAR index and temp dirs, IsoQuant temp, caches)
TMP_ROOT=${TMP_ROOT:-/gpfs1/scratch/364/vsc36452/isoform_benchmark_tmp}

# Tools
# IsoQuant 3.11.1: https://depot.galaxyproject.org/singularity/isoquant:3.11.1--hdfd78af_0
ISOQUANT_IMG=/gpfs1/project/prj_00009/software/.singularity_cache/depot.galaxyproject.org-singularity-isoquant-3.11.1--hdfd78af_0.img
# Directories bound into the IsoQuant container (must contain inputs, outputs and TMP_ROOT)
ISOQUANT_BINDS=(-B /gpfs1/project/prj_00009 -B /gpfs1/scratch/364/vsc36452)
# SQANTI3 5.5.4 (git checkout; the `sqanti3` wrapper), run inside a conda env with its
# dependencies; the same env provides STAR 2.7.11b and samtools
SQANTI3=/gpfs1/project/prj_00009/home/lharbers/repositories/SQANTI3/sqanti3
ENV_RUN=("${MAMBA_EXE:-micromamba}" run -n sqanti3)
RSCRIPT=Rscript
