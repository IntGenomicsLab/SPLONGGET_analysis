#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=150G
#SBATCH --time=24:00:00
#SBATCH --account=account
#SBATCH --partition=partition
#SBATCH --cluster=cluster
#SBATCH --output=logs/%j_%x.out
#SBATCH --error=logs/%j_%x.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=mail@mail.mail
#SBATCH --array=1-4

set -euo pipefail  # Exit on error, undefined variables, and pipe failures

ARRAY=(
D0
Q1
Q2
Q3
)

SAMPLE=${ARRAY[$SLURM_ARRAY_TASK_ID-1]}

echo $SAMPLE

INBAM=/path/to/project/scdnalong/results_duplicates_fixed/${SAMPLE}/bam/dedup/${SAMPLE}.dedup.sorted.bam
OUTDIR=/path/to/project/atac/revision/macs3_calling/fragments_custom/${SAMPLE}/
VALID_BARCODES=/path/to/project/scdnalong/results_duplicates_fixed/${SAMPLE}/flexiplex/${SAMPLE}_known_barcodes.txt
MIN_SIZE=60       # Minimum fragment size (to avoid overlap: 2*30bp = 60bp minimum)
MAX_SIZE=1000000     # Maximum fragment size
FLANK_SIZE=30     # Creates 30bp fragments (15bp on each side of cut site)
MIN_MAPQ=30       # Minimum mapping quality
THREADS=$SLURM_CPUS_PER_TASK
MAX_MEM=150G

mkdir -p $OUTDIR

# make thhe code below work for different samplesin ARRAY - submit as separate jobs


echo "Starting fragment extraction at $(date)"
echo "Configuration:"
echo "  - Creating ${FLANK_SIZE}bp flanks starting from each Tn5 site (total ${FLANK_SIZE} bp per site)"
echo "  - Minimum read size: ${MIN_SIZE}bp (to prevent overlap)"
echo "  - Maximum read size: ${MAX_SIZE}bp"
echo "  - Minimum MAPQ: ${MIN_MAPQ}"
echo ""
echo "Loading valid barcodes..."
n_barcodes=$(wc -l < $VALID_BARCODES)
echo "Loaded $n_barcodes valid barcodes"
echo "Processing BAM file..."

ml SAMtools/1.22
ml HTSlib/1.22
# Step 1: Extract and create fragments
echo "Step 1: Extracting fragments from BAM..."
samtools view -F 4 -F 256 -F 2048 -q $MIN_MAPQ $INBAM \
    | awk -vOFS='\t' -vmin=$MIN_SIZE -vmax=$MAX_SIZE -vflank=$FLANK_SIZE -vbc_file="$VALID_BARCODES" '
        BEGIN {
            if (bc_file != "") {
                while((getline < bc_file) > 0) valid_bc[$1]=1;
            }
            processed = 0;
            passed = 0;
        }
        {
            processed++;
            if (processed % 10000000 == 0) {
                print "Processed " processed " reads, passed filters: " passed " reads (" int(passed*2) " Tn5 fragments)" > "/dev/stderr";
            }

            # Extract barcode from CB tag
            barcode = "";
            for (i=12; i<=NF; i++) {
                if ($i ~ /^CB:Z:/) {
                    split($i, tag, ":");
                    barcode = tag[3];
                    break;
                }
            }

            if (barcode == "") next;
            if (bc_file != "" && !(barcode in valid_bc)) next;

            flag = $2;
            chr = $3;
            pos = $4 - 1;  # Convert to 0-based

            # Calculate alignment length from CIGAR string
            cigar = $6;
            alen = 0;
            while (match(cigar, /([0-9]+)([MIDNSHPX=])/, arr)) {
                if (arr[2] == "M" || arr[2] == "D" || arr[2] == "N" || arr[2] == "=" || arr[2] == "X") {
                    alen += arr[1];
                }
                cigar = substr(cigar, RSTART + RLENGTH);
            }

            # Determine strand and set coordinates accordingly
            is_reverse = and(flag, 16);

            if (is_reverse) {
                # Reverse strand: fragment end is at pos, start is at pos + alen
                frag_start = pos;
                frag_end = pos + alen;
            } else {
                # Forward strand: fragment start is at pos, end is at pos + alen
                frag_start = pos;
                frag_end = pos + alen;
            }

            frag_size = frag_end - frag_start;

            if (frag_size >= min && frag_size <= max) {
                passed++;

                # 5-prime Tn5 site (always the lower coordinate)
                fivep_start = frag_start;
                fivep_end = frag_start + flank;
                print chr, fivep_start, fivep_end, barcode, 1;

                # 3-prime Tn5 site (always the higher coordinate)
                threep_start = frag_end - flank;
                threep_end = frag_end;
                print chr, threep_start, threep_end, barcode, 1;
            }
        }
        END {
            print "Total processed: " processed " reads" > "/dev/stderr";
            print "Total passed: " passed " reads (" int(passed*2) " Tn5 fragments)" > "/dev/stderr";
        }
    ' > $OUTDIR/fragments_unsorted.tsv

if [ ! -s $OUTDIR/fragments_unsorted.tsv ]; then
    echo "ERROR: fragments_unsorted.tsv is empty!"
    exit 1
fi

echo "Step 1 complete. Unsorted fragments file size: $(du -h $OUTDIR/fragments_unsorted.tsv | cut -f1)"
echo "First 10 lines:"
head -10 $OUTDIR/fragments_unsorted.tsv

# Step 2: Sort
echo "Step 2: Sorting fragments..."
sort -k1,1 -k2,2n -k4,4 \
    --parallel=$THREADS \
    -T /path/to/scratch/tmp/ \
    $OUTDIR/fragments_unsorted.tsv > $OUTDIR/fragments_sorted.tsv

if [ ! -s $OUTDIR/fragments_sorted.tsv ]; then
    echo "ERROR: fragments_sorted.tsv is empty!"
    exit 1
fi

echo "Step 2 complete. Sorted file size: $(du -h $OUTDIR/fragments_sorted.tsv | cut -f1)"

# Step 3: Compress
echo "Step 3: Compressing..."
bgzip -@ $THREADS -c $OUTDIR/fragments_sorted.tsv > $OUTDIR/fragments.tsv.gz

if [ ! -s $OUTDIR/fragments.tsv.gz ]; then
    echo "ERROR: fragments.tsv.gz is empty!"
    exit 1
fi

echo "Step 3 complete. Compressed file size: $(du -h $OUTDIR/fragments.tsv.gz | cut -f1)"

# Clean up intermediate files
echo "Cleaning up intermediate files..."
rm -f $OUTDIR/fragments_unsorted.tsv $OUTDIR/fragments_sorted.tsv

# Step 4: Index
echo "Step 4: Creating index..."
tabix -p bed $OUTDIR/fragments.tsv.gz

echo "Done at $(date)"
echo "Final output:"
echo "  File: $OUTDIR/fragments.tsv.gz"
echo "  Size: $(du -h $OUTDIR/fragments.tsv.gz | cut -f1)"
echo "  Lines: $(zcat $OUTDIR/fragments.tsv.gz | wc -l)"
echo ""
echo "Preview (first 10 lines):"
zcat $OUTDIR/fragments.tsv.gz | head -10
