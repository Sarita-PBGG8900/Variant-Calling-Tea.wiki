# Demultiplexing ( sabre.sh)
```
#!/bin/bash
#SBATCH --job-name=sabre_d         # Job name
#SBATCH --partition=batch             # Partition (queue) name
#SBATCH --ntasks=1                    # Run on a single CPU
#SBATCH --mem=64gb                     # Job memory request
#SBATCH --time=02:00:00               # Time limit hrs:min:sec
#SBATCH --output=/scratch/sp66927/raw_data/results/sabre_demultiplex.%j.out    # Standard output log
#SBATCH --error=/scratch/sp66927/raw_data/results/sabre_demultiplex.%j.err     # Standard error log

#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, AL>
#SBATCH --mail-user=sp66927@uga.edu  # Where to send mail (change username@uga.>

ml Sabre/2013-09-28-GCC-13.3.0
sabre pe -f LavUGATea_S25_L002_R1_001.fastq.gz -r LavUGATea_S25_L002_R2_001.fastq.gz -b GBS_new_barcodes.NsiI-MspI-289-384.txt \
-u unknown_barcode1.fastq.gz -w unknown_barcode2.fastq.gz
```
# Trimming and fastqc (fastp) (timmed_fastp_part2.sh)
```
#!/bin/bash
#SBATCH --job-name=fastp_fastqc_part2
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=fastp_fastqc_p2.%j.out
#SBATCH --error=fastp_fastqc_p2.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu

# Load modules
ml fastp/0.23.4-GCC-13.2.0
ml FastQC/0.12.1-Java-11

# Define directories
INPUTDIR=/scratch/sp66927/raw_data/3_Cutadapt
TRIMDIR=/scratch/sp66927/raw_data/9_Fastq_Fastp_Trimmed_Part2
FASTQCDIR=/scratch/sp66927/raw_data/10_Fastqc_Fastp_Trimmed_Part2

# Create output directories
mkdir -p "$TRIMDIR"
mkdir -p "$FASTQCDIR"

echo "Job started at: $(date)"

# Loop through all paired-end reads
for R1 in "$INPUTDIR"/*_file1.fastq; do
    SAMPLE=$(basename "$R1" _file1.fastq)
    R2="$INPUTDIR/${SAMPLE}_file2.fastq"

    # Check that mate file exists
    if [ ! -f "$R2" ]; then
        echo "Mate file missing for $R1"
        continue
    fi

    echo "Processing sample: $SAMPLE"

    # Output files
    OUT1="$TRIMDIR/${SAMPLE}_file1.trimmed.fastq"
    OUT2="$TRIMDIR/${SAMPLE}_file2.trimmed.fastq"
    HTML="$TRIMDIR/${SAMPLE}.fastp.html"
    JSON="$TRIMDIR/${SAMPLE}.fastp.json"

    # Run fastp
    fastp \
        -i "$R1" \
        -I "$R2" \
        -o "$OUT1" \
        -O "$OUT2" \
        --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
        --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
        --detect_adapter_for_pe \
        --trim_front1 30 \
        --trim_front2 30 \
        --trim_tail1 30 \
        --trim_tail2 30 \
        --low_complexity_filter \
        --complexity_threshold 30 \
        --cut_mean_quality 20 \
        --length_required 30 \
        --correction \
        --thread 8 \
        --html "$HTML" \
        --json "$JSON"

    # Run FastQC on trimmed files
    fastqc -o "$FASTQCDIR" "$OUT1" "$OUT2"

done

echo "Job finished at: $(date)"
```
# Reference genome download and index
```
#!/bin/bash
#SBATCH --job-name=bwa_index         # Job name
#SBATCH --partition=batch             # Partition (queue) name
#SBATCH --ntasks=1                    # Run on a single CPU
#SBATCH --mem=64gb                     # Job memory request
#SBATCH --time=02:00:00               # Time limit hrs:min:sec
#SBATCH --output=bwa_index.%j.out    # Standard output log
#SBATCH --error=bwa_index.%j.err     # Standard error log
#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, AL>
#SBATCH --mail-user=sp66927@uga.edu  # Where to send mail (change username@uga.>

ml BWA/0.7.18-GCCcore-13.3.0
ml SAMtools/1.19.2-GCC-13.2.0
bwa index tea_TGY_reference.fasta
samtools faidx tea_TGY_reference.fasta
```

# Read alignment (read_alignment.sh)
```
#!/bin/bash
#SBATCH --job-name=BWA_Mapping
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=72:00:00
#SBATCH --output=BWA_Mapping.%j.out
#SBATCH --error=BWA_Mapping.%j.err

set -euo pipefail

ml BWA/0.7.18-GCCcore-13.3.0
ml SAMtools/1.21-GCC-13.3.0

TRIMMED_DIR=/scratch/sp66927/raw_data/9_Fastq_Fastp_Trimmed_Part2/fastq
REF_DIR=/scratch/sp66927/raw_data/5_Mapping/1_TGY
REF=${REF_DIR}/tea_TGY_reference.fasta
OUTPUT_DIR=/scratch/sp66927/raw_data/5_Mapping/alignment_sorted
THREADS=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$OUTPUT_DIR"

if [ ! -f "${REF}.bwt" ]; then
    echo "Indexing reference genome..."
    bwa index "$REF"
fi

echo "Starting BWA Mapping: $(date)"

for R1 in "$TRIMMED_DIR"/*_file1.trimmed.fastq; do

    [ -e "$R1" ] || { echo "No R1 files found."; exit 1; }

    R2="${R1/_file1.trimmed.fastq/_file2.trimmed.fastq}"
    SAMPLE=$(basename "$R1" _file1.trimmed.fastq)

    if [ ! -f "$R2" ]; then
        echo "WARNING: R2 not found for $SAMPLE, skipping..."
        continue
    fi

    echo "Processing: $SAMPLE"

    bwa mem \
        -t "$THREADS" \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:${SAMPLE}\tPU:${SAMPLE}.unit1" \
        "$REF" "$R1" "$R2" \
        | samtools view -b - \
        | samtools sort -@ "$THREADS" \
            -o "$OUTPUT_DIR/${SAMPLE}_sorted.bam" -

    samtools index "$OUTPUT_DIR/${SAMPLE}_sorted.bam"

    samtools flagstat "$OUTPUT_DIR/${SAMPLE}_sorted.bam" \
        > "$OUTPUT_DIR/${SAMPLE}_sorted.stats"

    echo "Done: $SAMPLE at $(date)"
done

echo "All samples mapped: $(date)"

echo "MAPPING SUMMARY"
for STATS in "$OUTPUT_DIR"/*.stats; do
    SAMPLE=$(basename "$STATS" _sorted.stats)
    RATE=$(grep "mapped (" "$STATS" | head -n 1 | awk '{print $5}' | tr -d '(')
    echo "$SAMPLE: $RATE mapped"
done

```

