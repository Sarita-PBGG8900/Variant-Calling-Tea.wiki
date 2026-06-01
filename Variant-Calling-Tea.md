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
## Step 9 to 19
```
GATKDIR=/scratch/sp66927/raw_data/11_GATK
BAMDIR=${GATKDIR}/1_Diploid_BAM
REF=${GATKDIR}/2_TGY_Reference/tea_TGY_reference.fasta

RGDIR=${GATKDIR}/3_read_groups
DUPDIR=${GATKDIR}/4_mark_duplicates
METRICSDIR=${GATKDIR}/5_metrics
VCFDIR=${GATKDIR}/6_initial_vcf
FILTERDIR=${GATKDIR}/7_filtered_snps
BQSRDIR=${GATKDIR}/8_bqsr
FINALDIR=${GATKDIR}/9_final_gvcf

mkdir -p $RGDIR $DUPDIR $METRICSDIR $VCFDIR $FILTERDIR $BQSRDIR $FINALDIR
# Load modules 
ml picard/3.3.0-Java-17
ml SAMtools/1.21-GCC-13.3.0 
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17 
# LOOP THROUGH ALL 79 BAM FILES
for BAM in ${BAMDIR}/*_sorted.bam; do

    BASENAME=$(basename "$BAM")
    SAMPLE=${BASENAME%_sorted.bam}

    echo "===================================="
    echo "Processing sample: $SAMPLE"
    echo "Start Time: $(date)"
    echo "===================================="
# 1. ADD READ GROUPS
java -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups \
        I=$BAM \
        O=${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        RGID=$SAMPLE \
        RGLB=$SAMPLE \
        RGPL=ILLUMINA \
        RGPU=${SAMPLE}.unit1 \
        RGSM=$SAMPLE

    samtools index ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam

# 2. MARK DUPLICATES
gatk MarkDuplicatesSpark \
        -I ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        -M ${DUPDIR}/Final_${SAMPLE}_metrics_dup.txt \
        -O ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

    samtools index ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

# 3. ALIGNMENT METRICS
java -jar $EBROOTPICARD/picard.jar CollectAlignmentSummaryMetrics \
        R=$REF \
        INPUT=${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        OUTPUT=${METRICSDIR}/Final_${SAMPLE}_Alignment_metrics.txt

# 4. INITIAL VARIANT CALLING
gatk HaplotypeCaller \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        -O ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf

# 5. EXTRACT SNPs and Indels
gatk SelectVariants \
        -R $REF \
        -V ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf \
        -select-type SNP \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf

gatk SelectVariants \
        -R $REF \
        -V ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf \
        -select-type INDEL \
        -O ${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf

# 6. FILTER SNPs and Indels
gatk VariantFiltration \
        -R $REF \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
        --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
        --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

gatk VariantFiltration \
        -R $REF \
        -V ${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf \
        --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
        --filter-name "FS_filter"  --filter-expression "FS > 200.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 10.0"


# 7. KEEP PASS SNPs ONLY
gatk SelectVariants \
        -R $REF \
        --exclude-filtered \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf

gatk SelectVariants \
        -R $REF \
        --exclude-filtered \
        -V ${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf

# 8. BASE RECALIBRATION TABLE

gatk BaseRecalibrator \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf \
        -O ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table

# 9. APPLY BQSR
gatk ApplyBQSR \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --bqsr-recal-file ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table \
        -O ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam
samtools index ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

# 10. FINAL GVCF VARIANT CALLING
   gatk HaplotypeCaller \
        -R $REF \
        -I ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam \
        -O ${FINALDIR}/Final_${SAMPLE}_BR_Variant_raw.g.vcf \
        -ERC GVCF

    echo "Completed sample: $SAMPLE"
    echo "End Time: $(date)"
    echo ""

done

echo "===================================="
echo "ALL 79 SAMPLES COMPLETED SUCCESSFULLY"
echo "===================================="
```
# Actual code run 
```
#!/bin/bash
#SBATCH --job-name=step9to19
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=72:00:00
#SBATCH --output=/scratch/sp66927/raw_data/11_GATK/step9to19.%j.out
#SBATCH --error=/scratch/sp66927/raw_data/11_GATK/step9to19.%j.err

GATKDIR=/scratch/sp66927/raw_data/11_GATK
BAMDIR=${GATKDIR}/1_Diploid_BAM
REF=${GATKDIR}/2_TGY_Reference/tea_TGY_reference.fasta

RGDIR=${GATKDIR}/3_read_groups
DUPDIR=${GATKDIR}/4_mark_duplicates
METRICSDIR=${GATKDIR}/5_metrics
VCFDIR=${GATKDIR}/6_initial_vcf
FILTERDIR=${GATKDIR}/7_filtered_snps
BQSRDIR=${GATKDIR}/8_bqsr
FINALDIR=${GATKDIR}/9_final_gvcf

mkdir -p $RGDIR $DUPDIR $METRICSDIR $VCFDIR $FILTERDIR $BQSRDIR $FINALDIR

# Load modules
ml picard/3.3.0-Java-17
ml SAMtools/1.21-GCC-13.3.0
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

# LOOP THROUGH ALL 79 BAM FILES
for BAM in ${BAMDIR}/*_sorted.bam; do

    BASENAME=$(basename "$BAM")
    SAMPLE=${BASENAME%_sorted.bam}

    echo "===================================="
    echo "Processing sample: $SAMPLE"
    echo "Start Time: $(date)"
    echo "===================================="

    # 1. ADD READ GROUPS
    java -Xmx40g -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups \
        I=$BAM \
        O=${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        RGID=$SAMPLE \
        RGLB=$SAMPLE \
        RGPL=ILLUMINA \
        RGPU=${SAMPLE}.unit1 \
        RGSM=$SAMPLE

    samtools index ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam

    # 2. MARK DUPLICATES (using MarkDuplicates - more stable on HPC)
    gatk --java-options "-Xmx40g" MarkDuplicates \
        -I ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        -M ${DUPDIR}/Final_${SAMPLE}_metrics_dup.txt \
        -O ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

    samtools index ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

    # 3. ALIGNMENT METRICS
    java -Xmx40g -jar $EBROOTPICARD/picard.jar CollectAlignmentSummaryMetrics \
        R=$REF \
        INPUT=${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        OUTPUT=${METRICSDIR}/Final_${SAMPLE}_Alignment_metrics.txt

    # 4. INITIAL VARIANT CALLING
    gatk --java-options "-Xmx40g" HaplotypeCaller \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        -O ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf

    # 5. EXTRACT SNPs and Indels
    gatk --java-options "-Xmx40g" SelectVariants \
        -R $REF \
        -V ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf \
        -select-type SNP \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf

    gatk --java-options "-Xmx40g" SelectVariants \
        -R $REF \
        -V ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf \
        -select-type INDEL \
        -O ${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf

    # 6. FILTER SNPs and Indels
    gatk --java-options "-Xmx40g" VariantFiltration \
        -R $REF \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
        --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
        --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

    gatk --java-options "-Xmx40g" VariantFiltration \
        -R $REF \
        -V ${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf \
        --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
        --filter-name "FS_filter"  --filter-expression "FS > 200.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 10.0"

    # 7. KEEP PASS SNPs and Indels ONLY
    gatk --java-options "-Xmx40g" SelectVariants \
        -R $REF \
        --exclude-filtered \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf

    gatk --java-options "-Xmx40g" SelectVariants \
        -R $REF \
        --exclude-filtered \
        -V ${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf

    # 8. BASE RECALIBRATION TABLE
    gatk --java-options "-Xmx40g" BaseRecalibrator \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf \
        -O ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table

    # 9. APPLY BQSR
    gatk --java-options "-Xmx40g" ApplyBQSR \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --bqsr-recal-file ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table \
        -O ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    samtools index ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    # 10. FINAL GVCF VARIANT CALLING
    gatk --java-options "-Xmx40g" HaplotypeCaller \
        -R $REF \
        -I ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam \
        -O ${FINALDIR}/Final_${SAMPLE}_BR_Variant_raw.g.vcf \
        -ERC GVCF

    echo "Completed sample: $SAMPLE"
    echo "End Time: $(date)"
    echo ""

done

echo "===================================="
echo "ALL 79 SAMPLES COMPLETED SUCCESSFULLY"
echo "===================================="
```
## Viewing the number of chromosome intervals in the reference genome
```
grep ">" tea_TGY_reference.fasta | head -30
```
## Output (15 Chromosomes, CM029693.1 - CM029707.1, many small scaffolds, unplaced)
```
>CM029693.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 1, whole genome shotgun sequence
>CM029694.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 2, whole genome shotgun sequence
>CM029695.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 3, whole genome shotgun sequence
>CM029696.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 4, whole genome shotgun sequence
>CM029697.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 5, whole genome shotgun sequence
>CM029698.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 6, whole genome shotgun sequence
>CM029699.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 7, whole genome shotgun sequence
>CM029700.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 8, whole genome shotgun sequence
>CM029701.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 9, whole genome shotgun sequence
>CM029702.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 10, whole genome shotgun sequence
>CM029703.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 11, whole genome shotgun sequence
>CM029704.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 12, whole genome shotgun sequence
>CM029705.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 13, whole genome shotgun sequence
>CM029706.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 14, whole genome shotgun sequence
>CM029707.1 Camellia sinensis var. sinensis cultivar Tieguanyin chromosome 15, whole genome shotgun sequence
>JAFLEL010000103.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00000190, whole genome shotgun sequence
>JAFLEL010000087.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00000622, whole genome shotgun sequence
>JAFLEL010000132.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00001762, whole genome shotgun sequence
>JAFLEL010000036.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00002077, whole genome shotgun sequence
>JAFLEL010000070.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00003887, whole genome shotgun sequence
>JAFLEL010000063.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00004102, whole genome shotgun sequence
>JAFLEL010000080.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00004237, whole genome shotgun sequence
>JAFLEL010000027.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00004443, whole genome shotgun sequence
>JAFLEL010000111.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00004451, whole genome shotgun sequence
>JAFLEL010000123.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00004755, whole genome shotgun sequence
>JAFLEL010000092.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00005625, whole genome shotgun sequence
>JAFLEL010000158.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00006902, whole genome shotgun sequence
>JAFLEL010000152.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00007365, whole genome shotgun sequence
>JAFLEL010000047.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00008266, whole genome shotgun sequence
>JAFLEL010000161.1 Camellia sinensis var. sinensis cultivar Tieguanyin tig00009171, whole genome shotgun sequence
```
GATK reads only the first word after >, which is CM029693.1 — so your intervals. The list must match that exactly.
```
grep ">" /scratch/sp66927/raw_data/11_GATK/tea_TGY_reference.fasta |     grep "CM0" |     awk '{print $1}' |     sed 's/>//'     > /scratch/sp66927/raw_data/11_GATK/intervals.list
```
# `interval.list` file in the `11_GATK` folder, which looks like the following
```
CM029693.1
CM029694.1
CM029695.1
CM029696.1
CM029697.1
CM029698.1
CM029699.1
CM029700.1
CM029701.1
CM029702.1
CM029703.1
CM029704.1
CM029705.1
CM029706.1
CM029707.1
```

## Merge vcf `merge.vcf` (Step 20, Joint Genotyping and Genotype GVCfs)
```
!/bin/bash
#SBATCH --job-name=GenomicsDBImport
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/sp66927/raw_data/11_GATK/GenomicsDBImport.%j.out
#SBATCH --error=/scratch/sp66927/raw_data/11_GATK/GenomicsDBImport.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/raw_data/11_GATK
REF=${GATKDIR}/tea_TGY_reference.fasta
SAMPLEMAP=${GATKDIR}/sample_map.txt
DBDIR=${GATKDIR}/10_genomicsdb
OUTDIR=${GATKDIR}/11_joint_vcf

mkdir -p $DBDIR $OUTDIR

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

rm -rf ${DBDIR}/my_database

gatk GenomicsDBImport \
    --sample-name-map $SAMPLEMAP \
    --genomicsdb-workspace-path ${DBDIR}/my_database \
    CM029693.1
    CM029694.1
    CM029695.1
    CM029696.1
    CM029697.1
    CM029698.1
    CM029699.1
    CM029700.1
    CM029701.1
    CM029702.1
    CM029703.1
    CM029704.1
    CM029705.1
    CM029706.1
    CM029707.1
    --reader-threads 4
gatk GenotypeGVCFs \
    -R $REF \
    -V gendb://${DBDIR}/my_database \
    -O ${OUTDIR}/DiploidTea_79_samples_raw.vcf

echo "Joint genotyping completed."
echo "Output: ${OUTDIR}/DiploidTea_79_samples_raw.vcf"
```
## Step 21,22, and 23 (Re-extract SNPs and Indels, refilter SNPs and Indels, filter vcf for missing data and minor allele frequency)

```
#!/bin/bash
#SBATCH --job-name=Final_SNP_Filtering
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/sp66927/raw_data/11_GATK/Final_SNP_Filtering.%j.out
#SBATCH --error=/scratch/sp66927/raw_data/11_GATK/Final_SNP_Filtering.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/raw_data/11_GATK
REF=${GATKDIR}/tea_TGY_reference.fasta
JOINTDIR=${GATKDIR}/11_joint_vcf
FINALDIR=${GATKDIR}/12_Final_Filtered_SNPs

mkdir -p $FINALDIR

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17
ml BCFtools/1.21-GCC-13.3.0

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/DiploidTea_79_samples_raw.vcf" \
    -select-type SNP \
    -O "$FINALDIR/DiploidTea_79_samples_final_SNP.vcf.gz"

gatk VariantFiltration \
    -R "$REF" \
    -V "$FINALDIR/DiploidTea_79_samples_final_SNP.vcf.gz" \
    -O "$FINALDIR/DiploidTea_79_samples_final_SNP_filtered.vcf.gz" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

gatk SelectVariants \
    --exclude-filtered \
    -V "$FINALDIR/DiploidTea_79_samples_final_SNP_filtered.vcf.gz" \
    -O "$FINALDIR/DiploidTea_79_samples_final_SNP_PASS.vcf.gz"

bcftools view \
    -i 'F_MISSING<=0.5 && MAF>=0.05' \
    "$FINALDIR/DiploidTea_79_samples_final_SNP_PASS.vcf.gz" \
    -Oz \
    -o "$FINALDIR/DiploidTea_79_samples_MAF05_Missing50_Filtered.vcf.gz"
bcftools index "$FINALDIR/DiploidTea_79_samples_MAF05_Missing50_Filtered.vcf.gz"

# For indel

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/DiploidTea_79_samples_raw.vcf" \
    -select-type INDEL \
    -O "$FINALDIR/All_samples_final_INDEL.vcf.gz"

gatk VariantFiltration \
    -R "$REF" \
    -V "$FINALDIR/All_samples_final_INDEL.vcf.gz" \
    -O "$FINALDIR/All_samples_final_INDEL_filtered.vcf.gz" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 200.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 10.0"

gatk SelectVariants \
    --exclude-filtered \
    -V "$FINALDIR/All_samples_final_INDEL_filtered.vcf.gz" \
    -O "$FINALDIR/All_samples_final_INDEL_PASS.vcf.gz"

echo "===== PIPELINE FINISHED SUCCESSFULLY: $(date) ====="
```

```
ls /scratch/sp66927/raw_data/11_GATK/7_filtered_snps/ | grep -c "\.vcf.idx$" 
```
