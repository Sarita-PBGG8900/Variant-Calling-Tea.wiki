## Demultiplexing (`sabre.sh`) `/scratch/sp66927/raw_data`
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
## Trimming and fastqc (`fastp`) (`timmed_fastp_part2.sh`)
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


## Reference genome download `GWHGGGN00000000.1.genome.fasta.gz` and index in `/scratch/sp66927/raw_data/5_Mapping/5_JGY_Hap_A_B` and the nano `jgy_hapA_index.sh`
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
bwa index GWHGGGN00000000.1.genome.fasta.gz
```
## All the required directories
```
/scratch/sp66927/raw_data/5_Mapping/6_align_jgy/1_diploid_jgy
/scratch/sp66927/raw_data/5_Mapping/6_align_jgy/2_tetraploid_jgy
/scratch/sp66927/raw_data/5_Mapping/6_align_jgy/3_mapping_stats
```
## Read alignment with `GWHGGGN00000000.1.genome.fasta` `jgy_read_align.sh` in directory `/scratch/sp66927/raw_data`
```
#!/bin/bash
#SBATCH --job-name=BWA_Mapping_JGY
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=72:00:00
#SBATCH --output=BWA_Mapping_JGY.%j.out
#SBATCH --error=BWA_Mapping_JGY.%j.err
set -euo pipefail

ml BWA/0.7.18-GCCcore-13.3.0
ml SAMtools/1.21-GCC-13.3.0

# Paths
TRIMMED_DIR=/scratch/sp66927/raw_data/9_Fastq_Fastp_Trimmed_Part2/fastq
REF=/scratch/sp66927/raw_data/5_Mapping/5_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
OUTPUT_DIR=/scratch/sp66927/raw_data/5_Mapping/6_align_jgy
THREADS=${SLURM_CPUS_PER_TASK:-4}

mkdir -p "$OUTPUT_DIR"

# Index reference if not already indexed
if [ ! -f "${REF}.bwt" ]; then
    echo "Indexing reference genome: $(date)"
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

    echo "Processing: $SAMPLE at $(date)"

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

# Summary
echo "================================"
echo "MAPPING SUMMARY"
echo "================================"
for STATS in "$OUTPUT_DIR"/*.stats; do
    SAMPLE=$(basename "$STATS" _sorted.stats)
    RATE=$(grep "mapped (" "$STATS" | head -n 1 | awk '{print $5}' | tr -d '(')
    echo "$SAMPLE: $RATE mapped"
done
```

## Step 1 to 3 ( Add read groups to mark duplicates and alignment matrices) for 79 samples `/scratch/sp66927/tea_vcf` `step1to3.sh`
```
#!/bin/bash
#SBATCH --job-name=step1to3
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/sp66927/tea_vcf/1_GATK/logs/step1to3_%j.out
#SBATCH --error=/scratch/sp66927/tea_vcf/1_GATK/logs/step1to3_%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tea_vcf/1_GATK
BAMDIR=${GATKDIR}/1_diploid_bam_jgy
REF=${GATKDIR}/2_jgy_hapA_ref/GWHGGGN00000000.1.genome.fasta

RGDIR=${GATKDIR}/3_read_groups
DUPDIR=${GATKDIR}/4_mark_duplicates
METRICSDIR=${GATKDIR}/5_metrics
LOGDIR=${GATKDIR}/logs

mkdir -p $RGDIR $DUPDIR $METRICSDIR $LOGDIR

# Load modules
ml picard/3.3.0-Java-17
ml SAMtools/1.21-GCC-13.3.0
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

# PREPARE REFERENCE (ONLY ONCE)
############################################
if [ ! -f "${REF}.fai" ]; then
    samtools faidx $REF
fi
DICT=${REF%.fasta}.dict
if [ ! -f "$DICT" ]; then
    gatk CreateSequenceDictionary -R $REF
fi

# LOOP THROUGH ALL 79 BAM FILES
for BAM in ${BAMDIR}/*_sorted.bam; do

    BASENAME=$(basename "$BAM")
    SAMPLE=${BASENAME%_sorted.bam}

    echo "===================================="
    echo "Processing sample: $SAMPLE"
    echo "Start Time: $(date)"
    echo "===================================="

    # 1. ADD READ GROUPS
    java -Xmx28g -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups \
        I=$BAM \
        O=${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        RGID=$SAMPLE \
RGLB=$SAMPLE \
        RGPL=ILLUMINA \
        RGPU=${SAMPLE}.unit1 \
        RGSM=$SAMPLE

    samtools index ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam

    # 2. MARK DUPLICATES
    gatk --java-options "-Xmx28g" MarkDuplicates \
        -I ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        -M ${DUPDIR}/Final_${SAMPLE}_metrics_dup.txt \
        -O ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

    samtools index ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

    # 3. ALIGNMENT METRICS
    java -Xmx28g -jar $EBROOTPICARD/picard.jar CollectAlignmentSummaryMetrics \
        R=$REF \
        INPUT=${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        OUTPUT=${METRICSDIR}/Final_${SAMPLE}_Alignment_metrics.txt

    echo "Completed sample: $SAMPLE"
    echo "End Time: $(date)"
    echo ""

done

echo "===================================="
echo "ALL 79 SAMPLES COMPLETED SUCCESSFULLY"
echo "===================================="
```
# Step 4 to 10 till producing gvcf files 
```
#!/bin/bash
#SBATCH --job-name=step4to10
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=6-00:00:00
#SBATCH --output=/scratch/sp66927/tea_vcf/1_GATK/step4to10_%j.out
#SBATCH --error=/scratch/sp66927/tea_vcf/1_GATK/step4to10_%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tea_vcf/1_GATK
BAMDIR=${GATKDIR}/1_diploid_bam_jgy
REF=${GATKDIR}/2_jgy_hapA_ref/GWHGGGN00000000.1.genome.fasta

DUPDIR=${GATKDIR}/4_mark_duplicates
VCFDIR=${GATKDIR}/6_initial_vcf
FILTERDIR=${GATKDIR}/7_filtered_snps
BQSRDIR=${GATKDIR}/8_bqsr
FINALDIR=${GATKDIR}/9_final_gvcf

mkdir -p $VCFDIR $FILTERDIR $BQSRDIR $FINALDIR

# Load modules
ml picard/3.3.0-Java-17
ml SAMtools/1.21-GCC-13.3.0
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

# PREPARE REFERENCE (ONLY ONCE)
if [ ! -f "${REF}.fai" ]; then
    samtools faidx $REF
fi
DICT=${REF%.fasta}.dict
if [ ! -f "$DICT" ]; then
    gatk CreateSequenceDictionary -R $REF
fi

# LOOP THROUGH ALL 79 BAM FILES
for BAM in ${DUPDIR}/Final_*_sorted_dup_reads.bam; do

    BASENAME=$(basename "$BAM")
    SAMPLE=${BASENAME#Final_}
    SAMPLE=${SAMPLE%_sorted_dup_reads.bam}

    echo "===================================="
    echo "Processing sample: $SAMPLE"
    echo "Start Time: $(date)"
    echo "===================================="

    # 4. INITIAL VARIANT CALLING
    gatk --java-options "-Xmx56g" HaplotypeCaller \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        -O ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf

# 5. EXTRACT SNPs and Indels
    gatk --java-options "-Xmx56g" SelectVariants \
        -R $REF \
        -V ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf \
        -select-type SNP \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf

    gatk --java-options "-Xmx56g" SelectVariants \
        -R $REF \
        -V ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf \
        -select-type INDEL \
        -O ${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf

    # 6. FILTER SNPs and Indels
    gatk --java-options "-Xmx56g" VariantFiltration \
        -R $REF \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
        --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
        --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

    gatk --java-options "-Xmx56g" VariantFiltration \
        -R $REF \
        -V ${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf \
        --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
        --filter-name "FS_filter"  --filter-expression "FS > 200.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 10.0"

    # 7. KEEP PASS SNPs and Indels ONLY
    gatk --java-options "-Xmx56g" SelectVariants \
        -R $REF \
        --exclude-filtered \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf

    gatk --java-options "-Xmx56g" SelectVariants \
        -R $REF \
        --exclude-filtered \
        -V ${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf

    # 8. BASE RECALIBRATION TABLE
    gatk --java-options "-Xmx56g" BaseRecalibrator \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf \
        -O ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table

    # 9. APPLY BQSR
    gatk --java-options "-Xmx56g" ApplyBQSR \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --bqsr-recal-file ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table \
        -O ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    samtools index ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    # 10. FINAL GVCF VARIANT CALLING
    gatk --java-options "-Xmx56g" HaplotypeCaller \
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
## I have produced remaining gvcf files in next folder and merge all together

## Joint Genotyping of all 96 samples `/scratch/sp66927/tea_vcf/1_GATK` `96_joint_vcf.sh`
```
#!/bin/bash
#SBATCH --job-name=GenomicsDBImportAll
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=4-00:00:00
#SBATCH --output=/scratch/sp66927/tea_vcf/1_GATK/GenomicsDBImportAll.%j.out
#SBATCH --error=/scratch/sp66927/tea_vcf/1_GATK/GenomicsDBImportAll.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tea_vcf/1_GATK
REF=${GATKDIR}/2_jgy_hapA_ref/GWHGGGN00000000.1.genome.fasta
SAMPLEMAP=${GATKDIR}/sample_map.fixed.txt
DBDIR=${GATKDIR}/13_genomicsdb
OUTDIR=${GATKDIR}/14_joint_vcf
INTERVALS=${GATKDIR}/jgy_hapA_intervals.list

mkdir -p $DBDIR $OUTDIR

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

# Make sure reference has a sequence dictionary (required by GenotypeGVCFs)
DICT=${REF%.fasta}.dict
if [ ! -f "$DICT" ]; then
    gatk CreateSequenceDictionary -R $REF
fi

rm -rf ${DBDIR}/my_database

gatk GenomicsDBImport \
    --sample-name-map $SAMPLEMAP \
    --genomicsdb-workspace-path ${DBDIR}/my_database \
    -L $INTERVALS \
    --reader-threads 4

gatk GenotypeGVCFs \
    -R $REF \
    -V gendb://${DBDIR}/my_database \
    -O ${OUTDIR}/Tea_96_samples_raw.vcf

echo "Joint genotyping completed."
echo "Output: ${OUTDIR}/Tea_96_samples_raw.vcf"
```

## `jgy_hapA_intervals.list` in `/scratch/sp66927/tea_vcf/1_GATK`
```
GWHGGGN00000001.1
GWHGGGN00000002.1
GWHGGGN00000003.1
GWHGGGN00000004.1
GWHGGGN00000005.1
GWHGGGN00000006.1
GWHGGGN00000007.1
GWHGGGN00000008.1
GWHGGGN00000009.1
GWHGGGN00000010.1
GWHGGGN00000011.1
GWHGGGN00000012.1
GWHGGGN00000013.1
GWHGGGN00000014.1
GWHGGGN00000015.1

```

## `sample_map.fixed.txt` in `/scratch/sp66927/tea_vcf/1_GATK`
```
A02_JasonOlong  /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A02_JasonOlong_BR_Variant_raw.g.vcf.gz
A04_SochiSA     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A04_SochiSA_BR_Variant_raw.g.vcf.gz
A05_BC01TF      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A05_BC01TF_BR_Variant_raw.g.vcf.gz
A06_India11     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A06_India11_BR_Variant_raw.g.vcf.gz
A07_MSUBeau     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A07_MSUBeau_BR_Variant_raw.g.vcf.gz
A09_VMM /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A09_VMM_BR_Variant_raw.g.vcf.gz
A10_Vmed01      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A10_Vmed01_BR_Variant_raw.g.vcf.gz
A11_Vmed08      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A11_Vmed08_BR_Variant_raw.g.vcf.gz
A12_UGA52MP     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A12_UGA52MP_BR_Variant_raw.g.vcf.gz
B02_TGMTCSL     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B02_TGMTCSL_BR_Variant_raw.g.vcf.gz
B03_Korean01    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B03_KoreanTF1_BR_Variant_raw.g.vcf.gz
B04_SochiN      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B04_SochiN_BR_Variant_raw.g.vcf.gz
B05_BC02Purple  /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B05_BC02Purple_BR_Variant_raw.g.vcf.gz
B06_India1202   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B06_India1202_BR_Variant_raw.g.vcf.gz
B07_MSClone1    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B07_MSClone1_BR_Variant_raw.g.vcf.gz
B08_Rog1        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B08_Rog1_BR_Variant_raw.g.vcf.gz
B09_VM02        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B09_VM02_BR_Variant_raw.g.vcf.gz
B10_Vmed02      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B10_Vmed02_BR_Variant_raw.g.vcf.gz
B11_SLR02       /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B11_SLR02_BR_Variant_raw.g.vcf.gz
B12_UGA68MP     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B12_UGA68MP_BR_Variant_raw.g.vcf.gz
C02_Rosea       /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C02_Rosea_BR_Variant_raw.g.vcf.gz
C03_Korean02    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C03_KoreanTF2_BR_Variant_raw.g.vcf.gz
C05_LowlandNepal        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C05_LowlandNepal_BR_Variant_raw.g.vcf.gz
C06_India13     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C06_India13_BR_Variant_raw.g.vcf.gz
C07_MSClone2    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C07_MSClone2_BR_Variant_raw.g.vcf.gz
C08_Rog2        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C08_Rog2_BR_Variant_raw.g.vcf.gz
C09_VM03        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C09_VM03_BR_Variant_raw.g.vcf.gz
C10_Vmed03      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C10_Vmed03_BR_Variant_raw.g.vcf.gz
C11_FRS02       /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C11_FRS02_BR_Variant_raw.g.vcf.gz
C12_UGA90EF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C12_UGA90EF_BR_Variant_raw.g.vcf.gz
D02_Rosea02     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D02_Rosea02_BR_Variant_raw.g.vcf.gz
D03_ChiaTsao    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D03_ChiaTsao_BR_Variant_raw.g.vcf.gz
D04_Ilam05      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D04_Ilam05_BR_Variant_raw.g.vcf.gz
D05_India04     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D05_India04_BR_Variant_raw.g.vcf.gz
D07_FRS01       /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D07_FRS01_BR_Variant_raw.g.vcf.gz
D08_Rog3        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D08_Rog3_BR_Variant_raw.g.vcf.gz
D09_VM04        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D09_VM04_BR_Variant_raw.g.vcf.gz
D10_Vmed04      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D10_Vmed04_BR_Variant_raw.g.vcf.gz
D11_FRS04       /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D11_FRS04_BR_Variant_raw.g.vcf.gz
D12_UGA90TF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D12_UGA90TF_BR_Variant_raw.g.vcf.gz
E02_RoseaER     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E02_RoseaER_BR_Variant_raw.g.vcf.gz
E04_Ilam02      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E04_Ilam02_BR_Variant_raw.g.vcf.gz
E05_India05     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E05_India05_BR_Variant_raw.g.vcf.gz
E07_YunnanER    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E07_YunnanER_BR_Variant_raw.g.vcf.gz
E08_Rog5        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E08_Rog5_BR_Variant_raw.g.vcf.gz
E09_VM05        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E09_VM05_BR_Variant_raw.g.vcf.gz
E10_Vmed05      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E10_Vmed05_BR_Variant_raw.g.vcf.gz
E11_UGA19EF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E11_UGA19EF_BR_Variant_raw.g.vcf.gz
E12_Bulldog1    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E12_Bulldog1_BR_Variant_raw.g.vcf.gz
F02_Yutaka      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F02_Yutaka_BR_Variant_raw.g.vcf.gz
F03_CarolinaE   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F03_CarolinaE_BR_Variant_raw.g.vcf.gz
F04_Ilam22      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F04_Ilam22_BR_Variant_raw.g.vcf.gz
F05_India06     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F05_India06_BR_Variant_raw.g.vcf.gz
F07_YunnanSJ    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F07_YunnanSJ_BR_Variant_raw.g.vcf.gz
F08_Rog6        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F08_Rog6_BR_Variant_raw.g.vcf.gz
F09_VM06        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F09_VM06_BR_Variant_raw.g.vcf.gz
F10_Vmed55      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F10_Vmed55_BR_Variant_raw.g.vcf.gz
F11_UGA19TF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F11_UGA19TF_BR_Variant_raw.g.vcf.gz
F12_UGA02EF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F12_UGA02EF_BR_Variant_raw.g.vcf.gz
G01_Hawaii      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G01_Hawaii_BR_Variant_raw.g.vcf.gz
G02_Yabukita    /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G02_Yabukita_BR_Variant_raw.g.vcf.gz
G03_FairhopeS   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G03_FairhopeS_BR_Variant_raw.g.vcf.gz
G04_Ilam03      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G04_Ilam03_BR_Variant_raw.g.vcf.gz
G05_India08     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G05_India08_BR_Variant_raw.g.vcf.gz
G06_MSUS        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G06_MSUS_BR_Variant_raw.g.vcf.gz
G08_UGAbgYL     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G08_UGAbgYL_BR_Variant_raw.g.vcf.gz
G09_VM07        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G09_VM07_BR_Variant_raw.g.vcf.gz
G10_Vmed06      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G10_Vmed06_BR_Variant_raw.g.vcf.gz
G11_UGA46MP     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G11_UGA46MP_BR_Variant_raw.g.vcf.gz
G12_UGA04EF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G12_UGA04EF_BR_Variant_raw.g.vcf.gz
H01_SmallLeaf   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H01_SmallLeaf_BR_Variant_raw.g.vcf.gz
H02_Gangwondo   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H02_Gangwondo_BR_Variant_raw.g.vcf.gz
H03_SuperSochi  /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H03_SuperSochi_BR_Variant_raw.g.vcf.gz
H04_Ilam06      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H04_Ilam06_BR_Variant_raw.g.vcf.gz
H05_India09     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H05_India09_BR_Variant_raw.g.vcf.gz
H06_MSUSL       /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H06_MSUSL_BR_Variant_raw.g.vcf.gz
H08_UGAbgTF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H08_UGAbgTF_BR_Variant_raw.g.vcf.gz
H09_VM08        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H09_VM08_BR_Variant_raw.g.vcf.gz
H10_Vmed07      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H10_Vmed07_BR_Variant_raw.g.vcf.gz
H11_UGA47MP     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H11_UGA47MP_BR_Variant_raw.g.vcf.gz
H12_UGA06EF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H12_UGA06EF_BR_Variant_raw.g.vcf.gz
A01_LL01        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A01_LL01_BR_Variant_raw.g.vcf.gz
E01_TGMTCBL     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E01_TGMTCBL_BR_Variant_raw.g.vcf.gz
E03_BudyLee     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E03_MSUBudyLee_BR_Variant_raw.g.vcf.gz
A03_KoreanTri   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A03_Korean_BR_Variant_raw.g.vcf.gz
G07_AssamBT     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_G07_Assam1_BR_Variant_raw.g.vcf.gz
H07_AssamST     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_H07_AssamSJ_BR_Variant_raw.g.vcf.gz
A08_AssamTF     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_A08_AssamTF_BR_Variant_raw.g.vcf.gz
D06_DaveFave1   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D06_DaveFave1_BR_Variant_raw.g.vcf.gz
E06_DaveFave2   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_E06_DaveFave2_BR_Variant_raw.g.vcf.gz
F06_DaveFave3   /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F06_DaveFave3_BR_Variant_raw.g.vcf.gz
F01_Bigleaf     /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_F01_MSUBL_BR_Variant_raw.g.vcf.gz
C04_IlamTF      /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C04_IlamTF_BR_Variant_raw.g.vcf.gz
B01_LL02        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_B01_LL02_BR_Variant_raw.g.vcf.gz
C01_LL03        /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_C01_LL03_BR_Variant_raw.g.vcf.gz
D01_Tetraploid  /scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf/Final_D01_Tetraploid_BR_Variant_raw.g.vcf.gz

```
## Final filter (all diploid 96 samples) `final_filter_hard_filter.sh`

```
/scratch/sp66927/tea_vcf/1_GATK
```

```
#!/bin/bash
#SBATCH --job-name=Final_SNP_Filtering_all
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=72:00:00
#SBATCH --output=/scratch/sp66927/tea_vcf/1_GATK/Final_SNP_Filtering_all.%j.out
#SBATCH --error=/scratch/sp66927/tea_vcf/1_GATK/Final_SNP_Filtering_all.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tea_vcf/1_GATK
REF=/scratch/sp66927/tea_vcf/1_GATK/2_jgy_hapA_ref/GWHGGGN00000000.1.genome.fasta
JOINTDIR=/scratch/sp66927/tea_vcf/1_GATK/14_joint_vcf
FINALDIR=${GATKDIR}/15_Final_Filtered_SNPs

mkdir -p "$FINALDIR"

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17
ml BCFtools/1.23.1-GCC-13.3.0

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/Tea_96_samples_raw.vcf" \
    -select-type SNP \
    -O "$FINALDIR/Tea_96_samples_final_SNP.vcf.gz"

gatk VariantFiltration \
    -R "$REF" \
    -V "$FINALDIR/Tea_96_samples_final_SNP.vcf.gz" \
    -O "$FINALDIR/Tea_96_samples_final_SNP_filtered.vcf.gz" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

gatk SelectVariants \
    -R "$REF" \
    -V "$FINALDIR/Tea_96_samples_final_SNP_filtered.vcf.gz" \
    --exclude-filtered \
    -O "$FINALDIR/Tea_96_samples_final_SNP_PASS.vcf.gz"

bcftools view \
    -i 'F_MISSING<=0.3 && MAF>=0.05' \
    "$FINALDIR/Tea_96_samples_final_SNP_PASS.vcf.gz" \
    -Oz \
    -o "$FINALDIR/Tea_96_samples_MAF05_Missing30_Filtered.vcf.gz"
bcftools index "$FINALDIR/Tea_96_samples_MAF05_Missing30_Filtered.vcf.gz"

echo "===== PIPELINE FINISHED SUCCESSFULLY: $(date) ====="
```

## Hard filter `/scratch/sp66927/10_post_analysis/2_hard_filter` and `hardfilter_1.sh` 
```
#!/bin/bash
#SBATCH --job-name=vcf_filter
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=/scratch/sp66927/10_post_analysis/1_all_vcfs/vcf_filter/%x.%j.out
#SBATCH --error=/scratch/sp66927/10_post_analysis/1_all_vcfs/vcf_filter/%x.%j.err
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --mail-type=END,FAIL

ml BCFtools/1.23.1-GCC-13.3.0

cd /scratch/sp66927/10_post_analysis/1_all_vcfs

bcftools view \
  -i 'F_MISSING<=0.2 && MAF>=0.05 && MAC>=3' \
  Tea_96_samples_final_SNP.vcf.gz \
  -O z -o Tea_96_samples_MAC3_miss20_MAF05.vcf.gz

bcftools index -t Tea_96_samples_MAC3_miss20_MAF05.vcf.gz
```
## Post-analysis
```
bcftools index -s Tea_96_samples_MAC3_miss20_MAF05.vcf.gz \
  | awk '{len+=$2; snp+=$3; printf "%s\t%.1f Mb\t%d SNPs\t%.1f SNP/Mb\n", $1, $2/1e6, $3, $3/($2/1e6)}
         END{printf "\nTOTAL\t%.2f Gb\t%d SNPs\t%.1f SNP/Mb\n", len/1e9, snp, snp/(len/1e6)}'
```
```
GWHGGGN00000001.1	249.3 Mb	7820 SNPs	31.4 SNP/Mb
GWHGGGN00000002.1	215.2 Mb	6553 SNPs	30.4 SNP/Mb
GWHGGGN00000003.1	215.5 Mb	5750 SNPs	26.7 SNP/Mb
GWHGGGN00000004.1	224.2 Mb	6943 SNPs	31.0 SNP/Mb
GWHGGGN00000005.1	197.6 Mb	6257 SNPs	31.7 SNP/Mb
GWHGGGN00000006.1	204.8 Mb	5905 SNPs	28.8 SNP/Mb
GWHGGGN00000007.1	272.8 Mb	5600 SNPs	20.5 SNP/Mb
GWHGGGN00000008.1	197.4 Mb	5871 SNPs	29.7 SNP/Mb
GWHGGGN00000009.1	188.9 Mb	4808 SNPs	25.4 SNP/Mb
GWHGGGN00000010.1	172.9 Mb	4903 SNPs	28.4 SNP/Mb
GWHGGGN00000011.1	143.9 Mb	3925 SNPs	27.3 SNP/Mb
GWHGGGN00000012.1	160.4 Mb	5036 SNPs	31.4 SNP/Mb
GWHGGGN00000013.1	156.8 Mb	3808 SNPs	24.3 SNP/Mb
GWHGGGN00000014.1	171.1 Mb	4094 SNPs	23.9 SNP/Mb
GWHGGGN00000015.1	137.0 Mb	4207 SNPs	30.7 SNP/Mb

TOTAL	2.91 Gb	81480 SNPs	28.0 SNP/Mb
```

Variant calling initially identified **2,811,756 raw SNPs** across the 96 accessions. Following GATK hard filtering, **1,862,160 SNPs** passed the quality-filtering criteria. Subsequent filtering based on **minor allele frequency (MAF ≥ 0.05), minor allele count (MAC ≥ 3), and missingness ≤ 20%** reduced the dataset to **81,480 SNPs** distributed across 15 chromosomes spanning approximately **2.91 Gb**. These SNPs had a mean density of **28.0 SNPs/Mb**, ranging from **20.5 to 31.7 SNPs/Mb** among chromosomes. 
After removing multiallelic variants, **75,966 high-quality biallelic SNPs** were retained for downstream analyses. The final dataset had a **mean sequencing depth of 3.46×** and a **transition/transversion (Ts/Tv) ratio of 2.67**.

**Important**: my final files were `Tea_96_biallelic.vcf.gz`, `Tea_96_samples_MAC3_miss20_MAF05.vcf.gz` and `Tea_96_samples_MAF05_Missing30_Filtered.vcf.gz` in following folder.
```
/scratch/sp66927/10_post_analysis/1_all_vcfs
```
## Stats of final vcf files 

```
/scratch/sp66927/stat
Tea_96_biallelic.vcf.gz | grep -E "^TSTV|^SN"
```
```
no of sample = 96, total SNPs 75966, total biallelic 57890
Final SNPs: 75,966
Multiallelic sites: 0
Transitions: 57,890
Transversions: 18,076
Ts/Tv = 3.20
```
```
bcftools query -f '%REF\t%ALT\n' Tea_96_biallelic.vcf.gz | \
awk '
BEGIN{OFS="\t"}
length($1)==1 && length($2)==1 {
  a=$1; b=$2
  key = (a<b) ? a"/"b : b"/"a      # A/G and G/A count together
  c[key]++; n++
}
END{
  ts = c["A/G"] + c["C/T"]
  tv = c["A/C"] + c["A/T"] + c["G/T"] + c["C/G"]
  printf "Total SNPs\t%d\n", n
  printf "Transitions\t%d\t%.2f%%\n", ts, 100*ts/n
  printf "Transversions\t%d\t%.2f%%\n", tv, 100*tv/n
  printf "Ts/Tv ratio\t%.2f\n\n", ts/tv
  split("A/G C/T A/C A/T G/T C/G", k, " ")
  for (i=1; i<=6; i++) printf "%s\t%d\t%.2f%%\n", k[i], c[k[i]], 100*c[k[i]]/n
}'

```
## Output
```
Total SNPs	75966
Transitions	57890	76.21%
Transversions	18076	23.79%
Ts/Tv ratio	3.20

A/G	29001	38.18%
C/T	28889	38.03%
A/C	4737	6.24%
A/T	4823	6.35%
G/T	4862	6.40%
C/G	3654	4.81%
```


## Extra codes for 15 ploidy samples (from mark duplicates to producing final gvcf) `/scratch/sp66927/tri_tetra` name 'vcf_tri_tetra.sh`
```
#!/bin/bash
#SBATCH --job-name=gatk_step4to10
#SBATCH --partition=batch
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --array=1-15
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=5-00:00:00
#SBATCH --output=/scratch/sp66927/tri_tetra/1_GATK/tritetra_%A_%a.out
#SBATCH --error=/scratch/sp66927/tri_tetra/1_GATK/tritetra_%A_%a.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tri_tetra/1_GATK
REF=/scratch/sp66927/tri_tetra/3_reference/2_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
DUPDIR=${GATKDIR}/2_mark_duplicates
VCFDIR=${GATKDIR}/4_initial_vcf
FILTERDIR=${GATKDIR}/5_filtered_snps
BQSRDIR=${GATKDIR}/6_bqsr
FINALDIR=${GATKDIR}/7_final_gvcf

mkdir -p "$VCFDIR" "$FILTERDIR" "$BQSRDIR" "$FINALDIR"

ml SAMtools/1.21-GCC-13.3.0
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

JAVA_OPTS="-Xmx52g"
THREADS=4

# Reference prep (task 1 only; others wait)
DICT=${REF%.fasta}.dict
if [ "${SLURM_ARRAY_TASK_ID}" -eq 1 ]; then
    [ -f "${REF}.fai" ] || samtools faidx "$REF"
    [ -f "$DICT" ]      || gatk CreateSequenceDictionary -R "$REF"
else
    while [ ! -f "${REF}.fai" ] || [ ! -f "$DICT" ]; do sleep 60; done
fi
# Pick this task's sample
mapfile -t BAMS < <(ls "${DUPDIR}"/Final_*_sorted_dup_reads.bam | sort)
BAM=${BAMS[$((SLURM_ARRAY_TASK_ID - 1))]}
BASENAME=$(basename "$BAM")
SAMPLE=${BASENAME#Final_}
SAMPLE=${SAMPLE%_sorted_dup_reads.bam}

echo "Sample: $SAMPLE  Start: $(date)"

[ -f "${BAM}.bai" ] || samtools index -@ ${THREADS} "$BAM"

# 1. Initial variant calling
gatk --java-options "$JAVA_OPTS" HaplotypeCaller \
    -R "$REF" \
    -I "$BAM" \
    -ploidy 2 \
    --native-pair-hmm-threads ${THREADS} \
    -O "${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf"

# 2. Extract SNPs and INDELs
gatk --java-options "$JAVA_OPTS" SelectVariants \
    -R "$REF" \
    -V "${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf" \
    -select-type SNP \
    -O "${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf"

gatk --java-options "$JAVA_OPTS" SelectVariants \
    -R "$REF" \
    -V "${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf" \
    -select-type INDEL \
    -O "${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf"

# 3. Hard filtering
gatk --java-options "$JAVA_OPTS" VariantFiltration \
    -R "$REF" \
    -V "${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf" \
    -O "${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"


gatk --java-options "$JAVA_OPTS" VariantFiltration \
    -R "$REF" \
    -V "${FILTERDIR}/Final_${SAMPLE}_INDEL_raw.vcf" \
    -O "${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 200.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 10.0"

# 4. Keep PASS only
gatk --java-options "$JAVA_OPTS" SelectVariants \
    -R "$REF" \
    --exclude-filtered \
    -V "${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf" \
    -O "${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf"

gatk --java-options "$JAVA_OPTS" SelectVariants \
    -R "$REF" \
    --exclude-filtered \
    -V "${FILTERDIR}/Final_${SAMPLE}_INDEL_filtered.vcf" \
    -O "${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf"

# 5. Base recalibration table
gatk --java-options "$JAVA_OPTS" BaseRecalibrator \
    -R "$REF" \
    -I "$BAM" \
    --known-sites "${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf" \
    --known-sites "${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf" \
    -O "${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table"

# 6. Apply BQSR
gatk --java-options "$JAVA_OPTS" ApplyBQSR \
    -R "$REF" \
    -I "$BAM" \
    --bqsr-recal-file "${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table" \
    -O "${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam"

samtools index -@ ${THREADS} "${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam"

# 7. Final GVCF
gatk --java-options "$JAVA_OPTS" HaplotypeCaller \
    -R "$REF" \
    -I "${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam" \
    -ploidy 2 \
    --native-pair-hmm-threads ${THREADS} \
    -ERC GVCF \
    -O "${FINALDIR}/Final_${SAMPLE}_BR_Variant_raw.g.vcf"

echo "Completed: $SAMPLE  End: $(date)"
```