# Code to rename file name 
```
#!/bin/bash
#SBATCH --job-name=rename_bam
#SBATCH --output=rename_bam_%j.out
#SBATCH --error=rename_bam_%j.err
#SBATCH --time=00:30:00
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1gb

DIR="/scratch/sp66927/raw_data/5_Mapping/alignment_sorted/2_Polyploid"

cd "$DIR"

for file in *.bam *.bam.bai; do
    [ -e "$file" ] || continue
    newname=$(echo "$file" | cut -d'_' -f3-)
    if [ "$file" != "$newname" ]; then
        echo "Renaming: $file -> $newname"
        mv "$file" "$newname"
    fi
done

echo "Done!"
```


# GATK_VARIANT_CALLING
```
#/bin/bash
#SBATCH --job-name=Joint_Genotyping
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64gb
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/sp66927/final_exam_2026/7_GATK/Joint_Genotyping.%j.out
#SBATCH --error=/scratch/sp66927/final_exam_2026/7_GATK/Joint_Genotyping.%j.err

set -euo pipefail

# Directories
GATKDIR=/scratch/sp66927/final_exam_2026/7_GATK
REF=${GATKDIR}/Lst.genome.fasta
GVCFDIR=${GATKDIR}/8_final_gvcf
DBDIR=${GATKDIR}/9_genomicsdb
FINALVCFDIR=${GATKDIR}/10_joint_vcf

mkdir -p $DBDIR $FINALVCFDIR

# Load modules
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17 
ml SAMtools/1.21-GCC-13.3.0 

# Prepare reference if needed
if [ ! -f "${REF}.fai" ]; then
    samtools faidx $REF
fi

DICT=${REF%.fasta}.dict
if [ ! -f "$DICT" ]; then
    gatk CreateSequenceDictionary -R $REF
fi

# Make sample map file for GenomicsDBImport
SAMPLEMAP=${GATKDIR}/sample_map.txt
rm -f $SAMPLEMAP

for GVCF in ${GVCFDIR}/*.g.vcf; do
    SAMPLE=$(basename "$GVCF" _BR_Variant_raw.g.vcf)
    SAMPLE=${SAMPLE#Final_}
    echo -e "${SAMPLE}\t${GVCF}" >> $SAMPLEMAP
done

# Remove old database if it exists
rm -rf ${DBDIR}/sweetgum_database

# Import all GVCFs into GenomicsDB
gatk GenomicsDBImport \
    --sample-name-map $SAMPLEMAP \
    --genomicsdb-workspace-path ${DBDIR}/sweetgum_database \
    --reader-threads 12

# Joint genotype all samples
gatk GenotypeGVCFs \
    -R $REF \
# Joint genotype all samples
gatk GenotypeGVCFs \
    -R $REF \
    -V gendb://${DBDIR}/sweetgum_database \
    -O ${FINALVCFDIR}/Sweetgum_76_samples_raw.vcf

# Extract SNPs
gatk SelectVariants \
    -R $REF \
    -V ${FINALVCFDIR}/Sweetgum_76_samples_raw.vcf \
    -select-type SNP \
    -O ${FINALVCFDIR}/Sweetgum_76_samples_raw_SNP.vcf

# Filter SNPs
gatk VariantFiltration \
    -R $REF \
    -V ${FINALVCFDIR}/Sweetgum_76_samples_raw_SNP.vcf \
    -O ${FINALVCFDIR}/Sweetgum_76_samples_filtered_SNP.vcf \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

# Keep only PASS SNPs
gatk SelectVariants \
    -R $REF \
    --exclude-filtered \
    -V ${FINALVCFDIR}/Sweetgum_76_samples_filtered_SNP.vcf \
    -O ${FINALVCFDIR}/Sweetgum_76_samples_PASS_SNP.vcf

echo "Joint genotyping completed successfully."
echo "Final PASS SNP file:"
echo "${FINALVCFDIR}/Sweetgum_76_samples_PASS_SNP.vcf"
```
# Merge VCF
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
#SBATCH --output=/scratch/sp66927/final_exam_2026/7_GATK/GenomicsDBImport.%j.out
#SBATCH --error=/scratch/sp66927/final_exam_2026/7_GATK/GenomicsDBImport.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/final_exam_2026/7_GATK
REF=${GATKDIR}/Lst.genome.fasta
SAMPLEMAP=${GATKDIR}/Sample_map.txt
DBDIR=${GATKDIR}/9_genomicsdb
OUTDIR=${GATKDIR}/10_joint_vcf

mkdir -p $DBDIR $OUTDIR

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

rm -rf ${DBDIR}/my_database

gatk GenomicsDBImport \
    --sample-name-map $SAMPLEMAP \
    --genomicsdb-workspace-path ${DBDIR}/my_database \
    --intervals Chr01 \
    --intervals Chr02 \
    --intervals Chr03 \
    --intervals Chr04 \
    --intervals Chr05 \
    --intervals Chr06 \
    --intervals Chr07 \
    --intervals Chr08 \
    --intervals Chr09 \
    --intervals Chr10 \
    --intervals Chr11 \
    --intervals Chr12 \
    --intervals Chr13 \
    --intervals Chr14 \
    --intervals Chr15 \
    --intervals Chr16 \
    --reader-threads 4
gatk GenotypeGVCFs \
    -R $REF \
    -V gendb://${DBDIR}/my_database \
    -O ${OUTDIR}/Sweetgum_76_samples_raw.vcf

echo "Joint genotyping completed."
echo "Output: ${OUTDIR}/Sweetgum_76_samples_raw.vcf"
```
# Raw_VCF
```
!/bin/bash
#SBATCH --job-name=GATK_variant_calling
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=72:00:00
#SBATCH --output=/scratch/sp66927/final_exam_2026/7_GATK/GATK_variant_calling.%j.out
#SBATCH --error=/scratch/sp66927/final_exam_2026/7_GATK/GATK_variant_calling.%j.err

set -euo pipefail

############################################
# DIRECTORIES
############################################
GATKDIR=/scratch/sp66927/final_exam_2026/7_GATK
BAMDIR=${GATKDIR}/1_bam
REF=${GATKDIR}/Lst.genome.fasta

RGDIR=${GATKDIR}/2_read_groups
DUPDIR=${GATKDIR}/3_mark_duplicates
METRICSDIR=${GATKDIR}/4_metrics
VCFDIR=${GATKDIR}/5_initial_vcf
FILTERDIR=${GATKDIR}/6_filtered_snps
BQSRDIR=${GATKDIR}/7_bqsr
FINALDIR=${GATKDIR}/8_final_gvcf

mkdir -p $RGDIR $DUPDIR $METRICSDIR $VCFDIR $FILTERDIR $BQSRDIR $FINALDIR

############################################
# LOAD MODULES
############################################
ml picard/3.3.0-Java-17
ml SAMtools/1.21-GCC-13.3.0 
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17 

############################################
# PREPARE REFERENCE (ONLY ONCE)
############################################
if [ ! -f "${REF}.fai" ]; then
    samtools faidx $REF
fi
DICT=${REF%.fasta}.dict
if [ ! -f "$DICT" ]; then
    gatk CreateSequenceDictionary -R $REF
fi

############################################
# LOOP THROUGH ALL 76 BAM FILES
############################################
for BAM in ${BAMDIR}/*_trimmed_sorted.bam; do

    BASENAME=$(basename "$BAM")
    SAMPLE=${BASENAME%_trimmed_sorted.bam}

    echo "===================================="
    echo "Processing sample: $SAMPLE"
    echo "Start Time: $(date)"
    echo "===================================="

    ########################################
    # 1. ADD READ GROUPS
    ########################################
    java -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups \
        I=$BAM \
        O=${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        RGID=$SAMPLE \
        RGLB=$SAMPLE \
        RGPL=ILLUMINA \
        RGPU=${SAMPLE}.unit1 \
        RGSM=$SAMPLE

    samtools index ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam

    ########################################
# 2. MARK DUPLICATES
    ########################################
    gatk MarkDuplicatesSpark \
        -I ${RGDIR}/Final_${SAMPLE}_sorted_read_groups.bam \
        -M ${DUPDIR}/Final_${SAMPLE}_metrics_dup.txt \
        -O ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

    samtools index ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam

    ########################################
    # 3. ALIGNMENT METRICS
    ########################################
    java -jar $EBROOTPICARD/picard.jar CollectAlignmentSummaryMetrics \
        R=$REF \
        INPUT=${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        OUTPUT=${METRICSDIR}/Final_${SAMPLE}_Alignment_metrics.txt

    ########################################
    # 4. INITIAL VARIANT CALLING
    ########################################
    gatk HaplotypeCaller \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        -O ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf

    ########################################
    # 5. EXTRACT SNPs
    ########################################
    gatk SelectVariants \
        -R $REF \
        -V ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf \
        -select-type SNP \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf

    ########################################
    # 6. FILTER SNPs
    ########################################
    gatk VariantFiltration \
        -R $REF \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_raw.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
        --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
        --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
        --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

    ########################################
# 7. KEEP PASS SNPs ONLY
    ########################################
    gatk SelectVariants \
        -R $REF \
        --exclude-filtered \
        -V ${FILTERDIR}/Final_${SAMPLE}_SNP_filtered.vcf \
        -O ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf

    ########################################
    # 8. BASE RECALIBRATION TABLE
    ########################################
    gatk BaseRecalibrator \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf \
        -O ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table

    ########################################
    # 9. APPLY BQSR
    ########################################
    gatk ApplyBQSR \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --bqsr-recal-file ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table \
        -O ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    samtools index ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    ########################################
    # 10. FINAL GVCF VARIANT CALLING
    ########################################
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
echo "ALL 76 SAMPLES COMPLETED SUCCESSFULLY"
echo "===================================="
```
# Final Step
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
#SBATCH --output=/scratch/sp66927/final_exam_2026/7_GATK/Final_SNP_Filtering.%j.out
#SBATCH --error=/scratch/sp66927/final_exam_2026/7_GATK/Final_SNP_Filtering.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/final_exam_2026/7_GATK
REF=${GATKDIR}/Lst.genome.fasta
JOINTDIR=${GATKDIR}/10_joint_vcf
FINALDIR=${GATKDIR}/11_Final_Filtered_SNPs

mkdir -p $FINALDIR

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17
ml BCFtools/1.21-GCC-13.3.0

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/Sweetgum_76_samples_raw.vcf" \
    -select-type SNP \
    -O "$FINALDIR/Sweetgum_76_samples_final_SNP.vcf.gz"

gatk VariantFiltration \
    -R "$REF" \
    -V "$FINALDIR/Sweetgum_76_samples_final_SNP.vcf.gz" \
    -O "$FINALDIR/Sweetgum_76_samples_final_SNP_filtered.vcf.gz" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

gatk SelectVariants \
    --exclude-filtered \
    -V "$FINALDIR/Sweetgum_76_samples_final_SNP_filtered.vcf.gz" \
    -O "$FINALDIR/Sweetgum_76_samples_final_SNP_PASS.vcf.gz"

bcftools view \
    -i 'F_MISSING<=0.5 && MAF>=0.05' \
    "$FINALDIR/Sweetgum_76_samples_final_SNP_PASS.vcf.gz" \
    -Oz \
    -o "$FINALDIR/Sweetgum_76_samples_MAF05_Missing50_Filtered.vcf.gz"
bcftools index "$FINALDIR/Sweetgum_76_samples_MAF05_Missing50_Filtered.vcf.gz"

echo "===== PIPELINE FINISHED SUCCESSFULLY: $(date) ====="
```
# Sample_map.txt
```
inal_AA1_BR_Variant_raw        /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_AA1_BR_Variant_raw.g.vcf
Final_AA2_BR_Variant_raw        /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_AA2_BR_Variant_raw.g.vcf
Final_AA3_BR_Variant_raw        /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_AA3_BR_Variant_raw.g.vcf
Final_AA4_BR_Variant_raw        /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_AA4_BR_Variant_raw.g.vcf
Final_AA5_BR_Variant_raw        /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_AA5_BR_Variant_raw.g.vcf
Final_AA6_BR_Variant_raw        /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_AA6_BR_Variant_raw.g.vcf
Final_Atlbot1_BR_Variant_raw    /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Atlbot1_BR_Variant_raw.g.vcf
Final_Atlbot2_BR_Variant_raw    /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Atlbot2_BR_Variant_raw.g.vcf
Final_Atlbot3_BR_Variant_raw    /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Atlbot3_BR_Variant_raw.g.vcf
Final_Avry1_BR_Variant_raw      /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Avry1_BR_Variant_raw.g.vcf
Final_Cairo1_BR_Variant_raw     /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Cairo1_BR_Variant_raw.g.vcf
Final_Cambrg1_BR_Variant_raw    /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Cambrg1_BR_Variant_raw.g.vcf
Final_Cox1_BR_Variant_raw       /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Cox1_BR_Variant_raw.g.vcf
Final_Cox2_BR_Variant_raw       /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Cox2_BR_Variant_raw.g.vcf
Final_Cox3_BR_Variant_raw       /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Cox3_BR_Variant_raw.g.vcf
Final_Cox4_BR_Variant_raw       /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Cox4_BR_Variant_raw.g.vcf
Final_Hunt1_BR_Variant_raw      /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Hunt1_BR_Variant_raw.g.vcf
Final_Hunt2_BR_Variant_raw      /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Hunt2_BR_Variant_raw.g.vcf
Final_Jcraul1_BR_Variant_raw    /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Jcraul1_BR_Variant_raw.g.vcf
Final_Jcraul2_BR_Variant_raw    /scratch/sp66927/final_exam_2026/7_GATK/8_final_gvcf/Final_Jcraul2_BR_Variant_raw.g.vcf
```