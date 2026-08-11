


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