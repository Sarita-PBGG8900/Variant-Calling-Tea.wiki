#Joint vcf for all 96

```
#!/bin/bash
#SBATCH --job-name=GenomicsDBImportAll
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=5-00:00:00
#SBATCH --output=/scratch/sp66927/tea_vcf/1_GATK/GenomicsDBImportAll.%j.out
#SBATCH --error=/scratch/sp66927/tea_vcf/1_GATK/GenomicsDBImportAll.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tea_vcf/1_GATK
REF=${GATKDIR}/2_jgy_hapA_ref/GWHGGGN00000000.1.genome.fasta
SAMPLEMAP=${GATKDIR}/jgy_sample_map.txt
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
## Final Filter of 96
```
#!/bin/bash
#SBATCH --job-name=Final_SNP_Filtering_all
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=96:00:00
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

## for 15 step 4 to step 11 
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
#SBATCH --output=/scratch/sp66927/tri_tetra/1_GATK/tritetra_%j.out
#SBATCH --error=/scratch/sp66927/tri_tetra/1_GATK/tritetra_%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tri_tetra/1_GATK
REF=/scratch/sp66927/tri_tetra/3_reference/2_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
DUPDIR=${GATKDIR}/2_mark_duplicates
VCFDIR=${GATKDIR}/4_initial_vcf
FILTERDIR=${GATKDIR}/5_filtered_snps
BQSRDIR=${GATKDIR}/6_bqsr
FINALDIR=${GATKDIR}/7_final_gvcf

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

# LOOP THROUGH ALL 15 BAM FILES
for BAM in ${DUPDIR}/Final_*_sorted_dup_reads.bam; do

    BASENAME=$(basename "$BAM")
    SAMPLE=${BASENAME#Final_}
    SAMPLE=${SAMPLE%_sorted_dup_reads.bam}

    echo "===================================="
    echo "Processing sample: $SAMPLE"
    echo "Start Time: $(date)"
    echo "===================================="

    # 1. INITIAL VARIANT CALLING
    gatk --java-options "-Xmx56g" HaplotypeCaller \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        -O ${VCFDIR}/Final_${SAMPLE}_Variant_raw.vcf

        # 2. EXTRACT SNPs and Indels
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

    # 3. FILTER SNPs and Indels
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

    # 4. KEEP PASS SNPs and Indels ONLY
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

    # 5. BASE RECALIBRATION TABLE
    gatk --java-options "-Xmx56g" BaseRecalibrator \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_SNP_filtered.vcf \
        --known-sites ${FILTERDIR}/Final_${SAMPLE}_BR_INDEL_filtered.vcf \
        -O ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table

    # 6. APPLY BQSR
    gatk --java-options "-Xmx56g" ApplyBQSR \
        -R $REF \
        -I ${DUPDIR}/Final_${SAMPLE}_sorted_dup_reads.bam \
        --bqsr-recal-file ${BQSRDIR}/Final_${SAMPLE}_Recalibration_data.table \
        -O ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    samtools index ${BQSRDIR}/Final_${SAMPLE}_BR_reads.bam

    # 7. FINAL GVCF VARIANT CALLING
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
echo "ALL 15 SAMPLES COMPLETED SUCCESSFULLY"
echo "===================================="

```


```
#!/bin/bash
#SBATCH --job-name=ploidy_tea_gvcf
#SBATCH --output=ploidy_tea_gvcf_%j.log
#SBATCH --error=ploidy_tea_gvcf_%j.err
#SBATCH --time=6-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu

set -euo pipefail

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------
GATK_DIR=/scratch/sp66927/tri_tetra/1_GATK
REF_DIR=/scratch/sp66927/tri_tetra/3_reference
REF=${REF_DIR}/GWHGGGN00000000.1.genome.fasta


ml picard/3.3.0-Java-17
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17
ml SAMtools/1.21-GCC-13.3.0

# ------------------------------------------------------------
# Sample definitions
# ------------------------------------------------------------
declare -A SAMPLES
SAMPLES["KoreanTF1"]=GGCCA_384D_B03_KoreanTF1_sorted.bam
SAMPLES["KoreanTF2"]=AACAGCACT_384D_C03_KoreanTF2_sorted.bam

echo "============================================"
echo "Pipeline started: $(date)"
echo "============================================"

for SAMPLE in "${!SAMPLES[@]}"; do

    BAM=${BAM_DIR}/${SAMPLES[$SAMPLE]}
    PREFIX=${OUTDIR}/Final_${SAMPLE}

    echo ""
    echo "--------------------------------------------"
    echo "Processing sample: ${SAMPLE}"
    echo "Input BAM: ${BAM}"
    echo "--------------------------------------------"

    # ----------------------------------------------------------
    # Step 1: Add or Replace Read Groups
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 1: Adding read groups..."
    java -Xmx32g -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups \
        I=${BAM} \
        O=${PREFIX}_read_groups.bam \
        RGID=${SAMPLE} \
        RGSM=${SAMPLE} \
        RGLB=${SAMPLE} \
        RGPL=ILLUMINA \
        RGPU=${SAMPLE}.1

    samtools index ${PREFIX}_read_groups.bam
    echo "[${SAMPLE}] Step 1 complete."

    # ----------------------------------------------------------
    # Step 2: Mark Duplicates
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 2: Marking duplicates..."
    gatk MarkDuplicatesSpark \
        -I ${PREFIX}_read_groups.bam \
        -M ${PREFIX}_metrics_dup.txt \
        -O ${PREFIX}_sorted_dup_reads.bam \
        --spark-master local[${SLURM_CPUS_PER_TASK}]

    samtools index ${PREFIX}_sorted_dup_reads.bam
    echo "[${SAMPLE}] Step 2 complete."

    # ----------------------------------------------------------
    # Step 3: Alignment Summary Metrics
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 3: Collecting alignment summary metrics..."
    java -Xmx32g -jar $EBROOTPICARD/picard.jar CollectAlignmentSummaryMetrics \
        R=${REF} \
        INPUT=${PREFIX}_sorted_dup_reads.bam \
        OUTPUT=${PREFIX}_Alignment_metrics.txt
    echo "[${SAMPLE}] Step 3 complete."

    # ----------------------------------------------------------
    # Step 4: Initial HaplotypeCaller (bootstrap VCF for BQSR)
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 4: Initial HaplotypeCaller..."
    gatk HaplotypeCaller \
        -R ${REF} \
        -I ${PREFIX}_sorted_dup_reads.bam \
        -O ${PREFIX}_Variant_raw.vcf \
        --native-pair-hmm-threads ${SLURM_CPUS_PER_TASK}
    echo "[${SAMPLE}] Step 4 complete."

    # ----------------------------------------------------------
    # Step 5: Select SNPs and INDELs
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 5: Selecting SNPs and INDELs..."
    gatk SelectVariants \
        -R ${REF} \
        -V ${PREFIX}_Variant_raw.vcf \
        --select-type-to-include SNP \
        -O ${PREFIX}_SNP_raw.vcf

    gatk SelectVariants \
        -R ${REF} \
        -V ${PREFIX}_Variant_raw.vcf \
        --select-type-to-include INDEL \
        -O ${PREFIX}_INDEL_raw.vcf
    echo "[${SAMPLE}] Step 5 complete."

    # ----------------------------------------------------------
    # Step 6: Hard Filter SNPs and INDELs
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 6: Hard filtering variants..."
    gatk VariantFiltration \
        -R ${REF} \
        -V ${PREFIX}_SNP_raw.vcf \
        -O ${PREFIX}_SNP_filtered.vcf \
        --filter-name "QD_filter" --filter "QD < 2.0" \
        --filter-name "FS_filter" --filter "FS > 60.0" \
        --filter-name "MQ_filter" --filter "MQ < 40.0" \
        --filter-name "SOR_filter" --filter "SOR > 4.0"

    gatk VariantFiltration \
        -R ${REF} \
        -V ${PREFIX}_INDEL_raw.vcf \
        -O ${PREFIX}_INDEL_filtered.vcf \
        --filter-name "QD_filter" --filter "QD < 2.0" \
        --filter-name "FS_filter" --filter "FS > 200.0" \
        --filter-name "SOR_filter" --filter "SOR > 10.0"
    echo "[${SAMPLE}] Step 6 complete."

    # ----------------------------------------------------------
    # Step 7: Exclude Filtered Variants (clean sets for BQSR)
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 7: Excluding filtered variants..."
    gatk SelectVariants \
        -R ${REF} \
        --exclude-filtered \
        -V ${PREFIX}_SNP_filtered.vcf \
        -O ${PREFIX}_BR_SNP_filtered.vcf

    gatk SelectVariants \
        -R ${REF} \
        --exclude-filtered \
        -V ${PREFIX}_INDEL_filtered.vcf \
        -O ${PREFIX}_BR_INDEL_filtered.vcf
    echo "[${SAMPLE}] Step 7 complete."

    # ----------------------------------------------------------
    # Step 8: Base Quality Score Recalibration (BQSR)
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 8: Base Quality Score Recalibration..."
    gatk BaseRecalibrator \
        -R ${REF} \
        -I ${PREFIX}_sorted_dup_reads.bam \
        --known-sites ${PREFIX}_BR_SNP_filtered.vcf \
        --known-sites ${PREFIX}_BR_INDEL_filtered.vcf \
        -O ${PREFIX}_Recalibration_data.table

    gatk ApplyBQSR \
        -R ${REF} \
        -I ${PREFIX}_sorted_dup_reads.bam \
        --bqsr-recal-file ${PREFIX}_Recalibration_data.table \
        -O ${PREFIX}_BR_reads.bam

    samtools index ${PREFIX}_BR_reads.bam
    echo "[${SAMPLE}] Step 8 complete."

    # ----------------------------------------------------------
    # Step 9: Final GVCF Generation
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 9: Generating final GVCF..."
    gatk HaplotypeCaller \
        -R ${REF} \
        -I ${PREFIX}_BR_reads.bam \
        -O ${PREFIX}_BR_Variant_raw.g.vcf.gz \
        -ERC GVCF \
        --native-pair-hmm-threads ${SLURM_CPUS_PER_TASK}
    echo "[${SAMPLE}] Step 9 complete — GVCF generated."

done

echo ""
echo "============================================"
echo "Pipeline complete: $(date)"
echo "============================================"

```


## Extra 
```
ml  BCFtools/1.23.1-GCC-13.3.0
bcftools query -l TetraploidTea_3_samples_final_SNP_PASS.sorted.noPL.vcf.gz 
bcftools query -l TriploidTea_12_samples_final_SNP_PASS.sorted.noPL.vcf.gz

bcftools query -f '[%DP\t]\n' Tea_96_MAF05_Miss30.vcf.gz \
  | awk '{for(i=1;i<=NF;i++){if($i!="."){s[i]+=$i;n[i]++}}}
         END{for(i=1;i<=NF;i++) printf "%d\t%.1f\n", i, (n[i]?s[i]/n[i]:0)}' \
  | paste <(bcftools query -l Tea_96_MAF05_Miss30.vcf.gz) - | sort -k3,3g | head -20
```
## Output
```
B10_Vmed02	18	3.0
D10_Vmed04	38	3.0
E04_Ilam02	42	3.0
A10_Vmed01	7	3.1
B04_SochiN	12	3.1
C06_India13	24	3.1
C10_Vmed03	28	3.1
D01_Tetraploid	87	3.1
E12_Bulldog1	49	3.1
G10_Vmed06	68	3.1
A08_AssamTF	83	3.2
B07_MSClone1	15	3.2
B12_UGA68MP	20	3.2
C01_LL03	85	3.2
C08_Rog2	26	3.2
E10_Vmed05	47	3.2
E11_UGA19EF	48	3.2
F06_DaveFave3	91	3.2
F10_Vmed55	57	3.2
F11_UGA19TF	58	3.2
``` 
```
bcftools view -s A01_LL01,E01_TGMTC_BL,E03_BudyLee /scratch/sp66927/9_Merge_Final/Tea_96_MAF05_Miss10.vcf.gz \
  | bcftools query -f '[%GT\t%DP\t%GQ\n]' | awk '$1!="./././." {s+=$2; g+=$3; n++} END {print "called sites — mean DP:", s/n, " mean GQ:", g/n}'
```
```
 less count_snps_miss10.46955526.out
sp66927@ss-sub1 9_Merge_Final$ F=/scratch/sp66927/9_Merge_Final/Tea_96_MAF05_Miss10.vcf.gz
bcftools stats "$F" | grep -E '^SN|^TSTV'
```

## Merge using bcftools 
```
#!/bin/bash
#SBATCH --job-name=bcf_merge
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/sp66927/5_Merge_VCF/bcf_merge.%j.out
#SBATCH --error=/scratch/sp66927/5_Merge_VCF/bcf_merge.%j.err

set -euo pipefail

# ============================================================
# Merge three ALREADY-GENOTYPED cohort VCFs (different samples,
# different ploidy) into one 96-sample VCF.
#   diploid    81 samples   GT: 0/1
#   triploid   12 samples   GT: 0/0/1
#   tetraploid  3 samples   GT: 0/0/1/1
#
# NOTE: original raw VCFs are NEVER modified. Compressed copies
# are written into OUTDIR, so this script is safe to re-run.
# ============================================================

# ---- MODULES ----
module load BCFtools/1.23.1-GCC-13.3.0
module load HTSlib/1.23.1-GCC-13.3.0          # provides bgzip + tabix

# ---- PATHS ----
VCFDIR=/scratch/sp66927/7_Final_SNP_Pass/sorted           # the three raw per-ploidy VCFs live here
OUTDIR=/scratch/sp66927/7_Final_SNP_Pass
THREADS=${SLURM_CPUS_PER_TASK:-4}

RAW_DIP="${VCFDIR}/DiploidTea_81_samples_final_SNP_PASS.sorted.vcf.gz"
RAW_TRI="${VCFDIR}/TriploidTea_12_samples_final_SNP_PASS.sorted.vcf.gz"
RAW_TET="${VCFDIR}/ TetraploidTea_3_samples_final_SNP_PASS.sorted.vcf.gz"

MERGED="${OUTDIR}/Tea_96_samples_merged.vcf.gz"

mkdir -p "$OUTDIR"

# ------------------------------------------------------------
# Step 1: bgzip + index a COPY in OUTDIR. Originals untouched.
# Skips work if an up-to-date copy already exists (re-runnable).
# ------------------------------------------------------------
prep_vcf () {
    local src=$1
    local dst="${OUTDIR}/$(basename "${src%.vcf}").vcf.gz"

    if [[ ! -s "$src" ]]; then
        echo "ERROR: missing or empty input: $src" >&2
        exit 1
    fi

    if [[ ! -s "$dst" || "$src" -nt "$dst" ]]; then
        echo ">>> bgzipping $(basename "$src") -> $(basename "$dst")" >&2
        bgzip -c --threads "$THREADS" "$src" > "$dst"
    fi

    if [[ ! -s "${dst}.tbi" || "$dst" -nt "${dst}.tbi" ]]; then
        echo ">>> indexing $(basename "$dst")" >&2
        tabix -f -p vcf "$dst"
    fi

    echo "$dst"
}

DIP=$(prep_vcf "$RAW_DIP")
TRI=$(prep_vcf "$RAW_TRI")
TET=$(prep_vcf "$RAW_TET")

# ------------------------------------------------------------
# Step 2: pre-flight checks (cheap; catch the real failure modes)
# ------------------------------------------------------------
echo ">>> sample counts per cohort:"
for f in "$DIP" "$TRI" "$TET"; do
    printf '    %-45s %s\n' "$(basename "$f")" "$(bcftools query -l "$f" | wc -l)"
done
echo "    (expect 81 / 12 / 3)"

# duplicate sample names across cohorts => bcftools merge aborts
DUPES=$(cat <(bcftools query -l "$DIP") \
            <(bcftools query -l "$TRI") \
            <(bcftools query -l "$TET") | sort | uniq -d)
if [[ -n "$DUPES" ]]; then
    echo "ERROR: sample name(s) appear in more than one cohort:" >&2
    echo "$DUPES" >&2
    exit 1
fi
echo ">>> sample names unique across cohorts. OK"

# contig headers must agree (same reference, same order)
if ! diff -q <(bcftools view -h "$DIP" | grep '^##contig') \
             <(bcftools view -h "$TRI" | grep '^##contig') >/dev/null \
   || ! diff -q <(bcftools view -h "$DIP" | grep '^##contig') \
                <(bcftools view -h "$TET" | grep '^##contig') >/dev/null; then
    echo "WARNING: ##contig headers differ between cohorts -- verify same reference." >&2
fi
# ------------------------------------------------------------
# Step 3: merge across samples (81 + 12 + 3 = 96 columns)
# Default -m both. Do NOT add -0/--missing-to-ref: it would
# invent hom-ref calls at sites a cohort was never genotyped at.
# ------------------------------------------------------------
echo ">>> merging cohorts"
bcftools merge \
    "$DIP" "$TRI" "$TET" \
    --threads "$THREADS" \
    -O z \
    -o "$MERGED"

tabix -f -p vcf "$MERGED"

# ------------------------------------------------------------
# Step 4: verify
# ------------------------------------------------------------
echo ">>> merged sample count : $(bcftools query -l "$MERGED" | wc -l)   (expect 96)"
echo ">>> merged variant count: $(bcftools index -n "$MERGED")"

echo ">>> distinct GT shapes present (expect 2-, 3- and 4-allele forms):"
# pipefail is disabled here on purpose: `head` closes the pipe early and
# kills bcftools with SIGPIPE (exit 141), which would otherwise abort the
# script AFTER the merge already succeeded.
set +o pipefail
bcftools query -f '[%GT\n]' "$MERGED" | head -5000 | sort -u | head -20
set -o pipefail

echo "Done. Output: $MERGED"

```



# Random....filter only for diploid 
```
#!/bin/bash
#SBATCH --job-name=Final_SNP_Filtering-diploid
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=96:00:00
#SBATCH --output=/scratch/sp66927/tea_vcf/1_GATK/Final_SNP_Filtering-diploid.%j.out
#SBATCH --error=/scratch/sp66927/tea_vcf/1_GATK/Final_SNP_Filtering-diploid.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/tea_vcf/1_GATK
REF=/scratch/sp66927/tea_vcf/1_GATK/2_jgy_hapA_ref/GWHGGGN00000000.1.genome.fasta
JOINTDIR=/scratch/sp66927/tea_vcf/1_GATK/11_joint_vcf
FINALDIR=${GATKDIR}/12_Final_Filtered_SNPs

mkdir -p "$FINALDIR"

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/DiploidTea_81_samples_raw.vcf" \
    -select-type SNP \
    -O "$FINALDIR/DiploidTea_81_samples_final_SNP.vcf.gz"

gatk VariantFiltration \
    -R "$REF" \
    -V "$FINALDIR/DiploidTea_81_samples_final_SNP.vcf.gz" \
    -O "$FINALDIR/DiploidTea_81_samples_final_SNP_filtered.vcf.gz" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

gatk SelectVariants \
    -R "$REF" \
    -V "$FINALDIR/DiploidTea_81_samples_final_SNP_filtered.vcf.gz" \
    --exclude-filtered \
    -O "$FINALDIR/DiploidTea_81_samples_final_SNP_PASS.vcf.gz"

echo "===== DONE: $(date) ====="
```
# Refilter for tetraploid
```
#!/bin/bash
#SBATCH --job-name=Final_SNP_Filtering-tetra
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=96:00:00
#SBATCH --output=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/Final_SNP_Filtering-4x.%j.out
#SBATCH --error=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/Final_SNP_Filtering-4x.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk
REF=/scratch/sp66927/3_tea_vcf_tetraploid/2_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
JOINTDIR=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/9_joint_vcf
FINALDIR=${GATKDIR}/10_Final_Filtered_SNPs

mkdir -p "$FINALDIR"

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/TetraploidTea_3_samples_raw.vcf" \
    -select-type SNP \
    -O "$FINALDIR/TetraploidTea_3_samples_final_SNP.vcf.gz"

gatk VariantFiltration \
    -R "$REF" \
    -V "$FINALDIR/TetraploidTea_3_samples_final_SNP.vcf.gz" \
    -O "$FINALDIR/TetraploidTea_3_samples_final_SNP_filtered.vcf.gz" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

gatk SelectVariants \
    -R "$REF" \
    -V "$FINALDIR/TetraploidTea_3_samples_final_SNP_filtered.vcf.gz" \
    --exclude-filtered \
    -O "$FINALDIR/TetraploidTea_3_samples_final_SNP_PASS.vcf.gz"

echo "===== DONE: $(date) ====="
```

## For triploid
```
#!/bin/bash
#SBATCH --job-name=Final_SNP_Filtering-trip
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=96:00:00
#SBATCH --output=/scratch/sp66927/4_tea_vcf_triploid/3_gatk/Final_SNP_Filtering-3x.%j.out
#SBATCH --error=/scratch/sp66927/4_tea_vcf_triploid/3_gatk/Final_SNP_Filtering-3x.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/4_tea_vcf_triploid/3_gatk
REF=/scratch/sp66927/4_tea_vcf_triploid/2_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
JOINTDIR=${GATKDIR}/9_joint_vcf
FINALDIR=${GATKDIR}/10_Final_Filtered_SNPs

mkdir -p "$FINALDIR"

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/TriploidTea_12_samples_raw.vcf" \
    -select-type SNP \
    -O "$FINALDIR/TriploidTea_12_samples_final_SNP.vcf.gz"

gatk VariantFiltration \
    -R "$REF" \
    -V "$FINALDIR/TriploidTea_12_samples_final_SNP.vcf.gz" \
    -O "$FINALDIR/TriploidTea_12_samples_final_SNP_filtered.vcf.gz" \
    --filter-name "QD_filter"  --filter-expression "QD < 2.0" \
    --filter-name "FS_filter"  --filter-expression "FS > 60.0" \
    --filter-name "MQ_filter"  --filter-expression "MQ < 40.0" \
    --filter-name "SOR_filter" --filter-expression "SOR > 4.0"

gatk SelectVariants \
    -R "$REF" \
    -V "$FINALDIR/TriploidTea_12_samples_final_SNP_filtered.vcf.gz" \
    --exclude-filtered \
    -O "$FINALDIR/TriploidTea_12_samples_final_SNP_PASS.vcf.gz"

echo "===== DONE: $(date) ====="
```
## Sorting 
```
#!/bin/bash
#SBATCH --job-name=sort_vcfs
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/sp66927/7_Final_SNP_Pass/sort_vcfs.%j.out
#SBATCH --error=/scratch/sp66927/7_Final_SNP_Pass/sort_vcfs.%j.err

set -euo pipefail

INDIR=/scratch/sp66927/7_Final_SNP_Pass
OUTDIR=${INDIR}/sorted
TMP=${INDIR}/tmp_sort

mkdir -p "$OUTDIR" "$TMP"

ml BCFtools/1.23.1-GCC-13.3.0

for VCF in \
    "${INDIR}/DiploidTea_81_samples_final_SNP_PASS.vcf.gz" \
    "${INDIR}/TriploidTea_12_samples_final_SNP_PASS.vcf.gz" \
    "${INDIR}/TetraploidTea_3_samples_final_SNP_PASS.vcf.gz"
do
    [[ -s "$VCF" ]] || { echo "ERROR: missing $VCF" >&2; exit 1; }

    OUT="${OUTDIR}/$(basename "${VCF%.vcf.gz}").sorted.vcf.gz"

    echo ">>> sorting $(basename "$VCF")"
    bcftools sort \
        -T "$TMP" \
        -m 8G \
        -O z \
        -o "$OUT" \
        "$VCF"

    bcftools index -t -f "$OUT"
    echo "    -> $(basename "$OUT")  ($(bcftools index -n "$OUT") variants)"
done

rmdir "$TMP" 2>/dev/null || true
echo "===== DONE: $(date) ====="
```




## Hard filter

```

bcftools view \
    -i 'F_MISSING<=0.3 && MAF>=0.05' \
    "$FINALDIR/DiploidTea_81_samples_final_SNP_PASS.vcf.gz" \
    -Oz \
    -o "$FINALDIR/DiploidTea_81_samples_MAF05_Missing50_Filtered.vcf.gz"
bcftools index "$FINALDIR/DiploidTea_81_samples_MAF05_Missing50_Filtered.vcf.gz"

echo "===== PIPELINE FINISHED SUCCESSFULLY: $(date) ====="

```




# Read alignment with HA-resolved reference genome of JGY, a oolong hybrid tea 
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
# Mapped Rate Summary 
```
AACAGACATT_384D_B04_SochiN: 98.81% mapped
AACAGCACT_384D_C03_KoreanTF2: 98.16% mapped
AACCTA_384D_A01_LL01: 98.84% mapped
AAGCG_384D_D02_Rosea02: 98.37% mapped
AATCT_384D_D09_VM04: 98.70% mapped
AATGGCA_384D_G06_MSUS: 98.55% mapped
ACCTG_384D_H09_VM08: 98.33% mapped
ACGACACA_384D_B05_BC02Purple: 98.84% mapped
ACGATCCG_384D_B10_Vmed02: 98.76% mapped
ACGTT_384D_C11_FRS02: 98.94% mapped
ACTGG_384D_D08_Rog3: 98.86% mapped
ATAAGG_384D_A03_Korean: 98.94% mapped
ATAGACCG_384D_D03_ChiaTsao: 98.35% mapped
ATCAA_384D_F07_YunnanSJ: 98.69% mapped
ATCCTG_384D_E01_TGMTCBL: 98.82% mapped
ATGTACCG_384D_H06_MSUSL: 98.84% mapped
ATGTG_384D_B11_SLR02: 98.98% mapped
CACAACAAGT_384D_C10_Vmed03: 98.64% mapped
CACACGA_384D_B12_UGA68MP: 98.45% mapped
CACGAG_384D_H12_UGA06EF: 99.02% mapped
CACGGCCT_384D_G09_VM07: 98.55% mapped
CAGAA_384D_H07_AssamSJ: 98.97% mapped
CAGACCAAGT_384D_E09_VM05: 98.78% mapped
CAGAGACATT_384D_C08_Rog2: 98.28% mapped
CAGCT_384D_F04_Ilam22: 98.77% mapped
CAGGCACAGA_384D_H08_UGAbgTF: 98.64% mapped
CAGGTAA_384D_E10_Vmed05: 98.32% mapped
CCACAG_384D_A10_Vmed01: 98.80% mapped
CCAGGCAACA_384D_C01_LL03: 98.63% mapped
CCGTTCA_384D_G04_Ilam03: 98.84% mapped
CCTGAGAA_384D_A09_VMM: 98.97% mapped
CCTTA_384D_H10_Vmed07: 99.20% mapped
CGCATG_384D_A11_Vmed08: 98.87% mapped
CGCCG_384D_B02_TGMTCSL: 99.19% mapped
CGGCGGCCT_384D_E04_Ilam02: 98.78% mapped
CGGTG_384D_H11_UGA47MP: 98.75% mapped
CGTCA_384D_D06_DaveFave1: 97.36% mapped
CGTTGGT_384D_D04_Ilam05: 98.78% mapped
CTAACGAAT_384D_C06_India13: 98.66% mapped
CTACA_384D_C05_LowlandNepal: 98.62% mapped
CTCGG_384D_G02_Yabukita: 97.47% mapped
CTCGTGT_384D_F10_Vmed55: 98.94% mapped
CTTGGCAG_384D_H02_Gangwondo: 98.53% mapped
CTTGTAT_384D_D07_FRS01: 98.68% mapped
GAATT_384D_E02_RoseaER: 98.59% mapped
GAGAT_384D_C09_VM03: 99.06% mapped
GAGTG_384D_F12_UGA02EF: 98.69% mapped
GATCAT_384D_B01_LL02: 98.20% mapped
GATTA_384D_G03_FairhopeS: 98.55% mapped
GCACT_384D_G08_UGAbgYL: 98.63% mapped
GCCTT_384D_A12_UGA52MP: 97.92% mapped
GCGAG_384D_H04_Ilam06: 98.94% mapped
GCGCAGAA_384D_B06_India1202: 98.64% mapped
GCGCTT_384D_A02_JasonOlong: 98.86% mapped
GCTAT_384D_B08_Rog1: 98.55% mapped
GCTCTGCGA_384D_E08_Rog5: 98.56% mapped
GCTGAA_384D_D11_FRS04: 98.84% mapped
GGACCGCAA_384D_F08_Rog6: 98.69% mapped
GGAGG_384D_H01_SmallLeaf: 99.03% mapped
GGATCACAGA_384D_E11_UGA19EF: 98.60% mapped
GGATGCCT_384D_C12_UGA90EF: 98.74% mapped
GGCCA_384D_B03_KoreanTF1: 98.13% mapped
GGCCTCG_384D_A06_India11: 98.94% mapped
GGCGACA_384D_G12_UGA04EF: 98.93% mapped
GTAATACAG_384D_E07_YunnanER: 98.68% mapped
GTAGA_384D_H03_SuperSochi: 99.17% mapped
GTAGGCA_384D_G05_India08: 99.03% mapped
GTCATG_384D_B07_MSClone1: 98.91% mapped
GTCTTACT_384D_F01_MSUBL: 98.73% mapped
GTGCTACATT_384D_A05_BC01TF: 98.23% mapped
GTTAA_384D_G11_UGA46MP: 99.03% mapped
GTTCT_384D_D12_UGA90TF: 98.76% mapped
GTTGGAAG_384D_D10_Vmed04: 98.68% mapped
TAGGTG_384D_G10_Vmed06: 99.04% mapped
TAGTT_384D_E05_India05: 98.57% mapped
TATTAGAA_384D_F11_UGA19TF: 98.64% mapped
TCAACACT_384D_G07_Assam1: 98.58% mapped
TCGCG_384D_D05_India04: 98.97% mapped
TCGGCG_384D_E03_MSUBudyLee: 97.86% mapped
TCGTCA_384D_C07_MSClone2: 98.92% mapped
TCTAACAAGT_384D_E12_Bulldog1: 98.57% mapped
TCTCT_384D_C04_IlamTF: 98.91% mapped
TGACCG_384D_F09_VM06: 98.66% mapped
TGATAAT_384D_D01_Tetraploid: 98.95% mapped
TGGCT_384D_F03_CarolinaE: 98.92% mapped
TGTAG_384D_E06_DaveFave2: 99.12% mapped
TGTATG_384D_H05_India09: 99.12% mapped
TGTCTCCT_384D_A04_SochiSA: 98.75% mapped
TGTGTGAT_384D_A08_AssamTF: 98.93% mapped
TGTTAGCT_384D_F05_India06: 98.49% mapped
TTAGAG_384D_F06_DaveFave3: 98.77% mapped
TTCAAGCAT_384D_B09_VM02: 98.89% mapped
TTCACG_384D_C02_Rosea: 98.43% mapped
TTGAA_384D_F02_Yutaka: 97.95% mapped
TTGCACCAG_384D_G01_Hawaii: 98.58% mapped
TTGGAA_384D_A07_MSUBeau: 99.08% mapped
```
## For two korean tea which found diploid, did all the runs from add read groups to gvcf
```
#!/bin/bash
#SBATCH --job-name=korean_tea_gvcf
#SBATCH --output=korean_tea_gvcf_%j.log
#SBATCH --error=korean_tea_gvcf_%j.err
#SBATCH --time=72:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu

set -euo pipefail

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------
BAM_DIR=/scratch/sp66927/tea_vcf/1_GATK/triploid_bam_jgy
REF_DIR=/scratch/sp66927/tea_vcf/1_GATK/2_jgy_hapA_ref
REF=${REF_DIR}/GWHGGGN00000000.1.genome.fasta
OUTDIR=/scratch/sp66927/tea_vcf/1_GATK/gatk_output

mkdir -p ${OUTDIR}

# ------------------------------------------------------------
# Modules
# ------------------------------------------------------------
ml purge
ml picard/3.3.0-Java-17
ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17
ml SAMtools/1.21-GCC-13.3.0

# ------------------------------------------------------------
# Sample definitions
# ------------------------------------------------------------
declare -A SAMPLES
SAMPLES["KoreanTF1"]=GGCCA_384D_B03_KoreanTF1_sorted.bam
SAMPLES["KoreanTF2"]=AACAGCACT_384D_C03_KoreanTF2_sorted.bam

echo "============================================"
echo "Pipeline started: $(date)"
echo "============================================"

for SAMPLE in "${!SAMPLES[@]}"; do

    BAM=${BAM_DIR}/${SAMPLES[$SAMPLE]}
    PREFIX=${OUTDIR}/Final_${SAMPLE}

    echo ""
    echo "--------------------------------------------"
    echo "Processing sample: ${SAMPLE}"
    echo "Input BAM: ${BAM}"
    echo "--------------------------------------------"

    # ----------------------------------------------------------
    # Step 1: Add or Replace Read Groups
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 1: Adding read groups..."
    java -Xmx32g -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups \
        I=${BAM} \
        O=${PREFIX}_read_groups.bam \
        RGID=${SAMPLE} \
        RGSM=${SAMPLE} \
        RGLB=${SAMPLE} \
        RGPL=ILLUMINA \
        RGPU=${SAMPLE}.1

    samtools index ${PREFIX}_read_groups.bam
    echo "[${SAMPLE}] Step 1 complete."

    # ----------------------------------------------------------
    # Step 2: Mark Duplicates
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 2: Marking duplicates..."
    gatk MarkDuplicatesSpark \
        -I ${PREFIX}_read_groups.bam \
        -M ${PREFIX}_metrics_dup.txt \
        -O ${PREFIX}_sorted_dup_reads.bam \
        --spark-master local[${SLURM_CPUS_PER_TASK}]

    samtools index ${PREFIX}_sorted_dup_reads.bam
    echo "[${SAMPLE}] Step 2 complete."

    # ----------------------------------------------------------
    # Step 3: Alignment Summary Metrics
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 3: Collecting alignment summary metrics..."
    java -Xmx32g -jar $EBROOTPICARD/picard.jar CollectAlignmentSummaryMetrics \
        R=${REF} \
        INPUT=${PREFIX}_sorted_dup_reads.bam \
        OUTPUT=${PREFIX}_Alignment_metrics.txt
    echo "[${SAMPLE}] Step 3 complete."

    # ----------------------------------------------------------
    # Step 4: Initial HaplotypeCaller (bootstrap VCF for BQSR)
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 4: Initial HaplotypeCaller..."
    gatk HaplotypeCaller \
        -R ${REF} \
        -I ${PREFIX}_sorted_dup_reads.bam \
        -O ${PREFIX}_Variant_raw.vcf \
        --native-pair-hmm-threads ${SLURM_CPUS_PER_TASK}
    echo "[${SAMPLE}] Step 4 complete."

    # ----------------------------------------------------------
    # Step 5: Select SNPs and INDELs
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 5: Selecting SNPs and INDELs..."
    gatk SelectVariants \
        -R ${REF} \
        -V ${PREFIX}_Variant_raw.vcf \
        --select-type-to-include SNP \
        -O ${PREFIX}_SNP_raw.vcf

    gatk SelectVariants \
        -R ${REF} \
        -V ${PREFIX}_Variant_raw.vcf \
        --select-type-to-include INDEL \
        -O ${PREFIX}_INDEL_raw.vcf
    echo "[${SAMPLE}] Step 5 complete."

    # ----------------------------------------------------------
    # Step 6: Hard Filter SNPs and INDELs
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 6: Hard filtering variants..."
    gatk VariantFiltration \
        -R ${REF} \
        -V ${PREFIX}_SNP_raw.vcf \
        -O ${PREFIX}_SNP_filtered.vcf \
        --filter-name "QD_filter" --filter "QD < 2.0" \
        --filter-name "FS_filter" --filter "FS > 60.0" \
        --filter-name "MQ_filter" --filter "MQ < 40.0" \
        --filter-name "SOR_filter" --filter "SOR > 4.0"

    gatk VariantFiltration \
        -R ${REF} \
        -V ${PREFIX}_INDEL_raw.vcf \
        -O ${PREFIX}_INDEL_filtered.vcf \
        --filter-name "QD_filter" --filter "QD < 2.0" \
        --filter-name "FS_filter" --filter "FS > 200.0" \
        --filter-name "SOR_filter" --filter "SOR > 10.0"
    echo "[${SAMPLE}] Step 6 complete."

    # ----------------------------------------------------------
    # Step 7: Exclude Filtered Variants (clean sets for BQSR)
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 7: Excluding filtered variants..."
    gatk SelectVariants \
        -R ${REF} \
        --exclude-filtered \
        -V ${PREFIX}_SNP_filtered.vcf \
        -O ${PREFIX}_BR_SNP_filtered.vcf

    gatk SelectVariants \
        -R ${REF} \
        --exclude-filtered \
        -V ${PREFIX}_INDEL_filtered.vcf \
        -O ${PREFIX}_BR_INDEL_filtered.vcf
    echo "[${SAMPLE}] Step 7 complete."

    # ----------------------------------------------------------
    # Step 8: Base Quality Score Recalibration (BQSR)
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 8: Base Quality Score Recalibration..."
    gatk BaseRecalibrator \
        -R ${REF} \
        -I ${PREFIX}_sorted_dup_reads.bam \
        --known-sites ${PREFIX}_BR_SNP_filtered.vcf \
        --known-sites ${PREFIX}_BR_INDEL_filtered.vcf \
        -O ${PREFIX}_Recalibration_data.table

    gatk ApplyBQSR \
        -R ${REF} \
        -I ${PREFIX}_sorted_dup_reads.bam \
        --bqsr-recal-file ${PREFIX}_Recalibration_data.table \
        -O ${PREFIX}_BR_reads.bam

    samtools index ${PREFIX}_BR_reads.bam
    echo "[${SAMPLE}] Step 8 complete."

    # ----------------------------------------------------------
    # Step 9: Final GVCF Generation
    # ----------------------------------------------------------
    echo "[${SAMPLE}] Step 9: Generating final GVCF..."
    gatk HaplotypeCaller \
        -R ${REF} \
        -I ${PREFIX}_BR_reads.bam \
        -O ${PREFIX}_BR_Variant_raw.g.vcf.gz \
        -ERC GVCF \
        --native-pair-hmm-threads ${SLURM_CPUS_PER_TASK}
    echo "[${SAMPLE}] Step 9 complete — GVCF generated."

done

echo ""
echo "============================================"
echo "Pipeline complete: $(date)"
echo "============================================"
```
## To change the file name without moving  just to check or preview  
```
#!/bin/bash

DIR=/scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf
cd "$DIR" || exit 1

for f in Final_*_BR_Variant_raw.g.vcf*; do
    newname=$(echo "$f" | sed -E 's/Final_[A-Za-z0-9]+_384D_/Final_/')
    echo "$f  -->  $newname"
done
```
## Name change and mv the changed name to new 

```
#!/bin/bash

DIR=/scratch/sp66927/4_tea_vcf_triploid/3_gatk/7_final_gvcf
cd "$DIR" || exit 1

for f in Final_*_BR_Variant_raw.g.vcf*; do
    newname=$(echo "$f" | sed -E 's/Final_[A-Za-z0-9]+_384D_/Final_/')
    if [ "$f" != "$newname" ]; then
        mv -v "$f" "$newname"
    fi
done
```
# Important
```
#!/bin/bash
#SBATCH --job-name=bgzip_tabix
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/sp66927/tea_vcf/1_GATK/bgzip_tabix.%j.out
#SBATCH --error=/scratch/sp66927/tea_vcf/1_GATK/bgzip_tabix.%j.err

set -euo pipefail

ml SAMtools/1.21-GCC-13.3.0
ml  HTSlib/1.23.1-GCC-13.3.0   # provides bgzip/tabix if not bundled with samtools module — check with `ml spider HTSlib` if this fails

GVCFDIR=/scratch/sp66927/tea_vcf/1_GATK/9_final_gvcf   # <-- adjust to your actual gvcf directory

cd "$GVCFDIR"

for f in *.g.vcf; do
    echo "Compressing and indexing: $f"
    bgzip -c "$f" > "${f}.gz"
    tabix -p vcf "${f}.gz"
done

echo "All files compressed and indexed."
```
# For tetraploid 
```
#!/bin/bash
#SBATCH --job-name=bgzip_tabix
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/bgzip_tabix.%j.out
#SBATCH --error=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/bgzip_tabix.%j.err

set -euo pipefail

ml SAMtools/1.21-GCC-13.3.0
ml  HTSlib/1.23.1-GCC-13.3.0   # provides bgzip/tabix if not bundled with samtools module — check with `ml spider HTSlib` if this fails

GVCFDIR=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/7_final_gvcf   # <-- adjust to your actual gvcf directory

cd "$GVCFDIR"

for f in *.g.vcf; do
    echo "Compressing and indexing: $f"
    bgzip -c "$f" > "${f}.gz"
    tabix -p vcf "${f}.gz"
done

echo "All files compressed and indexed."
```
## teraploid 
```
A01_LL01 /scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/7_final_gvcf/Final_AACCTA_384D_A01_LL01_BR_Variant_raw.g.vcf.gz
E01_TGMTC_BL /scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/7_final_gvcf/Final_ATCCTG_384D_E01_TGMTCBL_BR_Variant_raw.g.vcf.gz
E03_BudyLee /scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/7_final_gvcf/ Final_TCGGCG_384D_E03_MSUBudyLee_BR_Variant_raw.g.vcf.gz
```
# Joint vcf for tetraploid
```
#!/bin/bash
#SBATCH --job-name=GenomicsDBImport
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/GenomicsDBImport.%j.out
#SBATCH --error=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/GenomicsDBImport.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk
REF=${GATKDIR}/2_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
SAMPLEMAP=${GATKDIR}/teraploid.txt
DBDIR=${GATKDIR}/8_genomicsdb
OUTDIR=${GATKDIR}/9_joint_vcf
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
    -O ${OUTDIR}/TetraploidTea_3_samples_raw.vcf

echo "Joint genotyping completed."
echo "Output: ${OUTDIR}/TetraploidTea_3_samples_raw.vcf"
```
## Merging Triploid tea 
```
#!/bin/bash
#SBATCH --job-name=GenomicsDBImportTrip
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/sp66927/4_tea_vcf_triploid/GenomicsDBImportTriploid.%j.out
#SBATCH --error=/scratch/sp66927/4_tea_vcf_triploid/GenomicsDBImportTriploid.%j.err

set -euo pipefail

GATKDIR=/scratch/sp66927/4_tea_vcf_triploid/3_gatk
REF=/scratch/sp66927/4_tea_vcf_triploid/2_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
SAMPLEMAP=${GATKDIR}/sample_triploid.txt
DBDIR=${GATKDIR}/8_genomicsdb
OUTDIR=${GATKDIR}/9_joint_vcf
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
    -O ${OUTDIR}/TriploidTea_12_samples_raw.vcf

echo "Joint genotyping completed."
echo "Output: ${OUTDIR}/TriploidTea_12_samples_raw.vcf"
```
## Merging three ploidy with bcf toools

```
#!/bin/bash
#SBATCH --job-name=bcf_merge
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/sp66927/5_Merge_VCF/bcf_merge.%j.out
#SBATCH --error=/scratch/sp66927/5_Merge_VCF/bcf_merge.%j.err

set -euo pipefail

# ============================================================
# Merge three ALREADY-GENOTYPED cohort VCFs (different samples,
# different ploidy) into one multi-sample VCF.
#   diploid    (81 samples, GT like 0/1)
#   triploid   (12 samples, GT like 0/0/1)
#   tetraploid ( 3 samples, GT like 0/0/1/1)
# ============================================================

# ---- EDIT THESE ----
OUTDIR=/scratch/sp66927/5_Merge_VCF
THREADS=4

DIP="/scratch/sp66927/tea_vcf/1_GATK/11_joint_vcf/DiploidTea_81_samples_raw.vcf"
TRI="/scratch/sp66927/4_tea_vcf_triploid/3_gatk/9_joint_vcf/TriploidTea_12_samples_raw.vcf"
TET="/scratch/sp66927/3_tea_vcf_tetraploid/3_gatk/9_joint_vcf/TetraploidTea_3_samples_raw.vcf"

MERGED="${OUTDIR}/Tea_96_samples_merged.vcf.gz"

# ------------------------------------------------------------
# Step 1: bcftools merge requires bgzipped + tabix-indexed input.
# If your files are already .vcf.gz with a .tbi, skip this loop.
# ------------------------------------------------------------
for VCF in "$DIP" "$TRI" "$TET"; do
    if [[ "$VCF" == *.vcf ]]; then
        echo ">>> compressing + indexing $(basename "$VCF")"
        bgzip -f --threads "$THREADS" "$VCF"          # makes ${VCF}.gz
        tabix -f -p vcf "${VCF}.gz"
    fi
done

# point at the .gz versions regardless of what was passed in
DIP="${DIP%.vcf}.vcf.gz"
TRI="${TRI%.vcf}.vcf.gz"
TET="${TET%.vcf}.vcf.gz"

# ------------------------------------------------------------
# Step 2: merge across samples (81 + 12 + 3 = 96 columns)
# ------------------------------------------------------------
echo ">>> merging cohorts"
bcftools merge \
    "$DIP" "$TRI" "$TET" \
    --threads "$THREADS" \
    -m all \
    -O z \
    -o "$MERGED"

tabix -f -p vcf "$MERGED"

# ------------------------------------------------------------
# Step 3: sanity checks
# ------------------------------------------------------------
echo ">>> sample count in merged VCF:"
bcftools query -l "$MERGED" | wc -l          # expect 96

echo ">>> variant count:"
bcftools index -n "$MERGED"

echo "Done. Output: $MERGED"
```
### Final Filter and hard filter

```
#!/bin/bash
#SBATCH --job-name=Final_SNP_Filtering
#SBATCH --partition=batch
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=96:00:00
#SBATCH --output=/scratch/sp66927/5_Merge_VCF/Final_SNP_Filtering.%j.out
#SBATCH --error=/scratch/sp66927/5_Merge_VCF/Final_SNP_Filtering.%j.err

set -euo pipefail

MERGEDIR=/scratch/sp66927/5_Merge_VCF
REF=/scratch/sp66927/3_tea_vcf_tetraploid/2_JGY_Hap_A_B/GWHGGGN00000000.1.genome.fasta
JOINTDIR=${MERGEDIR}/6_Joint_vcf
FINALDIR=${GATKDIR}/7_Final_Filtered_SNPs

mkdir -p $JOINTDIR $FINALDIR

ml GATK/4.6.0.0-GCCcore-13.2.0-Java-17
ml BCFtools/1.21-GCC-13.3.0

gatk SelectVariants \
    -R "$REF" \
    -V "$JOINTDIR/Tea_96_samples_merged.vcf.gz" \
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
    --exclude-filtered \
    -V "$FINALDIR/Tea_96_samples_final_SNP_filtered.vcf.gz" \
    -O "$FINALDIR/Tea_96_samples_final_SNP_PASS.vcf.gz"

bcftools view \
    -i 'F_MISSING<=0.3 && MAF>=0.05' \
    "$FINALDIR/Tea_96_samples_final_SNP_PASS.vcf.gz" \
    -Oz \
    -o "$FINALDIR/Tea_96_samples_MAF05_Missing50_Filtered.vcf.gz"
bcftools index "$FINALDIR/Tea_96_samples_MAF05_Missing50_Filtered.vcf.gz"

echo "===== PIPELINE FINISHED SUCCESSFULLY: $(date) ====="

```
