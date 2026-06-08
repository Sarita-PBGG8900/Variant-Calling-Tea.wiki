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