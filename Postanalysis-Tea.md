## Counting SNPs and sequence length, SNP density (MAC>=3, Missingness 20 and MAF 0.05)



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




## Same work
```
bcftools index -s /scratch/sp66927/10_post_analysis/1_all_vcfs/Tea_96_samples_MAC3_miss20_MAF05.vcf.gz
```
```
GWHGGGN00000001.1	249322082	7820
GWHGGGN00000002.1	215243028	6553
GWHGGGN00000003.1	215491043	5750
GWHGGGN00000004.1	224248746	6943
GWHGGGN00000005.1	197622088	6257
GWHGGGN00000006.1	204790769	5905
GWHGGGN00000007.1	272767622	5600
GWHGGGN00000008.1	197394880	5871
GWHGGGN00000009.1	188927521	4808
GWHGGGN00000010.1	172866976	4903
GWHGGGN00000011.1	143929369	3925
GWHGGGN00000012.1	160404184	5036
GWHGGGN00000013.1	156771692	3808
GWHGGGN00000014.1	171097944	4094
GWHGGGN00000015.1	137026877	4207
```
Prior to the removal of multiallelic variants, a total of **81,480 SNPs** were identified across **15 chromosomes**, spanning approximately **2.91 Gb** of the genome. The mean SNP density was **28.0 SNPs/Mb**, ranging from **20.5 to 31.7 SNPs/Mb** among chromosomes. After removing multiallelic sites and applying the final filtering criteria, **75,966 high-quality biallelic SNPs** were retained for downstream analyses.


# Removing multiallelic sites 
```
cd /scratch/sp66927/10_post_analysis/1_all_vcfs

bcftools view -m2 -M2 -v snps \
  Tea_96_samples_MAC3_miss20_MAF05.vcf.gz \
  -O z -o Tea_96_biallelic.vcf.gz

bcftools index -t Tea_96_biallelic.vcf.gz
bcftools view -H Tea_96_biallelic.vcf.gz | wc -l
```

```
bcftools index -s Tea_96_biallelic.vcf.gz \
  | awk '{len+=$2; snp+=$3} END{printf "%d SNPs across %s chromosomes, %.1f SNP/Mb\n", snp, NR, snp/(len/1e6)}'
```

```
GWHGGGN00000001.1       249.3 Mb        7311 SNPs       29.3 SNP/Mb
GWHGGGN00000002.1       215.2 Mb        6057 SNPs       28.1 SNP/Mb
GWHGGGN00000003.1       215.5 Mb        5364 SNPs       24.9 SNP/Mb
GWHGGGN00000004.1       224.2 Mb        6475 SNPs       28.9 SNP/Mb
GWHGGGN00000005.1       197.6 Mb        5810 SNPs       29.4 SNP/Mb
GWHGGGN00000006.1       204.8 Mb        5536 SNPs       27.0 SNP/Mb
GWHGGGN00000007.1       272.8 Mb        5210 SNPs       19.1 SNP/Mb
GWHGGGN00000008.1       197.4 Mb        5434 SNPs       27.5 SNP/Mb
GWHGGGN00000009.1       188.9 Mb        4499 SNPs       23.8 SNP/Mb
GWHGGGN00000010.1       172.9 Mb        4581 SNPs       26.5 SNP/Mb
GWHGGGN00000011.1       143.9 Mb        3673 SNPs       25.5 SNP/Mb
GWHGGGN00000012.1       160.4 Mb        4716 SNPs       29.4 SNP/Mb
GWHGGGN00000013.1       156.8 Mb        3567 SNPs       22.8 SNP/Mb
GWHGGGN00000014.1       171.1 Mb        3805 SNPs       22.2 SNP/Mb
GWHGGGN00000015.1       137.0 Mb        3928 SNPs       28.7 SNP/Mb

TOTAL   2.91 Gb 75966 SNPs      26.1 SNP/Mb
```
```
VCF=/scratch/sp66927/10_post_analysis/1_all_vcfs/Tea_96_biallelic.vcf.gz

bcftools view -v snps -m2 -M2 "$VCF" \
| bcftools query -f '%REF\t%ALT\n' \
| awk 'BEGIN{OFS="\t"}
length($1)==1 && length($2)==1 {
    r=toupper($1); a=toupper($2)
    p=(r<a) ? r"/"a : a"/"r
    c[p]++; n++
    if (p=="A/G" || p=="C/T") ts++; else tv++
}
END{
    printf "Transitions\t%d\t%.2f %%\n",   ts, 100*ts/n
    printf "Transversions\t%d\t%.2f %%\n", tv, 100*tv/n
    printf "Ts/Tv\t%.2f\n", ts/tv
    split("A/G C/T A/C A/T G/T C/G", k, " ")
    for (i=1; i<=6; i++) printf "%s\t%d\t%.2f %%\n", k[i], c[k[i]], 100*c[k[i]]/n
}' | tee Tea_96_TsTv_summary.txt

```
## SNP Summary
```
Transitions	57890	76.21 %
Transversions	18076	23.79 %
Ts/Tv	3.20
A/G	29001	38.18 %
C/T	28889	38.03 %
A/C	4737	6.24 %
A/T	4823	6.35 %
G/T	4862	6.40 %
C/G	3654	4.81 %
```
## 

A total of **75,966 biallelic SNPs** were identified across **15 chromosomes** , spanning approximately **2.91 Gb** of the genome.in **96 accessions** after filtering for a **minor allele frequency (MAF) ≥ 0.05**, **minor allele count (MAC) ≥ 3**, and **missingness ≤ 20%**. The filtered dataset had a **mean sequencing depth of 3.46×** and a **transition/transversion (Ts/Tv) ratio of 3.20**. The overall SNP density was approximately **26.1 SNPs per Mb**, corresponding to **one SNP every 38 kb**.

A total of 75,966 biallelic SNPs were identified across the 96 tea accessions. Transitions (57,890; 76.21%) greatly outnumbered transversions (18,076; 23.79%), giving a Ts/Tv ratio of 3.20. The two transition types occurred at nearly equal frequencies (A/G: 38.18%; C/T: 38.03%), while the four transversion types were much less common, with A/C (6.24%), A/T (6.35%) and G/T (6.40%) at similar levels and C/G the rarest (4.81%). The high Ts/Tv ratio indicates a strong transition bias and supports the reliability of the SNP calls.


## For LD prune and PCA
```
 ml PLINK/2.0.0-a.6.20-gfbf-2024a
```
```
#!/bin/bash
#SBATCH --job-name=ld_prune
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=/scratch/sp66927/10_post_analysis/3_ld_pca/%x.%j.out
#SBATCH --error=/scratch/sp66927/10_post_analysis/3_ld_pca/%x.%j.err
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --mail-type=END,FAIL


cd /scratch/sp66927/10_post_analysis/3_ld_pca

ml PLINK/2.0.0-a.6.20-gfbf-2024a

# 1. LD prune
plink2 --vcf Tea_96_biallelic.vcf.gz \
       --allow-extra-chr \
       --double-id \
       --set-missing-var-ids @:# \
       --indep-pairwise 50 10 0.2 \
       --out tea_prune

wc -l tea_prune.prune.in

# 2. PCA on the pruned set
plink2 --vcf Tea_96_biallelic.vcf.gz \
       --allow-extra-chr \
       --double-id \
       --set-missing-var-ids @:# \
       --extract tea_prune.prune.in \
       --pca 10 \
       --out tea_pca

awk 'NR>0{s+=$1; v[NR]=$1} END{for(i=1;i<=NR;i++) printf "PC%d\t%.2f%%\n", i, 100*v[i]/s}' tea_pca.eigenval
```
## after LD prune
```
PC1     17.41%
PC2     15.81%
PC3     12.46%
PC4     10.33%
PC5     9.89%
PC6     8.00%
PC7     7.22%
PC8     7.17%
PC9     5.92%
PC10    5.79%
```

<img width="1128" height="699" alt="pca_prune" src="https://github.com/user-attachments/assets/1f21e956-6c25-4125-a2c9-d9d998484f8c" />

## PCA summary in Nonprunned
```
PC1     21.38%
PC2     15.29%
PC3     13.02%
PC4     9.97%
PC5     9.36%
PC6     7.53%
PC7     6.50%
PC8     6.46%
PC9     5.36%
PC10    5.12%

```
# Plot 2 (PCA without LD prune)
<img width="1187" height="892" alt="Screenshot 2026-08-11 at 10 37 30 AM" src="https://github.com/user-attachments/assets/7f5621d2-4795-41e6-b1a6-a0417f424bec" />

## ADMIXTURE 
Are these 96 accessions genetically divided into distinct ancestry groups, and does each accession contain ancestry from more than one group.ADMIXTURE reports a cross-validation (CV) error for each K. Generally, the lowest CV error indicates the K that best explains the genetic structure without unnecessarily increasing model complexity.
```
module spider ADMIXTURE
 ml ADMIXTURE/1.3.0
PLINK/2.0.0-a.6.20-gfbf-2024a
```
```
#!/bin/bash
#SBATCH --job-name=admixture
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=8:00:00
#SBATCH --output=/scratch/sp66927/10_post_analysis/4_admixture/%x.%j.out
#SBATCH --error=/scratch/sp66927/10_post_analysis/4_admixture/%x.%j.err
#SBATCH --mail-user=sp66927@uga.edu
#SBATCH --mail-type=END,FAIL

set -euo pipefail

ml PLINK/2.0.0-a.6.20-gfbf-2024a
ml ADMIXTURE/1.3.0          # verify with: ml spider ADMIXTURE

INDIR=/scratch/sp66927/10_post_analysis/3_ld_pca
OUTDIR=/scratch/sp66927/10_post_analysis/4_admixture

mkdir -p "$OUTDIR"
cd "$OUTDIR"

# 1. convert pruned SNP set to plink binary
plink2 --vcf "$INDIR"/Tea_96_biallelic.vcf.gz \
       --threads 8 \
       --allow-extra-chr \
       --double-id \
       --set-missing-var-ids @:# \
       --extract "$INDIR"/tea_prune.prune.in \
       --make-bed \
       --out tea_admix

# 2. keep an unmodified copy, then renumber chromosomes for ADMIXTURE
cp tea_admix.bim tea_admix.bim.original
awk '{$1=NR; print}' OFS='\t' tea_admix.bim.original > tea_admix.bim

# 3. run ADMIXTURE across K
for K in 1 2 3 4 5 6 7 8 9 10; do
  echo "=== running K=$K ==="
  admixture --cv -j8 tea_admix.bed $K | tee log${K}.out
done

# 4. collect cross-validation errors
echo ""
echo "=== CV errors (lowest = best K) ==="
grep -h "CV error" log*.out | sort -t'=' -k2 -n
grep -h "CV error" log*.out > cv_errors.txt
```
```
CV error (K=1): 0.70322
CV error (K=10): 0.90905
CV error (K=2): 0.70202
** CV error (K=3): 0.69049 **
CV error (K=4): 0.70860
CV error (K=5): 0.73264
CV error (K=6): 0.77787
CV error (K=7): 0.78537
CV error (K=8): 0.83189
CV error (K=9): 0.87764
```
## Rstudio
```
setwd("/Users/ugawoody/Desktop/pca")   # scp the .Q and .fam files down first

q3  <- read.table("tea_admix.3.Q")
fam <- read.table("tea_admix.fam")
rownames(q3) <- fam$V2

ord <- order(q3$V1, q3$V2, q3$V3)   # sort by ancestry for a cleaner barplot

pdf("admixture_K3.pdf", width=14, height=6)
par(mar=c(9,4,2,1))
barplot(t(as.matrix(q3[ord,])), col=c("#0000FF","FF0000","FFA500"),
        border=NA, space=0, las=2, cex.names=0.5,
        ylab="Ancestry proportion", names.arg=rownames(q3)[ord])
dev.off()
```
## Output
<img width="1205" height="476" alt="Screenshot 2026-08-11 at 12 32 31 PM" src="https://github.com/user-attachments/assets/700c674b-d4f1-436e-8805-e4fccc5bf870" />

## Cross validation (CV)
```
cv <- data.frame(K=1:10, error=c(0.70322,0.70202,0.69049,0.70860,0.73264,
                                 0.77787,0.78537,0.83189,0.87764,0.90905))
plot(cv$K, cv$error, type="b", pch=19, col="steelblue",
     xlab="K", ylab="Cross-validation error")
points(3, 0.69049, pch=19, col="red", cex=1.5)
```
<img width="1056" height="815" alt="Screenshot 2026-08-11 at 12 35 47 PM" src="https://github.com/user-attachments/assets/fa17d26b-3eb1-4147-9f62-fc20ea278a34" />

## PCA after admixture
<img width="1053" height="805" alt="Screenshot 2026-08-11 at 12 43 05 PM" src="https://github.com/user-attachments/assets/4f8a983b-148f-4cc5-9f28-b82b0852470f" />
```


## Amixture (currently update sept 1)
```
## ADMIXTURE BAR PLOT (K = 3) — styled to match the STRUCTURE K=3 figure
## Input : tea_admix.3.Q, tea_admix.fam   (96-sample set)
##         popmap.txt  (only needed if GROUP_BY = "region")
## Output: Figure_ADMIXTURE_K3.pdf / .png + assignment table
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/2_admixture")

library(ggplot2)
library(dplyr)
library(tidyr)

## ---- Settings --------------------------------------------------------------
Q_FILE   <- "tea_admix.3.Q"
FAM_FILE <- "tea_admix.fam"
GROUP_BY <- "cluster"        # "cluster" or "region"
K        <- 3
STRIP_WELL <- TRUE           # drop the A01_ style plate prefix from labels

## ---- 1. Read Q values and sample names -------------------------------------
Q <- read.table(Q_FILE)
colnames(Q) <- paste0("Cluster", 1:K)

fam <- read.table(FAM_FILE)
stopifnot(nrow(Q) == nrow(fam))
Q$sample <- fam$V2

if (STRIP_WELL) Q$sample <- sub("^[A-H][0-9]{2}_", "", Q$sample)

## ---- 2. Assign each accession to its majority cluster ----------------------
qcols <- paste0("Cluster", 1:K)
Q$assignment <- apply(Q[, qcols], 1, function(x) names(x)[which.max(x)])
Q$maxQ       <- apply(Q[, qcols], 1, max)

cat("\n===== Accessions per cluster =====\n")
print(table(Q$assignment))

## ---- 3. Grouping used to order the bars ------------------------------------
if (GROUP_BY == "region") {
  popmap  <- read.table("popmap.txt", col.names = c("sample", "pop", "region"))
  key     <- if (STRIP_WELL) sub("^[A-H][0-9]{2}_", "", popmap$sample) else popmap$sample
  Q$group <- popmap$region[match(Q$sample, key)]
  stopifnot(!any(is.na(Q$group)))
} else {
  Q$group <- Q$assignment
}

## ---- 4. Order: by group, then by ancestry within group ---------------------
Q_ord <- Q %>%
  arrange(group, desc(maxQ)) %>%
  mutate(sample = factor(sample, levels = unique(sample)))

Q_long <- Q_ord %>%
  pivot_longer(all_of(qcols), names_to = "cluster", values_to = "ancestry")

## ---- 5. Plot ---------------------------------------------------------------
pal <- c("Cluster1" = "#0000FF",     # blue
         "Cluster2" = "#FFA500",     # orange
         "Cluster3" = "#FF0000")     # red

p <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Ancestry proportion (Q)", fill = NULL) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 4.5, vjust = 0.5,
                                    hjust = 1, face = "bold"),
    axis.title.y     = element_text(face = "bold", size = 14),
    axis.text.y      = element_text(face = "bold", size = 11, color = "black"),
    strip.text       = element_blank(),
    strip.background = element_blank(),
    legend.text      = element_text(face = "bold", size = 11),
    panel.spacing    = unit(0, "lines"),
    panel.grid       = element_blank()
  )

print(p)

ggsave("Figure_ADMIXTURE_K3.pdf", p, width = 16, height = 4.5)
ggsave("Figure_ADMIXTURE_K3.png", p, width = 16, height = 4.5, dpi = 600)

## ---- 6. Export assignments and compare with region -------------------------
out <- Q[, c("sample", qcols, "assignment", "maxQ")]
out <- out[order(out$assignment, -out$maxQ), ]
write.csv(out, "ADMIXTURE_K3_assignments.csv", row.names = FALSE)

if (file.exists("popmap.txt")) {
  popmap <- read.table("popmap.txt", col.names = c("sample", "pop", "region"))
  key    <- if (STRIP_WELL) sub("^[A-H][0-9]{2}_", "", popmap$sample) else popmap$sample
  reg    <- popmap$region[match(out$sample, key)]
  cat("\n===== Cluster x Region =====\n")
  print(table(Cluster = out$assignment, Region = reg))
}

cat("\nSaved: Figure_ADMIXTURE_K3.pdf / .png and ADMIXTURE_K3_assignments.csv\n")
```

## Prior admixed
```
table(Cluster = out$assignment, Region = reg)
          Region
Cluster    Caucasus EastAsia SouthAsia USA
  Cluster1        8       10        14  11
  Cluster2        0        0         1   9
  Cluster3        0       21         5  17
```

```
Admixed Cluster1 Cluster2 Cluster3 
      32       27        9       28 

  Region
Cluster    Caucasus EastAsia SouthAsia USA
  Admixed         3       17         3   9
  Cluster1        5        2        12   8
  Cluster2        0        0         1   8
  Cluster3        0       12         4  12
> table(Cluster = out$assignment, Country = out$country)
          Country
Cluster    Assam_hybrid China Georgia India Japan Korea Nepal Russia Taiwan USA_AL USA_GA USA_LA USA_SC
  Admixed             0     7       0     3     6     4     0      3      0      1      3      1      4
  Cluster1            0     0       5     3     1     0     9      0      1      0      6      0      2
  Cluster2            1     0       0     0     0     0     0      0      0      0      8      0      0
  Cluster3            2     4       0     2     8     0     0      0      0      0      1      1     10
```

### Result
```
out[out$assignment == "Cluster1", ]
out[out$assignment == "Cluster2", ]
out[out$assignment == "Cluster3", ]
out[out$assignment == "Admixed", ]
```
```
       fullname    region country Cluster1 Cluster2 Cluster3 assignment     maxQ
5        A05_BC01TF SouthAsia   Nepal 0.999980 0.000010 0.000010   Cluster1 0.999980
11       A11_Vmed08       USA  USA_SC 0.999980 0.000010 0.000010   Cluster1 0.999980
17   B05_BC02Purple SouthAsia   Nepal 0.999980 0.000010 0.000010   Cluster1 0.999980
18    B06_India1202 SouthAsia   India 0.999980 0.000010 0.000010   Cluster1 0.999980
22       B10_Vmed02       USA  USA_GA 0.999980 0.000010 0.000010   Cluster1 0.999980
32         C08_Rog2  Caucasus Georgia 0.999980 0.000010 0.000010   Cluster1 0.999980
34       C10_Vmed03       USA  USA_GA 0.999980 0.000010 0.000010   Cluster1 0.999980
39     D03_ChiaTsao  EastAsia  Taiwan 0.999980 0.000010 0.000010   Cluster1 0.999980
40       D04_Ilam05 SouthAsia   Nepal 0.999980 0.000010 0.000010   Cluster1 0.999980
46       D10_Vmed04       USA  USA_GA 0.999980 0.000010 0.000010   Cluster1 0.999980
53      E05_India05 SouthAsia   India 0.999980 0.000010 0.000010   Cluster1 0.999980
56         E08_Rog5  Caucasus Georgia 0.999980 0.000010 0.000010   Cluster1 0.999980
58       E10_Vmed05       USA  USA_GA 0.999980 0.000010 0.000010   Cluster1 0.999980
60     E12_Bulldog1       USA  USA_SC 0.999980 0.000010 0.000010   Cluster1 0.999980
64       F04_Ilam22 SouthAsia   Nepal 0.999980 0.000010 0.000010   Cluster1 0.999980
68         F08_Rog6  Caucasus Georgia 0.999980 0.000010 0.000010   Cluster1 0.999980
73       G01_Hawaii  EastAsia   Japan 0.999980 0.000010 0.000010   Cluster1 0.999980
82       G10_Vmed06       USA  USA_GA 0.999980 0.000010 0.000010   Cluster1 0.999980
88       H04_Ilam06 SouthAsia   Nepal 0.999980 0.000010 0.000010   Cluster1 0.999980
89      H05_India09 SouthAsia   India 0.999980 0.000010 0.000010   Cluster1 0.999980
94       H10_Vmed07       USA  USA_GA 0.999980 0.000010 0.000010   Cluster1 0.999980
20         B08_Rog1  Caucasus Georgia 0.999977 0.000013 0.000010   Cluster1 0.999977
52       E04_Ilam02 SouthAsia   Nepal 0.996263 0.003727 0.000010   Cluster1 0.996263
29 C05_LowlandNepal SouthAsia   Nepal 0.992931 0.007059 0.000010   Cluster1 0.992931
76       G04_Ilam03 SouthAsia   Nepal 0.980047 0.019943 0.000010   Cluster1 0.980047
44         D08_Rog3  Caucasus Georgia 0.975656 0.024334 0.000010   Cluster1 0.975656
28       C04_IlamTF SouthAsia   Nepal 0.815152 0.050261 0.134587   Cluster1 0.815152
```
```
fullname    region      country Cluster1 Cluster2 Cluster3 assignment    maxQ
8  A08_AssamTF SouthAsia Assam_hybrid    1e-05  0.99998    1e-05   Cluster2 0.99998
9      A09_VMM       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
21    B09_VM02       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
33    C09_VM03       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
45    D09_VM04       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
57    E09_VM05       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
69    F09_VM06       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
81    G09_VM07       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
93    H09_VM08       USA       USA_GA    1e-05  0.99998    1e-05   Cluster2 0.99998
```

```
fullname    region      country Cluster1 Cluster2 Cluster3 assignment     maxQ
1        A01_LL01  EastAsia        Japan 0.000010 0.000010 0.999980   Cluster3 0.999980
12    A12_UGA52MP       USA       USA_SC 0.000010 0.000010 0.999980   Cluster3 0.999980
13       B01_LL02  EastAsia        Japan 0.000010 0.000010 0.999980   Cluster3 0.999980
24    B12_UGA68MP       USA       USA_SC 0.000010 0.000010 0.999980   Cluster3 0.999980
25       C01_LL03  EastAsia        Japan 0.000010 0.000010 0.999980   Cluster3 0.999980
35      C11_FRS02       USA       USA_SC 0.000010 0.000010 0.999980   Cluster3 0.999980
36    C12_UGA90EF       USA       USA_SC 0.000010 0.000010 0.999980   Cluster3 0.999980
37 D01_Tetraploid  EastAsia        Japan 0.000010 0.000010 0.999980   Cluster3 0.999980
42  D06_DaveFave1  EastAsia        China 0.000010 0.000010 0.999980   Cluster3 0.999980
43      D07_FRS01  EastAsia        China 0.000010 0.000010 0.999980   Cluster3 0.999980
47      D11_FRS04       USA       USA_SC 0.000010 0.000010 0.999980   Cluster3 0.999980
49    E01_TGMTCBL  EastAsia        Japan 0.000010 0.000010 0.999980   Cluster3 0.999980
51    E03_BudyLee       USA       USA_LA 0.000010 0.000010 0.999980   Cluster3 0.999980
54  E06_DaveFave2  EastAsia        China 0.000010 0.000010 0.999980   Cluster3 0.999980
55   E07_YunnanER  EastAsia        China 0.000010 0.000010 0.999980   Cluster3 0.999980
59    E11_UGA19EF       USA       USA_SC 0.000010 0.000010 0.999980   Cluster3 0.999980
61    F01_Bigleaf  EastAsia        Japan 0.000010 0.000010 0.999980   Cluster3 0.999980
77    G05_India08 SouthAsia        India 0.000010 0.000010 0.999980   Cluster3 0.999980
48    D12_UGA90TF       USA       USA_SC 0.000010 0.005593 0.994397   Cluster3 0.994397
91    H07_AssamST SouthAsia Assam_hybrid 0.000010 0.013983 0.986007   Cluster3 0.986007
79    G07_AssamBT SouthAsia Assam_hybrid 0.000010 0.021570 0.978420   Cluster3 0.978420
26      C02_Rosea  EastAsia        Japan 0.000010 0.025803 0.974187   Cluster3 0.974187
71    F11_UGA19TF       USA       USA_SC 0.029658 0.036816 0.933526   Cluster3 0.933526
95    H11_UGA47MP       USA       USA_SC 0.095667 0.000010 0.904323   Cluster3 0.904323
80    G08_UGAbgYL       USA       USA_GA 0.068327 0.052857 0.878816   Cluster3 0.878816
41    D05_India04 SouthAsia        India 0.149032 0.000010 0.850958   Cluster3 0.850958
23      B11_SLR02       USA       USA_SC 0.160444 0.000010 0.839546   Cluster3 0.839546
50    E02_RoseaER  EastAsia        Japan 0.187989 0.000010 0.812001   Cluster3 0.812001
```

```
fullname    region country Cluster1 Cluster2 Cluster3 assignment     maxQ
67   F07_YunnanSJ  EastAsia   China 0.204026 0.000010 0.795964    Admixed 0.795964
74   G02_Yabukita  EastAsia   Japan 0.193440 0.012130 0.794431    Admixed 0.794431
16     B04_SochiN  Caucasus  Russia 0.793090 0.026790 0.180120    Admixed 0.793090
30    C06_India13 SouthAsia   India 0.786988 0.069362 0.143650    Admixed 0.786988
83    G11_UGA46MP       USA  USA_SC 0.184700 0.032248 0.783052    Admixed 0.783052
6     A06_India11 SouthAsia   India 0.770092 0.000010 0.229898    Admixed 0.770092
72    F12_UGA02EF       USA  USA_SC 0.233445 0.000010 0.766545    Admixed 0.766545
14    B02_TGMTCSL  EastAsia   Japan 0.112929 0.135218 0.751852    Admixed 0.751852
84    G12_UGA04EF       USA  USA_SC 0.259019 0.000010 0.740971    Admixed 0.740971
66  F06_DaveFave3  EastAsia   China 0.739949 0.043047 0.217004    Admixed 0.739949
78       G06_MSUS  EastAsia   China 0.739057 0.043953 0.216991    Admixed 0.739057
85  H01_SmallLeaf  EastAsia   Japan 0.120543 0.141277 0.738180    Admixed 0.738180
87 H03_SuperSochi  Caucasus  Russia 0.735349 0.004566 0.260085    Admixed 0.735349
70     F10_Vmed55       USA  USA_GA 0.647488 0.000010 0.352502    Admixed 0.647488
27   C03_Korean02  EastAsia   Korea 0.300810 0.061428 0.637762    Admixed 0.637762
2  A02_JasonOlong  EastAsia   Japan 0.636655 0.095517 0.267828    Admixed 0.636655
7     A07_MSUBeau  EastAsia   China 0.205866 0.175148 0.618987    Admixed 0.618987
90      H06_MSUSL  EastAsia   China 0.616070 0.045915 0.338014    Admixed 0.616070
86  H02_Gangwondo  EastAsia   Korea 0.362135 0.035901 0.601964    Admixed 0.601964
4     A04_SochiSA  Caucasus  Russia 0.574554 0.031483 0.393963    Admixed 0.574554
65    F05_India06 SouthAsia   India 0.396099 0.038872 0.565029    Admixed 0.565029
10     A10_Vmed01       USA  USA_GA 0.559602 0.000010 0.440388    Admixed 0.559602
62     F02_Yutaka  EastAsia   Japan 0.426246 0.015941 0.557813    Admixed 0.557813
75  G03_FairhopeS       USA  USA_AL 0.553321 0.090351 0.356328    Admixed 0.553321
3   A03_KoreanTri  EastAsia   Korea 0.551172 0.132443 0.316385    Admixed 0.551172
63  F03_CarolinaE       USA  USA_LA 0.320894 0.129842 0.549263    Admixed 0.549263
38    D02_Rosea02  EastAsia   Japan 0.452507 0.002342 0.545150    Admixed 0.545150
31   C07_MSClone2  EastAsia   China 0.515043 0.176945 0.308012    Admixed 0.515043
15   B03_Korean01  EastAsia   Korea 0.484483 0.125633 0.389884    Admixed 0.484483
92    H08_UGAbgTF       USA  USA_GA 0.366620 0.476324 0.157057    Admixed 0.476324
19   B07_MSClone1  EastAsia   China 0.473760 0.168105 0.358135    Admixed 0.473760
96    H12_UGA06EF       USA  USA_SC 0.388645 0.203105 0.408250    Admixed 0.408250
```
## Admixture R Studio Code 
```
## ---- Admixed category (Q < 0.8 = admixed) ---------------------------------
THRESH <- 0.8

Q$assignment <- ifelse(Q$maxQ >= THRESH,
                       apply(Q[, qcols], 1, function(x) names(x)[which.max(x)]),
                       "Admixed")

cat("\n===== Accessions per group (threshold", THRESH, ") =====\n")
print(table(Q$assignment))
sum(is.na(reg))                       # should be 0
head(data.frame(sample = out$sample, region = reg), 15)
table(Cluster = Q$assignment, Region = reg)
table(Cluster = out$assignment, Region = reg)

THRESH <- 0.8
Q$maxQ       <- apply(Q[, qcols], 1, max)
Q$assignment <- ifelse(Q$maxQ >= THRESH,
                       apply(Q[, qcols], 1, function(x) names(x)[which.max(x)]),
                       "Admixed")

popmap   <- read.table("popmap.txt", col.names = c("sample","pop","region"))
fam      <- read.table("tea_admix.fam")
Q$fullname <- fam$V2
Q$region   <- popmap$region[match(Q$fullname, popmap$sample)]
Q$country  <- popmap$pop[match(Q$fullname, popmap$sample)]
stopifnot(!any(is.na(Q$region)))

out <- Q[order(Q$assignment, -Q$maxQ),
         c("fullname", "region", "country", qcols, "assignment", "maxQ")]

table(Cluster = out$assignment, Region = out$region)
table(Cluster = out$assignment, Country = out$country)

write.csv(out, "ADMIXTURE_K3_assignments.csv", row.names = FALSE)

split(out$fullname, out$assignment)
```

```
Q$group <- Q$assignment    
Q_ord <- Q %>%
  arrange(group, desc(maxQ)) %>%
  mutate(sample = factor(fullname, levels = unique(fullname)))
Q_long <- Q_ord %>%
  pivot_longer(all_of(qcols), names_to = "cluster", values_to = "ancestry")

    
# ---- 5. Plot ---------------------------------------------------------------
pal <- c("Cluster1" = "#0000FF",     # blue
         "Cluster2" = "#FFA500",     # orange
         "Cluster3" = "#FF0000")     # red

p1 <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  facet_grid(~ group, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Ancestry proportion (Q)", fill = NULL) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 4.5, vjust = 0.5,
                                    hjust = 1, face = "bold"),
    axis.title.y     = element_text(face = "bold", size = 14),
    axis.text.y      = element_text(face = "bold", size = 11, color = "black"),
    strip.text       = element_blank(),
    strip.background = element_blank(),
    legend.text      = element_text(face = "bold", size = 11),
    panel.spacing    = unit(0, "lines"),
    panel.grid       = element_blank()
  )

print(p1)

ggsave("Figure_ADMIXTURE1_K3.pdf", p1, width = 16, height = 4.5)
ggsave("Figure_ADMIXTURE1_K3.png", p1, width = 16, height = 4.5, dpi = 600)
```



## PCA with final LD prune ( my presentation included)

```
## ===========================================================================
## PCA PLOT — PC1 vs PC2, colored by region, four quadrants, no sample names
## Input : tea_pca.eigenvec + tea_pca.eigenval + popmap.txt
## Output: Figure_PCA_region.pdf / .png
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/PCA")

library(ggplot2)

## ---- Settings --------------------------------------------------------------
ELLIPSE      <- FALSE      # TRUE = draw 95% ellipses, FALSE = points only
LEGEND_TITLE <- "Region"   # e.g. "Region", "Population", "Origin"

## ---- 1. Read PCA output ----------------------------------------------------
pca <- read.table("tea_pca.eigenvec", comment.char = "")
if (grepl("^#", pca[1, 1])) pca <- pca[-1, ]          # drop plink2 header line
colnames(pca) <- c("FID", "sample", paste0("PC", 1:(ncol(pca) - 2)))
for (i in 3:ncol(pca)) pca[[i]] <- as.numeric(pca[[i]])

eig <- scan("tea_pca.eigenval")
v   <- round(100 * eig / sum(eig), 1)

## ---- 2. Attach region ------------------------------------------------------
popmap <- read.table("popmap.txt", col.names = c("sample", "pop", "region"))
pca$region <- factor(popmap$region[match(pca$sample, popmap$sample)])
stopifnot(!any(is.na(pca$region)))                    # stops if names mismatch

pal <- c("Caucasus"  = "#FF0000",   # red
         "EastAsia"  = "#0000FF",   # blue
         "SouthAsia" = "#00FF00",   # green
         "USA"       = "#FFA500")   # orange

## ---- 3. Plot ---------------------------------------------------------------
p <- ggplot(pca, aes(PC1, PC2, color = region)) +
  geom_hline(yintercept = 0, linewidth = 0.6, color = "grey35") +
  geom_vline(xintercept = 0, linewidth = 0.6, color = "grey35") +
  {if (ELLIPSE) stat_ellipse(aes(group = region), type = "norm",
                             level = 0.95, linewidth = 0.9)} +
  geom_point(size = 3.2, alpha = 0.9) +
  scale_color_manual(values = pal) +
  labs(x     = paste0("PC1 (", v[1], "%)"),
       y     = paste0("PC2 (", v[2], "%)"),
       color = LEGEND_TITLE) +
  theme_bw(base_size = 14) +
  theme(
    axis.title           = element_text(face = "bold", size = 15),
    axis.text            = element_text(face = "bold", size = 12, color = "black"),
    legend.title         = element_text(face = "bold", size = 13),
    legend.text          = element_text(face = "bold", size = 12),
    legend.position      = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background    = element_rect(fill = alpha("white", 0.7), color = NA),
    panel.grid.minor     = element_blank(),
    panel.border         = element_rect(color = "black", linewidth = 0.9)
  )

print(p)

ggsave("Figure_PCA_region.pdf", p, width = 8, height = 6.5)
ggsave("Figure_PCA_region.png", p, width = 8, height = 6.5, dpi = 600)

cat("Saved: Figure_PCA_region.pdf / .png\n")

## ---- 4. Variance explained -------------------------------------------------
cat("\nVariance explained (%):\n")
print(setNames(v[1:min(10, length(v))], paste0("PC", 1:min(10, length(v)))))
```
```
 PC1  PC2  PC3  PC4  PC5  PC6  PC7  PC8  PC9 PC10 
17.4 15.8 12.5 10.3  9.9  8.0  7.2  7.2  5.9  5.8 
```
## R-code for STRUCTURE (k=3)
```
setwd("/Users/ugawoody/Desktop/pca/1_Structure/with_k_3")
list.files()
Q_FILE   <- "ClumppIndFile.output"   # <- CLUMPAK merged Q file for K=3
FAM_FILE <- "data_str.fam"
GROUP_BY <- "cluster"                # "cluster" = group by assigned cluster
# "region"  = group by geographic region
K        <- 3
## ---- 1. Read the Q values --------------------------------------------------
## CLUMPP output columns: index, index, (:), pop, then the K ancestry columns.
## We take the LAST K numeric columns, which is robust to format differences.
raw <- read.table(Q_FILE, stringsAsFactors = FALSE)
num <- raw[, sapply(raw, is.numeric), drop = FALSE]
Q   <- num[, (ncol(num) - K + 1):ncol(num), drop = FALSE]
colnames(Q) <- paste0("Cluster", 1:K)

fam <- read.table(FAM_FILE)
stopifnot(nrow(Q) == nrow(fam))      # stops if the files don't line up
Q$sample <- fam$V2
## ---- 2. Assign each individual to its majority cluster ---------------------
qcols <- paste0("Cluster", 1:K)
Q$assignment <- apply(Q[, qcols], 1, function(x) names(x)[which.max(x)])
Q$maxQ       <- apply(Q[, qcols], 1, max)

cat("\n===== Individuals per cluster =====\n")
print(table(Q$assignment))
## ---- 3. Choose the grouping used to order the bars -------------------------
if (GROUP_BY == "region") {
  popmap  <- read.table("popmap.txt", col.names = c("sample","pop","region"))
  Q$group <- popmap$region[match(Q$sample, popmap$sample)]
  stopifnot(!any(is.na(Q$group)))
} else {
  Q$group <- Q$assignment
}
## ---- 4. Order: by group, then by ancestry within group ---------------------
Q_ord <- Q %>%
  arrange(group, desc(maxQ)) %>%
  mutate(sample = factor(sample, levels = unique(sample)))

Q_long <- Q_ord %>%
  pivot_longer(all_of(qcols), names_to = "cluster", values_to = "ancestry")


## ---- 5. Plot ---------------------------------------------------------------
pal <- c("Cluster1" = "#0000FF",  #blue    
         "Cluster2" = "#FF0000",  #red
         "Cluster3" = "#FFA500")  #orange

p1 <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Membership coefficient (Q)", fill = NULL) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 4,face = "bold", vjust = 0.5, hjust = 1),      # no sample names
    axis.title.y     = element_text(face = "bold", size = 10),
    axis.text.y      = element_text(face = "bold", size = 9, color = "black"),
    strip.text       = element_blank(),
    strip.background = element_rect(fill = "grey92", color = "black"),
    legend.text      = element_text(face = "bold", size = 9),
    panel.spacing    = unit(0, "lines"),
    panel.grid       = element_blank()
  )

print(p1)

ggsave("1Figure_STRUCTURE_K3.pdf", p1, width = 12, height = 4)
ggsave("1Figure_STRUCTURE_K3.png", p1, width = 12, height = 4, dpi = 600)

cat("\nSaved: 1Figure_STRUCTURE_K3.pdf / .png\n")
## ---- Export cluster assignments -------------------------------------------
out <- Q[, c("sample", qcols, "assignment", "maxQ")]
out <- out[order(out$assignment, -out$maxQ), ]

write.csv(out, "STRUCTURE_K3_assignments.csv", row.names = FALSE)

cat("\n===== Accessions per cluster =====\n")
print(table(out$assignment))


split(out$sample, out$assignment)


popmap <- read.table("popmap.txt", col.names = c("sample","pop","region"))
out$region  <- popmap$region[match(out$sample, popmap$sample)]
out$country <- popmap$pop[match(out$sample, popmap$sample)]
write.csv(out, "STRUCTURE_K3_assignments.csv", row.names = FALSE)

table(out$region, out$assignment)     # cross-tab: region x cluster
```
```
          Cluster1 Cluster2 Cluster3
  Caucasus         8        0        0
  EastAsia        11       20        0
  SouthAsia       15        4        1
  USA             13       16        8

Cluster1 Cluster2 Cluster3 
      47       40        9 
> split(out$sample, out$assignment)
$Cluster1
 [1] "B10_Vmed02"       "C10_Vmed03"       "D10_Vmed04"       "E10_Vmed05"       "A11_Vmed08"       "B05_BC02Purple"   "H10_Vmed07"       "E04_Ilam02"       "G10_Vmed06"      
[10] "E12_Bulldog1"     "F04_Ilam22"       "H04_Ilam06"       "D04_Ilam05"       "B06_India1202"    "E05_India05"      "F08_Rog6"         "D03_ChiaTsao"     "C08_Rog2"        
[19] "G04_Ilam03"       "G01_Hawaii"       "H05_India09"      "D08_Rog3"         "B08_Rog1"         "E08_Rog5"         "C05_LowlandNepal" "A05_BC01TF"       "C06_India13"     
[28] "H03_SuperSochi"   "G06_MSUS"         "C04_IlamTF"       "B04_SochiN"       "A06_India11"      "F06_DaveFave3"    "F10_Vmed55"       "H06_MSUSL"        "C07_MSClone2"    
[37] "A02_JasonOlong"   "B07_MSClone1"     "A04_SochiSA"      "A10_Vmed01"       "A03_KoreanTri"    "F05_India06"      "B03_Korean01"     "E02_RoseaER"      "G03_FairhopeS"   
[46] "H12_UGA06EF"      "H08_UGAbgTF"     

$Cluster2
 [1] "C01_LL03"       "D11_FRS04"      "E03_BudyLee"    "A01_LL01"       "E01_TGMTCBL"    "B01_LL02"       "C12_UGA90EF"    "F01_Bigleaf"    "D12_UGA90TF"    "C11_FRS02"      "D07_FRS01"     
[12] "A12_UGA52MP"    "G07_AssamBT"    "H07_AssamST"    "E06_DaveFave2"  "E11_UGA19EF"    "C02_Rosea"      "F11_UGA19TF"    "B12_UGA68MP"    "D06_DaveFave1"  "D01_Tetraploid" "G08_UGAbgYL"   
[23] "E07_YunnanER"   "G02_Yabukita"   "H11_UGA47MP"    "D05_India04"    "G05_India08"    "H01_SmallLeaf"  "G11_UGA46MP"    "B02_TGMTCSL"    "B11_SLR02"      "G12_UGA04EF"    "C03_Korean02"  
[34] "F12_UGA02EF"    "A07_MSUBeau"    "H02_Gangwondo"  "F03_CarolinaE"  "D02_Rosea02"    "F02_Yutaka"     "F07_YunnanSJ"  

$Cluster3
[1] "A09_VMM"     "B09_VM02"    "C09_VM03"    "D09_VM04"    "E09_VM05"    "F09_VM06"    "G09_VM07"    "H09_VM08"    "A08_AssamTF"


> split(out$region, out$assignment)
$Cluster1
 [1] "USA"       "USA"       "USA"       "USA"       "USA"       "SouthAsia" "USA"       "SouthAsia" "USA"       "USA"       "SouthAsia" "SouthAsia" "SouthAsia" "SouthAsia" "SouthAsia"
[16] "Caucasus"  "EastAsia"  "Caucasus"  "SouthAsia" "EastAsia"  "SouthAsia" "Caucasus"  "Caucasus"  "Caucasus"  "SouthAsia" "SouthAsia" "SouthAsia" "Caucasus"  "EastAsia"  "SouthAsia"
[31] "Caucasus"  "SouthAsia" "EastAsia"  "USA"       "EastAsia"  "EastAsia"  "EastAsia"  "EastAsia"  "Caucasus"  "USA"       "EastAsia"  "SouthAsia" "EastAsia"  "EastAsia"  "USA"      
[46] "USA"       "USA"      

$Cluster2
 [1] "EastAsia"  "USA"       "USA"       "EastAsia"  "EastAsia"  "EastAsia"  "USA"       "EastAsia"  "USA"       "USA"       "EastAsia"  "USA"       "SouthAsia" "SouthAsia" "EastAsia" 
[16] "USA"       "EastAsia"  "USA"       "USA"       "EastAsia"  "EastAsia"  "USA"       "EastAsia"  "EastAsia"  "USA"       "SouthAsia" "SouthAsia" "EastAsia"  "USA"       "EastAsia" 
[31] "USA"       "USA"       "EastAsia"  "USA"       "EastAsia"  "EastAsia"  "USA"       "EastAsia"  "EastAsia"  "EastAsia" 

$Cluster3
[1] "USA"       "USA"       "USA"       "USA"       "USA"       "USA"       "USA"       "USA"       "SouthAsia"
```
## k=2
```
setwd("/Users/ugawoody/Desktop/pca/1_Structure")
list.files()
library(ggplot2)
library(dplyr)
library(tidyr)
Q_FILE   <- "ClumppIndFile.output"   # <- CLUMPAK merged Q file for K=2
FAM_FILE <- "data_str.fam"
GROUP_BY <- "cluster"                # "cluster" = group by assigned cluster
# "region"  = group by geographic region
K        <- 2
## ---- 1. Read the Q values --------------------------------------------------
## CLUMPP output columns: index, index, (:), pop, then the K ancestry columns.
## We take the LAST K numeric columns, which is robust to format differences.
raw <- read.table(Q_FILE, stringsAsFactors = FALSE)
num <- raw[, sapply(raw, is.numeric), drop = FALSE]
Q   <- num[, (ncol(num) - K + 1):ncol(num), drop = FALSE]
colnames(Q) <- paste0("Cluster", 1:K)

fam <- read.table(FAM_FILE)
stopifnot(nrow(Q) == nrow(fam))      # stops if the files don't line up
Q$sample <- fam$V2
## ---- 2. Assign each individual to its majority cluster ---------------------
qcols <- paste0("Cluster", 1:K)
Q$assignment <- apply(Q[, qcols], 1, function(x) names(x)[which.max(x)])
Q$maxQ       <- apply(Q[, qcols], 1, max)

cat("\n===== Individuals per cluster =====\n")
print(table(Q$assignment))
## ---- 3. Choose the grouping used to order the bars -------------------------
if (GROUP_BY == "region") {
  popmap  <- read.table("popmap.txt", col.names = c("sample","pop","region"))
  Q$group <- popmap$region[match(Q$sample, popmap$sample)]
  stopifnot(!any(is.na(Q$group)))
} else {
  Q$group <- Q$assignment
}
## ---- 4. Order: by group, then by ancestry within group ---------------------
Q_ord <- Q %>%
  arrange(group, desc(maxQ)) %>%
  mutate(sample = factor(sample, levels = unique(sample)))

Q_long <- Q_ord %>%
  pivot_longer(all_of(qcols), names_to = "cluster", values_to = "ancestry")
## ---- 5. Plot ---------------------------------------------------------------
pal <- c("Cluster1" = "#0000FF",      # blue
         "Cluster2" = "#F08000")      # orange

p <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Membership coefficient (Q)", fill = NULL) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_blank(),      # no sample names
    axis.ticks.x     = element_blank(),
    axis.title.y     = element_text(face = "bold", size = 14),
    axis.text.y      = element_text(face = "bold", size = 11, color = "black"),
    strip.text       = element_text(face = "bold", size = 12),
    strip.background = element_rect(fill = "grey92", color = "black"),
    legend.text      = element_text(face = "bold", size = 11),
    panel.spacing    = unit(0, "lines"),
    panel.grid       = element_blank()
  )

print(p)

ggsave("Figure_STRUCTURE_K2.pdf", p, width = 12, height = 4)
ggsave("Figure_STRUCTURE_K2.png", p, width = 12, height = 4, dpi = 600)

cat("\nSaved: Figure_STRUCTURE_K2.pdf / .png\n")

## ---- 6. Which samples are in the minority cluster? -------------------------
small <- names(which.min(table(Q$assignment)))
cat("\n===== Members of", small, "=====\n")
print(Q[Q$assignment == small, c("sample", qcols)])
# ---- 7. Save the table for reference ---------------------------------------
write.csv(Q[, c("sample", qcols, "assignment", "maxQ")],
          "STRUCTURE_K2_Qvalues.csv", row.names = FALSE)


## ---- 4. Order: by group, then by ancestry within group ---------------------
Q_ord <- Q %>%
  arrange(group, desc(maxQ)) %>%
  mutate(sample = factor(sample, levels = unique(sample)))

Q_long <- Q_ord %>%
  pivot_longer(all_of(qcols), names_to = "cluster", values_to = "ancestry")
## ---- 5. Plot ---------------------------------------------------------------
pal <- c("Cluster1" = "#0000FF",      # blue
         "Cluster2" = "#F08000")      # orange

p1 <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Membership coefficient (Q)", fill = NULL) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 4, vjust = 0.5,face = "bold", hjust = 1),      # no sample names
    axis.title.y     = element_text(face = "bold", size = 10),
    axis.text.y      = element_text(face = "bold", size = 9, color = "black"),
    strip.text       = element_blank(),
    strip.background = element_rect(fill = "grey92", color = "black"),
    legend.text      = element_text(face = "bold", size = 8),
    panel.spacing    = unit(0, "lines"),
    panel.grid       = element_blank()
  )

print(p1)

ggsave("1Figure_STRUCTURE_K2.pdf", p1, width = 12, height = 4)
ggsave("1Figure_STRUCTURE_K2.png", p1, width = 12, height = 4, dpi = 600)

cat("\nSaved: 1Figure_STRUCTURE_K2.pdf / .png\n")

## ---- Export cluster assignments -------------------------------------------
out <- Q[, c("sample", qcols, "assignment", "maxQ")]
out <- out[order(out$assignment, -out$maxQ), ]

write.csv(out, "STRUCTURE_K2_assignments.csv", row.names = FALSE)

cat("\n===== Accessions per cluster =====\n")
print(table(out$assignment))


split(out$sample, out$assignment)


popmap <- read.table("popmap.txt", col.names = c("sample","pop","region"))
out$region  <- popmap$region[match(out$sample, popmap$sample)]
out$country <- popmap$pop[match(out$sample, popmap$sample)]
write.csv(out, "STRUCTURE_K2_assignments.csv", row.names = FALSE)

table(out$region, out$assignment)     # cross-tab: region x cluster
```
## Result
```
Cluster1 Cluster2 
      87        9
 Cluster1 Cluster2
  Caucasus         8        0
  EastAsia        31        0
  SouthAsia       19        1
  USA             29        8
 
$Cluster1
 [1] "A06_India11"      "A10_Vmed01"       "A12_UGA52MP"      "B10_Vmed02"       "D01_Tetraploid"   "D02_Rosea02"      "D05_India04"      "D10_Vmed04"       "E10_Vmed05"       "F10_Vmed55"       "G05_India08"     
[12] "D11_FRS04"        "C10_Vmed03"       "E04_Ilam02"       "F04_Ilam22"       "E03_BudyLee"      "G12_UGA04EF"      "B01_LL02"         "B05_BC02Purple"   "B06_India1202"    "B11_SLR02"        "C01_LL03"        
[23] "C12_UGA90EF"      "D04_Ilam05"       "D12_UGA90TF"      "E02_RoseaER"      "E07_YunnanER"     "F07_YunnanSJ"     "G02_Yabukita"     "H05_India09"      "H11_UGA47MP"      "E12_Bulldog1"     "A11_Vmed08"      
[34] "C11_FRS02"        "H03_SuperSochi"   "H04_Ilam06"       "A01_LL01"         "F01_Bigleaf"      "E08_Rog5"         "F11_UGA19TF"      "B12_UGA68MP"      "E11_UGA19EF"      "A05_BC01TF"       "F12_UGA02EF"     
[45] "F05_India06"      "H10_Vmed07"       "G04_Ilam03"       "G10_Vmed06"       "G01_Hawaii"       "F08_Rog6"         "F02_Yutaka"       "D07_FRS01"        "E06_DaveFave2"    "E01_TGMTCBL"      "D08_Rog3"        
[56] "C05_LowlandNepal" "D03_ChiaTsao"     "C02_Rosea"        "G08_UGAbgYL"      "C08_Rog2"         "E05_India05"      "G11_UGA46MP"      "B04_SochiN"       "H07_AssamST"      "H02_Gangwondo"    "A04_SochiSA"     
[67] "G07_AssamBT"      "H06_MSUSL"        "C03_Korean02"     "B08_Rog1"         "C06_India13"      "C04_IlamTF"       "D06_DaveFave1"    "G06_MSUS"         "H01_SmallLeaf"    "B02_TGMTCSL"      "H12_UGA06EF"     
[78] "F06_DaveFave3"    "A07_MSUBeau"      "F03_CarolinaE"    "A02_JasonOlong"   "A03_KoreanTri"    "G03_FairhopeS"    "B07_MSClone1"     "C07_MSClone2"     "B03_Korean01"     "H08_UGAbgTF"     

$Cluster2
[1] "A08_AssamTF" "A09_VMM"     "B09_VM02"    "C09_VM03"    "D09_VM04"    "E09_VM05"    "F09_VM06"    "G09_VM07"    "H09_VM08"   
```
## PCA recent update based on cluster after admixture analysis 


```
# =========================================================
# PCA coloured by ADMIXTURE cluster + admixture barplot
# =========================================================
library(ggplot2)

setwd("/Users/ugawoody/Desktop/pca/3_pca_final")

## ---- SETTINGS: edit these ----
K        <- 3                      # must match the number in your .Q filename
QTHRESH  <- 0.80                   # Q >= this = "Assigned", below = "Admixed"

F_EIGENVEC <- "tea_pca.eigenvec"   # PLINK --pca output
F_EIGENVAL <- "tea_pca.eigenval"
F_Q        <- paste0("tea_admix.", K, ".Q")
F_FAM      <- "tea_admix.fam"
F_POPMAP   <- "popmap_cluster.txt" # sample IDs + population / cluster labels

list.files()                       # check the names above match what you have

## ---- 1. PCA ----
ev <- read.table(F_EIGENVEC, header = FALSE)
colnames(ev) <- c("FID", "IID", paste0("PC", 1:(ncol(ev) - 2)))

eig <- scan(F_EIGENVAL)
pve <- round(eig / sum(eig) * 100, 1)          # % variance explained per PC

## ---- 2. ADMIXTURE Q (row order == .fam order) ----
Q   <- read.table(F_Q)
fam <- read.table(F_FAM)
colnames(Q) <- paste0("Cluster", 1:K)
Q$IID <- fam$V2

stopifnot(nrow(Q) == nrow(ev))
stopifnot(identical(as.character(Q$IID), as.character(ev$IID)))

## ---- 3. Assign each individual to its dominant cluster ----
Q$Cluster <- factor(paste0("Cluster", max.col(Q[, 1:K])))
Q$maxQ    <- apply(Q[, 1:K], 1, max)
Q$Status  <- ifelse(Q$maxQ >= QTHRESH, "Assigned", "Admixed")

## Group = the cluster if Q >= threshold, otherwise "Admixed".
## This is what gets plotted: K clusters + one admixed category.
Q$Group <- factor(ifelse(Q$Status == "Admixed", "Admixed",
                         as.character(Q$Cluster)),
                  levels = c(paste0("Cluster", 1:K), "Admixed"))

cat("\nGroup membership at Q >=", QTHRESH, ":\n"); print(table(Q$Group))

dat <- merge(ev, Q[, c("IID", "Cluster", "maxQ", "Status", "Group")], by = "IID")

## ---- 4. popmap: sampling site / a priori group ----
## Expected: 2 columns (sample ID, population). Tab or space separated.
## If your file HAS a header row, change header = FALSE to TRUE.
pop <- read.table(F_POPMAP, header = FALSE, stringsAsFactors = FALSE)
colnames(pop)[1:2] <- c("IID", "Pop")
dat <- merge(dat, pop[, c("IID", "Pop")], by = "IID", all.x = TRUE)

cat("\nADMIXTURE cluster vs popmap group:\n")
print(table(dat$Pop, dat$Cluster))

## ---- 5. PCA plots ----
# three ADMIXTURE clusters + the admixed category
cols <- c("Cluster1" = "#0000FF",    # blue
          "Cluster2" = "#FFA500",    # orange
          "Cluster3" = "#FF0000",    # red
          "Admixed"  = "#00FF00")    # green

# colours for the barplot: the K ancestry components only
qcols <- cols[paste0("Cluster", 1:K)]

th <- theme_bw(base_size = 14) +
  theme(panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1.1),
        panel.grid.major = element_line(colour = "grey88", linewidth = 0.5),
        panel.grid.minor = element_blank(),
        axis.title       = element_text(face = "bold", size = 17, colour = "black"),
        axis.text        = element_text(face = "bold", size = 14, colour = "black"),
        axis.ticks       = element_line(colour = "black", linewidth = 0.9),
        legend.title     = element_text(face = "bold", size = 15),
        legend.text      = element_text(face = "bold", size = 13),
        legend.key       = element_blank(),
        legend.background = element_blank(),
        legend.position  = c(0.05, 0.88),      # legend inside, top-left
        legend.justification = c(0, 0.5),
        plot.margin      = margin(12, 14, 10, 12))

# (a) MAIN FIGURE: colour = cluster, with admixed individuals as their own group
p1 <- ggplot(dat, aes(PC1, PC2, colour = Group)) +
  geom_vline(xintercept = 0, colour = "grey25", linewidth = 0.8) +   # solid axis line
  geom_hline(yintercept = 0, colour = "grey25", linewidth = 0.8) +
  geom_point(size = 3.6, shape = 16) +
  scale_colour_manual(values = cols, name = "Group") +
  labs(x = paste0("PC1 (", pve[1], "%)"),
       y = paste0("PC2 (", pve[2], "%)")) + th
ggsave("PCA_by_admixture_cluster.png",  p1, width = 8, height = 7, dpi = 300)
ggsave("PCA_by_admixture_cluster.tiff", p1, width = 8, height = 7, dpi = 300)

## how many individuals fall in each quadrant, by group
dat$Quadrant <- with(dat, ifelse(PC1 >= 0 & PC2 >= 0, "Q1 (+,+)",
                          ifelse(PC1 <  0 & PC2 >= 0, "Q2 (-,+)",
                          ifelse(PC1 <  0 & PC2 <  0, "Q3 (-,-)", "Q4 (+,-)"))))
cat("\nIndividuals per quadrant:\n"); print(table(dat$Group, dat$Quadrant))

## ---- 6. ADMIXTURE barplot ----
long <- reshape(Q[, c("IID", paste0("Cluster", 1:K))],
                direction = "long", varying = paste0("Cluster", 1:K),
                v.names = "Qval", timevar = "Comp", idvar = "IID",
                times = paste0("Cluster", 1:K))
ord <- Q$IID[order(Q$Cluster, -Q$maxQ)]
long$IID <- factor(long$IID, levels = ord)

b <- ggplot(long, aes(IID, Qval, fill = Comp)) +
  geom_col(width = 1) +
  scale_fill_manual(values = qcols, name = NULL) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Individuals", y = "Ancestry proportion (Q)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x  = element_blank(), axis.ticks.x = element_blank(),
        axis.title   = element_text(face = "bold", size = 14, colour = "black"),
        axis.text.y  = element_text(face = "bold", size = 11, colour = "black"),
        legend.position = "top")
ggsave("admixture_barplot.png", b, width = 10, height = 4, dpi = 300)

## ---- 7. Concordance between ADMIXTURE and PCA ----
km  <- kmeans(dat[, paste0("PC", 1:4)], centers = K, nstart = 50)
tab <- table(ADMIXTURE = dat$Cluster, Kmeans_on_PCs = km$cluster)
print(tab)
cat("Assigned identically:", round(sum(apply(tab, 1, max)) / sum(tab) * 100, 1), "%\n")
cat("\nAssigned vs admixed at Q >=", QTHRESH, ":\n"); print(table(dat$Status))

write.csv(dat[, c("IID", "Pop", "Cluster", "Group", "maxQ", "Status",
                  "Quadrant", paste0("PC", 1:4))],
          "pca_admixture_assignments.csv", row.names = FALSE)
```


## A weighted neighbor-joining distance heatmap of cultivated C sinensis (i have in my presentation)


```
## ===========================================================================
## Weighted neighbour-joining distance heatmap
## (style of Fig. 5, Franklinia alatamaha paper)
##
## Input : tea_all_dist.mdist + tea_all_dist.mdist.id  (PLINK --distance)
##         pca_admixture_assignments.csv               (optional side colours)
## Output: Figure_distance_heatmap.png / .pdf
## ===========================================================================
# install.packages("gplots")
library(gplots)

setwd("/Users/ugawoody/Desktop/pca/4_HeatMap")

dist_file   <- "tea_all_dist.mdist"
id_file     <- "tea_all_dist.mdist.id"
assign_file <- "/Users/ugawoody/Desktop/pca/3_pca_final/pca_admixture_assignments.csv"

## ---- 1. Distance matrix ---------------------------------------------------
d   <- as.matrix(read.table(dist_file))
ids <- read.table(id_file)
rownames(d) <- colnames(d) <- ids$V2

# optional: drop plate-well prefix from displayed labels
rownames(d) <- colnames(d) <- sub("^[A-H][0-9]{2}[_ ]", "", rownames(d))

## ---- 2. Colour sidebar by ADMIXTURE cluster (optional) --------------------
asg <- read.csv(assign_file, stringsAsFactors = FALSE)
asg$IID <- sub("^[A-H][0-9]{2}[_ ]", "", asg$IID)

gcols <- c("Cluster1" = "#0000FF", "Cluster2" = "#FFA500",
           "Cluster3" = "#FF0000", "Admixed"  = "#00FF00")
side <- gcols[asg$Group[match(rownames(d), asg$IID)]]
side[is.na(side)] <- "grey70"

## ---- 3. Rescale colours to the real range of distances -------------------
## The diagonal is 0 while all real distances sit in a narrow band (~0.20-0.27).
## Leaving the diagonal in forces the whole colour ramp across 0-0.27 and the
## matrix looks uniformly pale. Setting it to NA and scaling the breaks to the
## off-diagonal range is what makes the block structure visible.
d_plot <- d
diag(d_plot) <- NA
rng <- range(d_plot, na.rm = TRUE)
brk <- seq(rng[1], rng[2], length.out = 65)
cat("Distance range (off-diagonal):", round(rng, 4), "\n")

heat_cols <- colorRampPalette(
  c("#7F0000", "#E4002B", "#FF8C00", "#FFD700", "#FFFFE0"))(64)

## ---- 4. Heatmap -----------------------------------------------------------
## LINKAGE:
##   "mcquitty" = WPGMA, the "weighted" in "weighted neighbour-joining"
##   "average"  = UPGMA, the most common in germplasm papers
##   "ward.D2"  = most compact, clearly bounded blocks (display choice)
LINKAGE     <- "ward.D2"
SHOW_LABELS <- TRUE          # FALSE for a clean main figure

draw <- function() {
  heatmap.2(d_plot,
            distfun      = function(z) as.dist(replace(z, is.na(z), 0)),
            hclustfun    = function(z) hclust(z, method = LINKAGE),
            symm         = TRUE,
            trace        = "none",
            density.info = "histogram",
            denscol      = "black",
            col          = heat_cols,
            breaks       = brk,
            na.color     = "white",          # the diagonal
            RowSideColors = side,
            ColSideColors = side,
            labRow       = if (SHOW_LABELS) rownames(d_plot) else FALSE,
            labCol       = if (SHOW_LABELS) colnames(d_plot) else FALSE,
            key.title    = NA,
            key.xlab     = "Genetic distance",
            keysize      = 1.0,
            key.par      = list(mar = c(3.6, 3.0, 1.6, 0.5)),
            cexRow       = 0.40,
            cexCol       = 0.40,
            margins      = c(8, 9))
  
  ## legend placed in device coordinates, in the empty area under the key
  par(xpd = NA)
  legend(x = grconvertX(0.02, "ndc", "user"),
         y = grconvertY(0.74, "ndc", "user"),
         legend = names(gcols), fill = gcols, border = NA,
         bty = "n", cex = 0.6, title = "ADMIX GROUP", title.adj = 0)
}

png("Figure_distance_heatmapNew.png", width = 12, height = 11, units = "in", res = 600)
draw(); dev.off()

pdf("Figure_distance_heatmapNew.pdf", width = 12, height = 11)
draw(); dev.off()

cat("Saved Figure_distance_heatmapNew.png / .pdf\n")

## ---- 4. Notes -------------------------------------------------------------
## - Dark red = genetically similar, pale yellow = more distant.
##   The diagonal is white (NA) because self-distance is uninformative.
## - If the matrix still looks flat, try quantile breaks instead:
##     brk <- quantile(d_plot, probs = seq(0, 1, length.out = 65), na.rm = TRUE)
##   This maximises contrast but the scale is then non-linear - say so in
##   the caption if you use it.
## - Set SHOW_LABELS <- FALSE for the main figure and TRUE for a supplementary
##   version with accession names.
## - Change LINKAGE at the top to switch clustering method. Ward gives the
##   tightest blocks but exaggerates group separation slightly, so state the
##   method in the caption whichever you use. The grouping of accessions is
##   driven by the distance matrix; linkage only affects how they are ordered
##   and drawn.
## - The row and column dendrograms are identical because the matrix is
##   symmetric; that is expected.
```














