# To create popmap_cluster.txt with admixture group set at 0.8
```
setwd("/Users/ugawoody/Desktop/pca/2_admixture")

popmap <- read.table("popmap.txt", col.names = c("sample","pop","region"))
assign <- read.csv("ADMIXTURE_K3_assignments.csv")     # has sample + assignment

popmap$cluster <- assign$assignment[match(popmap$sample, assign$fullname)]
stopifnot(!any(is.na(popmap$cluster)))

write.table(popmap, "popmap_cluster.txt", sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)

table(popmap$region, popmap$cluster)
```
## Diversity statistics (75966 SNPS, un-pprunned) for Sapelo

```
cd /scratch/sp66927/popgen
module load VCFtools/0.1.16-GCC-13.2.0

VCF=Tea_96_biallelic.vcf.gz
mkdir -p popfiles results

# 2. one sample list per region (column 3 of popmap)
awk '{print $1 > "popfiles/" $3 ".txt"}' popmap.txt

# 3. + 4. site-pi per group, then the mean
for f in popfiles/*.txt; do
  g=$(basename "$f" .txt)
  vcftools --gzvcf $VCF --keep "$f" --site-pi --out results/${g}
  mean=$(awk 'NR>1 && $3!="nan" && $3!="-nan" {s+=$3; n++} END {if(n>0) printf "%.6f", s/n}' results/${g}.sites.pi)
  echo -e "${g}\t${mean}"
done
```
# For cluster (to consider ADMIXTURE)
```
awk '{print $1 > "popfiles/" $2 ".txt"}' cluster_map.txt
```
# Compare whole collection nucleotide diversity

```
cd /scratch/sp66927/popgen
module load VCFtools/0.1.16-GCC-13.2.0

VCF=Tea_96_biallelic.vcf.gz

# whole-collection nucleotide diversity
vcftools --gzvcf $VCF --site-pi --out results/all96

mean=$(awk 'NR>1 && $3!="nan" && $3!="-nan" {s+=$3; n++} END {printf "%.6f", s/n}' results/all96.sites.pi)
echo "Overall pi (all 96 accessions): $mean"
```
## ANS: found mean nucleotide diversity was 0.247453 (`/scratch/sp66927/11_popgen/results`), Mean nucleotide diversity across the 75,966 variant sites was 0.247.mean pi = 0.247453, SD = 0.127571, n sites = 75966

```
Group	n	Mean π	SD	Sites
All accessions	96	0.2475	0.1276	75,966
USA	44	0.2435	0.1475	75,966
East Asia	31	0.2412	0.1495	75,966
South Asia	20	0.2410	0.1525	75,966
Caucasus	8	0.2215	0.1948	75,966
```
## Following code to calculate mean and sd of pi values for each region
```
awk 'NR>1 && $3!="nan" && $3!="-nan" {s+=$3; ss+=$3*$3; n++} 
     END {m=s/n; printf "mean pi = %.6f, SD = %.6f, n sites = %d\n", m, sqrt(ss/n - m*m), n}'  EastAsia.sites.pi
``` 
## Weir and Cockerham mean fst estimate among region, Pairwise F<sub>ST</sub> was estimated using the method of Weir and Cockerham (1984) as implemented in VCFtools v0.1.16.
Weir and Cockerham mean Fst estimate: 0.017685, Weir and Cockerham weighted Fst estimate: 0.022249
```
Caucasus	East Asia	South Asia	USA
Caucasus	—	0.023	−0.002	0.025
East Asia	0.023	—	0.015	0.023
South Asia	−0.002	0.015	—	0.018
USA	0.025	0.023	0.018	—
```
## Above code 
```
cd /scratch/sp66927/11_popgen
REG=(popfiles/*.txt)
for ((i=0; i<${#REG[@]}; i++)); do
  for ((j=i+1; j<${#REG[@]}; j++)); do
    a=$(basename "${REG[i]}" .txt); b=$(basename "${REG[j]}" .txt)
    vcftools --gzvcf Tea_96_biallelic.vcf.gz \
             --weir-fst-pop "${REG[i]}" --weir-fst-pop "${REG[j]}" \
             --out results/fstreg_${a}_vs_${b}
  done
done
grep -H "mean Fst" results/fstreg_*.log
```
## Among the clusters 

```
Group	n	Mean π	SD	Sites
All accessions	96	0.2475	0.1276	75,966
Cluster 1	27	0.2295	0.1641	75,966
Cluster 2	9	0.1355	0.2051	75,521
Cluster 3	28	0.2363	0.1656	75,966
Admixed	32	0.2399	0.1444	75,966
```
## Weir and Cockerham mean Fst estimate: 0.14754
Weir and Cockerham weighted Fst estimate: 0.26738

```

  | Admixed | Cluster 1 | Cluster 2 | Cluster 3
-- | -- | -- | -- | --
Admixed | — | 0.028 | 0.104 | 0.028
Cluster 1 | 0.028 | — | 0.140 | 0.070
Cluster 2 | 0.104 | 0.140 | — | 0.148
Cluster 3 | 0.028 | 0.070 | 0.148 | —
```
## AMOVA test in R and all other done in R are presented below 

AMOVA attributed 3.33% of total genetic variation to differences among geographic regions and 96.67% to variation within regions (p = 0.001), consistent with the low pairwise F<sub>ST</sub> values and indicating that geographic origin accounts for little of the genetic structure in the collection.
```
               Df    Sum Sq  Mean Sq
Between samples  3  11441.85 3813.949
Within samples  92 198329.85 2155.759
Total           95 209771.70 2208.123
                                Sigma          %
Variations  Between samples   74.36293   3.334478
Variations  Within samples  2155.75922  96.665522
Total variations            2230.12216 100.000000
```
```Monte-Carlo test
Call: as.randtest(sim = res, obs = sigma[1])

Observation: 74.36293 

Based on 999 replicates
Simulated p-value: 0.001 
Alternative hypothesis: greater 

    Std.Obs Expectation    Variance 
 9.75877060 -0.08906233 58.20529209 
```
## R-Code for diversity study 
```
## ===========================================================================
## GENETIC DIVERSITY STATISTICS (hierfstat / adegenet)
## Produces the statistic set reported in Yadav et al. (2019) Table 1:
##   Ho, Hs, Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest, and Gst
## plus per-group diversity and pairwise Fst.
##
## Input : tea_81.vcf (or tea_96.vcf), popmap.txt
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/diversity")

# install.packages(c("vcfR","adegenet","hierfstat","poppr"))
library(vcfR)
library(adegenet)
library(hierfstat)
library(poppr)

## ---- Settings --------------------------------------------------------------
VCF_FILE <- "tea_81.vcf"     # family-reduced set for group statistics
GROUP    <- "region"         # "region", "pop" (country), or "cluster"
SUBSET_N <- 5000             # random SNPs used for the slower steps (NA = all)

## ---- 1. Read the VCF and attach groups ------------------------------------
vcf <- read.vcfR(VCF_FILE)
gl  <- vcfR2genlight(vcf)          # fast, for basic stats
gi  <- vcfR2genind(vcf)            # needed by hierfstat

popmap <- read.table("popmap.txt", col.names = c("sample", "pop", "region"))

grp <- popmap[[GROUP]][match(indNames(gi), popmap$sample)]
stopifnot(!any(is.na(grp)))
pop(gi) <- factor(grp)

cat("\n===== Samples per group =====\n")
print(table(pop(gi)))

## ---- 2. Overall Nei statistics (the Yadav et al. Table 1 set) -------------
## basic.stats() returns Ho, Hs, Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest
bs <- basic.stats(gi)

cat("\n===== Overall diversity statistics =====\n")
print(round(bs$overall, 4))

## Gst as defined in the paper: 1 - (Hs / Ht)
Hs <- bs$overall["Hs"]; Ht <- bs$overall["Ht"]
cat(sprintf("\nGst = 1 - (Hs/Ht) = %.4f\n", 1 - Hs / Ht))

write.csv(as.data.frame(t(round(bs$overall, 4))),
          "diversity_overall.csv", row.names = FALSE)

## ---- 3. Per-group diversity -----------------------------------------------
## Column means across loci, one column per group
ho_grp <- colMeans(bs$Ho, na.rm = TRUE)
hs_grp <- colMeans(bs$Hs, na.rm = TRUE)
fis_grp <- colMeans(bs$Fis, na.rm = TRUE)

per_group <- data.frame(
  group = names(ho_grp),
  n     = as.numeric(table(pop(gi))[names(ho_grp)]),
  Ho    = round(ho_grp, 4),
  Hs    = round(hs_grp, 4),
  Fis   = round(fis_grp, 4)
)

cat("\n===== Diversity by group =====\n")
print(per_group, row.names = FALSE)
write.csv(per_group, "diversity_by_group.csv", row.names = FALSE)

## ---- 4. Pairwise Fst (Weir & Cockerham) -----------------------------------
## Subset loci to keep this step tractable
set.seed(42)
gi_sub <- gi
if (!is.na(SUBSET_N) && nLoc(gi) > SUBSET_N) {
  keep   <- sample(nLoc(gi), SUBSET_N)
  gi_sub <- gi[loc = keep]
}

pw <- genet.dist(gi_sub, method = "WC84")

cat("\n===== Pairwise Fst (Weir & Cockerham 1984) =====\n")
print(round(as.matrix(pw), 4))
write.csv(round(as.matrix(pw), 4), "pairwise_Fst.csv")

## ---- 5. AMOVA: how variation partitions among vs within groups -----------
gc <- as.genclone(gi)
strata(gc) <- data.frame(group = pop(gi))

am <- poppr.amova(gc, ~group, within = FALSE, threads = 1)
cat("\n===== AMOVA =====\n")
print(am$results)
print(am$componentsofcovariance)

write.csv(am$componentsofcovariance, "amova_components.csv")

## significance test (999 permutations)
set.seed(42)
am_test <- randtest(am, nrepet = 999)
print(am_test)

cat("\nSaved: diversity_overall.csv, diversity_by_group.csv,",
    "pairwise_Fst.csv, amova_components.csv\n")
```
## at country level
Hierarchical AMOVA attributed 0.50% of variation to differences among regions (p = 0.514), 7.36% to differences among countries within regions (p = 0.001), and 92.15% to variation within countries, indicating that what little genetic structure exists in the collection occurs at the country level rather than among broader geographic regions.

```
Source	Variance	%	p
Among regions	11.11	0.50	0.514
Among countries within regions	164.04	7.36	0.001
Within countries	2054.97	92.15	0.001
```
## at cluster level in R 
```
## ===========================================================================
## GENETIC DIVERSITY STATISTICS BY ADMIXTURE CLUSTER (hierfstat / adegenet)
## Produces Ho, Hs, Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest, Gst,
## per-group diversity, pairwise Fst, and AMOVA.
##
## Input : tea_96.vcf (or tea_81.vcf), popmap_cluster.txt
##         popmap_cluster.txt columns: sample, country, region, cluster
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/Diversity_Study/")

library(vcfR)
library(adegenet)
library(hierfstat)
library(poppr)

## ---- Settings --------------------------------------------------------------
VCF_FILE  <- "tea_96.vcf"      # must match the samples in the popmap
GROUP     <- "cluster"         # "cluster", "region", or "pop" (country)
SUBSET_N  <- 5000              # random SNPs for the slower steps (NA = all)
DROP_ADMX <- FALSE             # TRUE = exclude the Admixed group

## ---- 1. Read the VCF and attach groups ------------------------------------
vcf <- read.vcfR(VCF_FILE)
gi  <- vcfR2genind(vcf)

popmap <- read.table("popmap_cluster.txt",
                     col.names = c("sample", "pop", "region", "cluster"))

grp <- popmap[[GROUP]][match(indNames(gi), popmap$sample)]
stopifnot(!any(is.na(grp)))
pop(gi) <- factor(grp)

## optionally drop the Admixed individuals
if (DROP_ADMX && "Admixed" %in% levels(pop(gi))) {
  gi <- gi[pop(gi) != "Admixed"]
  pop(gi) <- droplevels(pop(gi))
}

cat("\n===== Samples per group =====\n")
print(table(pop(gi)))

## ---- 2. Overall Nei statistics --------------------------------------------
bs <- basic.stats(gi)

cat("\n===== Overall diversity statistics =====\n")
print(round(bs$overall, 4))

Hs <- bs$overall["Hs"]; Ht <- bs$overall["Ht"]
cat(sprintf("\nGst = 1 - (Hs/Ht) = %.4f\n", 1 - Hs / Ht))

write.csv(as.data.frame(t(round(bs$overall, 4))),
          "cluster_diversity_overall.csv", row.names = FALSE)

## ---- 3. Per-cluster diversity ---------------------------------------------
ho_grp  <- colMeans(bs$Ho,  na.rm = TRUE)
hs_grp  <- colMeans(bs$Hs,  na.rm = TRUE)
fis_grp <- colMeans(bs$Fis, na.rm = TRUE)

per_group <- data.frame(
  group = names(ho_grp),
  n     = as.numeric(table(pop(gi))[names(ho_grp)]),
  Ho    = round(ho_grp, 4),
  Hs    = round(hs_grp, 4),
  Fis   = round(fis_grp, 4)
)

cat("\n===== Diversity by cluster =====\n")
print(per_group, row.names = FALSE)
write.csv(per_group, "cluster_diversity_by_group.csv", row.names = FALSE)

## ---- 4. Pairwise Fst (Weir & Cockerham 1984) ------------------------------
set.seed(42)
gi_sub <- gi
if (!is.na(SUBSET_N) && nLoc(gi) > SUBSET_N) {
  gi_sub <- gi[loc = sample(nLoc(gi), SUBSET_N)]
}

pw <- genet.dist(gi_sub, method = "WC84")

cat("\n===== Pairwise Fst between clusters =====\n")
print(round(as.matrix(pw), 4))
write.csv(round(as.matrix(pw), 4), "cluster_pairwise_Fst.csv")

## ---- 5. AMOVA --------------------------------------------------------------
gc <- as.genclone(gi)
strata(gc) <- data.frame(group = pop(gi))

am <- poppr.amova(gc, ~group, within = FALSE, threads = 1)
cat("\n===== AMOVA (among vs within clusters) =====\n")
print(am$results)
print(am$componentsofcovariance)
write.csv(am$componentsofcovariance, "cluster_amova_components.csv")

set.seed(42)
print(randtest(am, nrepet = 999))

## ---- 6. Cross-tab: cluster against region and country ---------------------
cl  <- popmap$cluster[match(indNames(gi), popmap$sample)]
reg <- popmap$region[match(indNames(gi), popmap$sample)]
cty <- popmap$pop[match(indNames(gi), popmap$sample)]

cat("\n===== Cluster x Region =====\n");  print(table(cl, reg))
cat("\n===== Cluster x Country =====\n"); print(table(cl, cty))

cat("\nSaved: cluster_diversity_overall.csv, cluster_diversity_by_group.csv,",
    "cluster_pairwise_Fst.csv, cluster_amova_components.csv\n")

```
## Drop the admixed
```
  ## ===========================================================================
      ## GENETIC DIVERSITY STATISTICS — ADMIXTURE CLUSTERS, ADMIXED GROUP EXCLUDED
      ## Only strongly assigned accessions (Q >= 0.8) are analysed here.
      ## Outputs use the prefix "noadmx_" so they do not overwrite the earlier run.
      ##
      ## Input : tea_96.vcf, popmap_cluster.txt (sample, country, region, cluster)
      ## RUN WITH: Cmd+Shift+S (Source)
      ## ===========================================================================
      
      setwd("/Users/ugawoody/Desktop/pca/Diversity_Study/cluster")
      
      library(vcfR)
      library(adegenet)
      library(hierfstat)
      library(poppr)
      
      ## ---- Settings --------------------------------------------------------------
      VCF_FILE  <- "Tea_96_biallelic.vcf.gz"
      GROUP     <- "cluster"
      SUBSET_N  <- 5000              # random SNPs for the slower steps (NA = all)
      DROP_ADMX <- TRUE              # <-- Admixed individuals excluded
      OUT       <- "noadmx_"         # prefix for all saved files
      
      ## ---- 1. Read the VCF and attach groups ------------------------------------
      vcf <- read.vcfR(VCF_FILE)
      gi  <- vcfR2genind(vcf)
      
      popmap <- read.table("popmap_cluster.txt",
                           col.names = c("sample", "pop", "region", "cluster"))
      
      grp <- popmap[[GROUP]][match(indNames(gi), popmap$sample)]
      stopifnot(!any(is.na(grp)))
      pop(gi) <- factor(grp)
      
      cat("\n===== Samples per group (before dropping) =====\n")
      print(table(pop(gi)))
      
      if (DROP_ADMX && "Admixed" %in% levels(pop(gi))) {
        gi <- gi[pop(gi) != "Admixed"]
        pop(gi) <- droplevels(pop(gi))
        cat("\nAdmixed individuals removed.\n")
      }
      
      cat("\n===== Samples per group (analysed) =====\n")
      print(table(pop(gi)))
      
      ## ---- 2. Overall Nei statistics --------------------------------------------
      bs <- basic.stats(gi)
      
      cat("\n===== Overall diversity statistics =====\n")
      print(round(bs$overall, 4))
      
      Hs <- bs$overall["Hs"]; Ht <- bs$overall["Ht"]
      cat(sprintf("\nGst = 1 - (Hs/Ht) = %.4f\n", 1 - Hs / Ht))
      
      write.csv(as.data.frame(t(round(bs$overall, 4))),
                paste0(OUT, "diversity_overall.csv"), row.names = FALSE)
      
      ## ---- 3. Per-cluster diversity ---------------------------------------------
      ho_grp  <- colMeans(bs$Ho,  na.rm = TRUE)
      hs_grp  <- colMeans(bs$Hs,  na.rm = TRUE)
      fis_grp <- colMeans(bs$Fis, na.rm = TRUE)
      
      per_group <- data.frame(
        group = names(ho_grp),
        n     = as.numeric(table(pop(gi))[names(ho_grp)]),
        Ho    = round(ho_grp, 4),
        Hs    = round(hs_grp, 4),
        Fis   = round(fis_grp, 4)
      )
      
      cat("\n===== Diversity by cluster =====\n")
      print(per_group, row.names = FALSE)
      write.csv(per_group, paste0(OUT, "diversity_by_group.csv"), row.names = FALSE)
      
      ## ---- 4. Pairwise Fst (Weir & Cockerham 1984) ------------------------------
      set.seed(42)
      gi_sub <- gi
      if (!is.na(SUBSET_N) && nLoc(gi) > SUBSET_N) {
        gi_sub <- gi[loc = sample(nLoc(gi), SUBSET_N)]
      }
      
      pw <- genet.dist(gi_sub, method = "WC84")
      
      cat("\n===== Pairwise Fst between clusters =====\n")
      print(round(as.matrix(pw), 4))
      write.csv(round(as.matrix(pw), 4), paste0(OUT, "pairwise_Fst.csv"))
      
      ## ---- 5. AMOVA --------------------------------------------------------------
      gc <- as.genclone(gi)
      strata(gc) <- data.frame(group = pop(gi))
      
      am <- poppr.amova(gc, ~group, within = FALSE, threads = 1)
      cat("\n===== AMOVA (among vs within clusters) =====\n")
      print(am$results)
      print(am$componentsofcovariance)
      write.csv(am$componentsofcovariance, paste0(OUT, "amova_components.csv"))
      
      set.seed(42)
      print(randtest(am, nrepet = 999))
      
      ## ---- 6. Cross-tabs ---------------------------------------------------------
      cl  <- popmap$cluster[match(indNames(gi), popmap$sample)]
      reg <- popmap$region[match(indNames(gi), popmap$sample)]
      cty <- popmap$pop[match(indNames(gi), popmap$sample)]
      
      cat("\n===== Cluster x Region =====\n");  print(table(cl, reg))
      cat("\n===== Cluster x Country =====\n"); print(table(cl, cty))
      
      cat("\nSaved with prefix '", OUT, "':\n",
          "  diversity_overall.csv\n  diversity_by_group.csv\n",
          "  pairwise_Fst.csv\n  amova_components.csv\n", sep = "")

```

# .het gives observed and expected homozygous count per sample plus Fstat, F<sub>IS</sub> you'll get from hierfstat
```
# heterozygosity and F per individual
vcftools --gzvcf $VCF --het --out results/all96

# allele frequency spectrum
vcftools --gzvcf $VCF --freq --out results/all96
```