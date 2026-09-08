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


# .het gives observed and expected homozygous count per sample plus Fstat, F<sub>IS</sub> you'll get from hierfstat
```
# heterozygosity and F per individual
vcftools --gzvcf $VCF --het --out results/all96

# allele frequency spectrum
vcftools --gzvcf $VCF --freq --out results/all96
```