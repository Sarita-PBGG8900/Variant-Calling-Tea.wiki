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
# .het gives observed and expected homozygous count per sample plus Fstat, F<sub>IS</sub> you'll get from hierfstat
```
# heterozygosity and F per individual
vcftools --gzvcf $VCF --het --out results/all96

# allele frequency spectrum
vcftools --gzvcf $VCF --freq --out results/all96
```