
# GENETIC DIVERSITY STATISTICS AMONG THE 3 ADMIXTURE CLUSTERS
## Ho, Hs, Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest, Gst, Nm,
## per-cluster diversity, pairwise Fst, and AMOVA
##
## Input : tea_96.vcf
##         admixture_K3_cluster_assignments.csv  (IID, Q1-Q3, Cluster, ...)
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================
```
setwd("/Users/ugawoody/Desktop/pca/Diversity_Study/")

# install.packages(c("vcfR", "adegenet", "hierfstat", "poppr", "ade4"))
library(vcfR)
library(adegenet)
library(hierfstat)
library(poppr)
library(ade4)

## ---- Settings --------------------------------------------------------------
VCF_FILE    <- "Tea_96_biallelic.vcf.gz"
ASSIGN_FILE <- "/Users/ugawoody/Desktop/pca/3_pca_final/admixture_K3_cluster_assignments.csv"
SUBSET_N    <- 5000        # random SNPs for pairwise Fst and AMOVA (NA = all)

## ---- 1. Read the VCF and attach clusters ----------------------------------
vcf <- read.vcfR(VCF_FILE)
gi  <- vcfR2genind(vcf)

asg <- read.csv(ASSIGN_FILE, stringsAsFactors = FALSE)

grp <- asg$Cluster[match(indNames(gi), asg$IID)]
if (any(is.na(grp))) {
  cat("VCF samples not found in the assignment file:\n")
  print(indNames(gi)[is.na(grp)])
  stop("Sample names in the VCF and the CSV do not match.")
}
pop(gi) <- factor(grp, levels = c("Cluster1", "Cluster2", "Cluster3"))

cat("\n===== Samples per cluster =====\n")
print(table(pop(gi)))
cat("Loci:", nLoc(gi), "\n")

## ---- 2. Overall statistics -------------------------------------------------
## basic.stats() gives Ho, Hs, Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest
hf <- genind2hierfstat(gi)
bs <- basic.stats(hf)

ov  <- bs$overall
Gst <- 1 - ov["Hs"] / ov["Ht"]
Nm  <- (1 - ov["Fst"]) / (4 * ov["Fst"])

overall <- data.frame(t(round(c(ov, Gst = unname(Gst), Nm = unname(Nm)), 4)))

cat("\n===== Overall diversity statistics (3 clusters) =====\n")
print(overall, row.names = FALSE)
write.csv(overall, "cluster_diversity_overall.csv", row.names = FALSE)

## ---- 3. Per-cluster diversity ---------------------------------------------
ho_grp  <- colMeans(bs$Ho,  na.rm = TRUE)
hs_grp  <- colMeans(bs$Hs,  na.rm = TRUE)
fis_grp <- colMeans(bs$Fis, na.rm = TRUE)

per_group <- data.frame(
  Cluster = names(ho_grp),
  n       = as.numeric(table(pop(gi))[names(ho_grp)]),
  Ho      = round(ho_grp, 4),
  He      = round(hs_grp, 4),
  Fis     = round(fis_grp, 4)
)

cat("\n===== Diversity by cluster =====\n")
print(per_group, row.names = FALSE)
write.csv(per_group, "cluster_diversity_by_group.csv", row.names = FALSE)

## ---- 4. Random SNP subset for the slower steps ----------------------------
set.seed(42)
gi_sub <- gi
if (!is.na(SUBSET_N) && nLoc(gi) > SUBSET_N) {
  gi_sub <- gi[loc = sample(nLoc(gi), SUBSET_N)]
}
cat("\nLoci used for pairwise Fst and AMOVA:", nLoc(gi_sub), "\n")

## ---- 5. Pairwise Fst (Weir & Cockerham 1984) ------------------------------
pw <- genet.dist(genind2hierfstat(gi_sub), method = "WC84")
pw_mat <- round(as.matrix(pw), 4)

cat("\n===== Pairwise Fst between clusters =====\n")
print(pw_mat)
write.csv(pw_mat, "cluster_pairwise_Fst.csv")

## ---- 6. AMOVA --------------------------------------------------------------
gc <- as.genclone(gi_sub)
strata(gc) <- data.frame(Cluster = pop(gi_sub))

am <- poppr.amova(gc, ~Cluster, within = FALSE, threads = 1)

cat("\n===== AMOVA (among vs within clusters) =====\n")
print(am$results)
print(am$componentsofcovariance)
write.csv(am$componentsofcovariance, "cluster_amova_components.csv")

set.seed(42)
am_test <- randtest(am, nrepet = 999)
print(am_test)
capture.output(am_test, file = "cluster_amova_significance.txt")

## ---- 7. Cluster against region and country --------------------------------
m <- match(indNames(gi), asg$IID)
if ("Region" %in% names(asg)) {
  cat("\n===== Cluster x Region =====\n")
  print(table(Cluster = asg$Cluster[m], Region = asg$Region[m]))
}
if ("Country" %in% names(asg)) {
  cat("\n===== Cluster x Country =====\n")
  print(table(Cluster = asg$Cluster[m], Country = asg$Country[m]))
}

cat("\nSaved: cluster_diversity_overall.csv, cluster_diversity_by_group.csv,",
    "cluster_pairwise_Fst.csv, cluster_amova_components.csv,",
    "cluster_amova_significance.txt\n")
```

```
asg <- read.csv("/Users/ugawoody/Desktop/pca/3_pca_final/admixture_K3_cluster_assignments.csv")

QTHRESH <- 0.8
asg$Status <- ifelse(asg$maxQ >= QTHRESH, "Assigned", "Admixed")

## counts per cluster
tab <- table(Cluster = asg$Cluster, Status = asg$Status)
tab <- addmargins(tab)
print(tab)

## save it
write.csv(as.data.frame.matrix(tab), "admixed_per_cluster.csv")
adm <- asg[asg$Status == "Admixed", c("IID", "Cluster", "maxQ")]
adm <- adm[order(adm$Cluster, adm$maxQ), ]
print(adm, row.names = FALSE)

adm <- asg[asg$Status == "Admixed", c("IID", "Cluster", "maxQ")]
adm <- adm[order(adm$Cluster, adm$maxQ), ]

## print all rows in the console
print(adm, row.names = FALSE)

## open it as a table in RStudio
View(adm)

## save it as a CSV file
write.csv(adm, "admixed_accessions_list.csv", row.names = FALSE)
```



## ===========================================================================
## NUCLEOTIDE DIVERSITY (pi) FOR THE 3 ADMIXTURE CLUSTERS
## Needs: gi (genind) with pop(gi) = Cluster1 / Cluster2 / Cluster3
## ===========================================================================
```
## ---- 1. Keep biallelic SNPs only ----
biallelic <- names(nAll(gi))[nAll(gi) == 2]
if (length(biallelic) < nLoc(gi)) {
  cat("Dropping", nLoc(gi) - length(biallelic), "non-biallelic loci\n")
  gi_pi <- gi[loc = biallelic]
} else {
  gi_pi <- gi
}

## one column per SNP: copies of the first allele (0, 1, 2, or NA)
first_allele <- !duplicated(locFac(gi_pi))
G <- tab(gi_pi)[, first_allele]
colnames(G) <- locNames(gi_pi)

## ---- 2. Per-SNP pi for a group of individuals ----
pi_per_snp <- function(Gsub) {
  a1 <- colSums(Gsub, na.rm = TRUE)          # copies of allele 1
  N  <- 2 * colSums(!is.na(Gsub))            # allele copies genotyped
  p  <- a1 / N
  pi <- (N / (N - 1)) * 2 * p * (1 - p)
  pi[N < 2] <- NA                            # too little data at this SNP
  pi
}

groups <- levels(pop(gi_pi))
pi_list <- lapply(groups, function(g) pi_per_snp(G[pop(gi_pi) == g, , drop = FALSE]))
names(pi_list) <- groups
pi_list[["Overall"]] <- pi_per_snp(G)        # all accessions together

## ---- 3. Summary table ----
set.seed(42)
pi_table <- do.call(rbind, lapply(names(pi_list), function(g) {
  x <- pi_list[[g]]
  x <- x[!is.na(x)]
  boot <- replicate(1000, mean(sample(x, replace = TRUE)))   # CI over SNPs
  data.frame(Group    = g,
             n        = if (g == "Overall") nInd(gi_pi) else sum(pop(gi_pi) == g),
             SNPs     = length(x),
             pi_mean  = round(mean(x), 4),
             pi_SD    = round(sd(x), 4),
             CI_low   = round(quantile(boot, 0.025), 4),
             CI_high  = round(quantile(boot, 0.975), 4),
             row.names = NULL)
}))

cat("\n===== Nucleotide diversity (per SNP) =====\n")
print(pi_table, row.names = FALSE)
write.csv(pi_table, "cluster_nucleotide_diversity.csv", row.names = FALSE)


## ---- 4. Are the clusters different? (SNPs present in all clusters) ----
pi_mat <- do.call(cbind, pi_list[groups])       # rows = SNPs, columns = clusters
pi_mat <- pi_mat[complete.cases(pi_mat), ]
cat("SNPs with pi in all clusters:", nrow(pi_mat), "\n")

## Friedman test: overall difference among the 3 clusters (paired by SNP)
cat("\n===== Friedman test across clusters =====\n")
print(friedman.test(pi_mat))

W <- 19070 / (nrow(pi_mat) * (3 - 1))
round(W, 3)

## Pairwise paired Wilcoxon tests, Bonferroni corrected
pairs <- combn(groups, 2, simplify = FALSE)
pw_res <- do.call(rbind, lapply(pairs, function(p) {
  x <- pi_mat[, p[1]]; y <- pi_mat[, p[2]]
  t <- wilcox.test(x, y, paired = TRUE, exact = FALSE)
  data.frame(Comparison  = paste(p[1], "vs", p[2]),
             Mean_diff   = round(mean(x - y), 4),
             Median_diff = round(median(x - y), 4),
             V           = unname(t$statistic),
             p_raw       = t$p.value)
}))
pw_res$p_Bonferroni <- p.adjust(pw_res$p_raw, method = "bonferroni")
pw_res$p_raw        <- signif(pw_res$p_raw, 3)
pw_res$p_Bonferroni <- signif(pw_res$p_Bonferroni, 3)

cat("\n===== Pairwise paired Wilcoxon tests (Bonferroni) =====\n")
print(pw_res, row.names = FALSE)
write.csv(pw_res, "cluster_pi_pairwise_tests.csv", row.names = FALSE)
```


## ===========================================================================
## MEAN VALUES FOR EACH CLUSTER (one summary table)
## Needs: gi, bs, asg (diversity script) and G, pi_list (pi code)
## ===========================================================================
```
clusters <- levels(pop(gi))
QTHRESH  <- 0.8

## mean and SD of a vector, ignoring NA
msd <- function(x) c(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))

## per-individual observed heterozygosity (share of SNPs that are heterozygous)
ind_het <- rowMeans(G == 1, na.rm = TRUE)

## match the assignment file to the VCF order
a <- asg[match(indNames(gi), asg$IID), ]

make_row <- function(g) {
  if (g == "Overall") {
    idx <- rep(TRUE, nInd(gi))
    Ho  <- rowMeans(bs$Ho, na.rm = TRUE)     # per-locus mean over clusters
    He  <- bs$perloc$Ht                      # total expected heterozygosity
  } else {
    idx <- pop(gi) == g
    Ho  <- bs$Ho[, g]
    He  <- bs$Hs[, g]
  }
  ho <- msd(Ho); he <- msd(He); pi <- msd(pi_list[[g]]); ih <- msd(ind_het[idx])
  mq <- msd(a$maxQ[idx])
  
  data.frame(
    Cluster      = g,
    n            = sum(idx),
    n_admixed    = sum(a$maxQ[idx] < QTHRESH),
    maxQ_mean    = mq["mean"],  maxQ_SD  = mq["sd"],
    Ho_mean      = ho["mean"],  Ho_SD    = ho["sd"],
    He_mean      = he["mean"],  He_SD    = he["sd"],
    Fis          = 1 - ho["mean"] / he["mean"],
    pi_mean      = pi["mean"],  pi_SD    = pi["sd"],
    IndHet_mean  = ih["mean"],  IndHet_SD = ih["sd"],
    row.names = NULL)
}

mean_tab <- do.call(rbind, lapply(c(clusters, "Overall"), make_row))
num <- sapply(mean_tab, is.numeric)
mean_tab[num] <- lapply(mean_tab[num], round, 4)

cat("\n===== Mean values per cluster =====\n")
print(mean_tab, row.names = FALSE)
write.csv(mean_tab, "cluster_mean_values.csv", row.names = FALSE)

## ---- Publication-style version: "mean ± SD" ----
pm <- function(m, s) sprintf("%.3f ± %.3f", m, s)
paper_tab <- with(mean_tab, data.frame(
  Cluster     = Cluster,
  N           = n,
  Admixed     = n_admixed,
  `Mean maxQ` = pm(maxQ_mean, maxQ_SD),
  Ho          = pm(Ho_mean, Ho_SD),
  He          = pm(He_mean, He_SD),
  FIS         = sprintf("%.3f", Fis),
  pi          = pm(pi_mean, pi_SD),
  check.names = FALSE))

cat("\n===== Table for the paper =====\n")
print(paper_tab, row.names = FALSE)
write.csv(paper_tab, "cluster_mean_values_table.csv", row.names = FALSE)
```
METHODS
Assignment of accessions to genetic clusters

Ancestry proportions (Q) for all 96 accessions were estimated with ADMIXTURE v[1.3.0] at K = 3 using [the SNP set used for ADMIXTURE]. Each accession was assigned to the cluster with its highest ancestry proportion, so that every accession belonged to one of three clusters. Accessions with a maximum ancestry proportion below 0.8 were recorded as admixed; this classification was used only to describe the clusters, and admixed accessions were retained in their assigned clusters for all subsequent analyses.

To visualize the clusters, principal component analysis was performed in PLINK v1.9 (--pca), and the first two principal components were plotted in R with accessions colored by cluster. Pairwise genetic distances were calculated in PLINK v1.9 (--distance) and used to build a neighbor-joining tree with the ape package in R, with tips and single-cluster branches colored by cluster. The same distance matrix was displayed as a heatmap with the gplots package, with accessions ordered by hierarchical clustering (Ward's method) and a color bar indicating cluster membership.

Genetic diversity within clusters

Genetic diversity within each cluster was estimated from 75,966 SNPs using the vcfR, adegenet and hierfstat packages in R. Observed heterozygosity (Ho) and expected heterozygosity (He) were calculated for each SNP within each cluster using basic.stats in hierfstat and averaged across SNPs. The inbreeding coefficient was calculated as F<sub>IS</sub> = 1 − (mean Ho / mean He). Individual heterozygosity was calculated as the proportion of heterozygous genotypes among the SNPs genotyped in each accession and averaged within clusters. Values for the full collection were calculated in the same way, with total expected heterozygosity (Ht) used as He.

Nucleotide diversity (π) was calculated for each SNP within each cluster as π = [2n / (2n − 1)] × 2p(1 − p), where p is the frequency of one allele and 2n is the number of allele copies genotyped in the cluster, and was then averaged across SNPs. Because only variable sites were analyzed, these values represent diversity per SNP rather than per base pair. Ninety-five percent confidence intervals for mean π were obtained from 1,000 bootstrap resamples of SNPs.

Statistical comparison of clusters

Differences in π among clusters were tested using the 75,874 SNPs genotyped in all three clusters. Because the same SNPs were measured in each cluster, a Friedman rank sum test was used, with Kendall's W calculated as a measure of effect size (W = χ² / [N(k − 1)], where N is the number of SNPs and k the number of clusters). Pairwise differences between clusters were tested with paired Wilcoxon signed-rank tests, and P-values were adjusted for multiple comparisons using the Bonferroni correction. [Pairwise F<sub>ST</sub> between clusters was estimated following Weir and Cockerham (1984), and the distribution of genetic variation among and within clusters was assessed by AMOVA in poppr, with significance tested using 999 permutations.]

RESULTS
Cluster composition

Assignment of the 96 accessions to their dominant ancestry component at K = 3 produced two large clusters of equal size (Cluster1 and Cluster3, n = 43 each) and one small cluster (Cluster2, n = 10). Thirty-two accessions (33%) had a maximum ancestry proportion below 0.8 and were considered admixed. Nearly all of these belonged to Cluster1 (16 accessions) and Cluster3 (15 accessions), whereas Cluster2 contained only one admixed accession and had the highest mean ancestry proportion (maxQ = 0.948, compared with 0.859 and 0.861 for Cluster1 and Cluster3). [Cluster2 consisted mainly of the VM seedling family; confirm membership.] [Add one or two sentences describing the PCA, NJ tree and heatmap: e.g., whether Cluster2 formed a distinct group and whether Cluster1 and Cluster3 overlapped.]

Genetic diversity within clusters

Genetic diversity was similar in Cluster1 and Cluster3 (He = 0.237 and 0.243; π = 0.236 and 0.241, respectively) and approached that of the full collection (He = 0.245; π = 0.248). In contrast, Cluster2 showed markedly lower diversity (He = 0.155; π = 0.150), approximately 37% below the other two clusters (Table [X]).

Nucleotide diversity differed significantly among clusters (Friedman test, χ² = 19,070, df = 2, P < 2.2 × 10⁻¹⁶), although the effect size was small (Kendall's W = 0.126). Pairwise comparisons confirmed that Cluster2 was significantly less diverse than both Cluster1 and Cluster3 (paired Wilcoxon signed-rank tests, Bonferroni-corrected P < 2.2 × 10⁻¹⁶; mean differences in π of 0.086 and 0.091, respectively). Although the difference between Cluster1 and Cluster3 was also statistically significant (P = 2.6 × 10⁻²¹), its magnitude was negligible (mean difference in π = 0.005), reflecting the large number of SNPs tested rather than a biologically meaningful difference.

Observed heterozygosity was consistently lower than expected heterozygosity in all clusters (Ho = 0.088–0.110), resulting in high inbreeding coefficients (F<sub>IS</sub> = 0.604, 0.435 and 0.547 for Cluster1, Cluster2 and Cluster3, respectively; 0.603 overall). Mean individual heterozygosity followed the same pattern, being highest in Cluster3 (0.111 ± 0.017), intermediate in Cluster1 (0.095 ± 0.011) and lowest in Cluster2 (0.089 ± 0.008). This heterozygote deficit was comparable to that observed among geographic regions and to values reported in other GBS studies of tea [citation], and is likely to be partly due to the under-calling of heterozygous genotypes in GBS data.

[Differentiation among clusters was low/moderate (pairwise F<sub>ST</sub> = … to …), and AMOVA showed that …% of the genetic variation occurred within clusters and …% among clusters (P = …).]

Overall, the two large clusters were genetically similar and contained most of the admixed accessions, indicating that they represent parts of a continuous gene pool rather than distinct populations. The small, clearly defined and less diverse Cluster2 is consistent with a group of closely related accessions, suggesting that its separation reflects shared parentage rather than a divergent population history.




