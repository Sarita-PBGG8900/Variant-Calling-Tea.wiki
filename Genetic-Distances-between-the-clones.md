```
setwd("/Users/ugawoody/Desktop/pca/4_HeatMap")

## ---- 1. Read the distance matrix ------------------------------------------
d   <- as.matrix(read.table("tea_all_dist.mdist"))
ids <- read.table("tea_all_dist.mdist.id")          # V1 = FID, V2 = IID
rownames(d) <- colnames(d) <- ids$V2

cat("Accessions:", nrow(d), "\n")
## ---- 2. Attach cluster membership -----------------------------------------
asg <- read.csv("admixture_K3_cluster_assignments.csv", stringsAsFactors = FALSE)
grp <- asg$Cluster[match(rownames(d), asg$IID)]
names(grp) <- rownames(d)

if (any(is.na(grp))) {
  cat("Not found in the assignment file:\n"); print(rownames(d)[is.na(grp)])
  grp[is.na(grp)] <- "Unassigned"
}
cat("\nAccessions per cluster:\n"); print(table(grp))
## ---- 3. One row per pair ---------------------------------------------------
pairs <- data.frame(
  Sample1  = rownames(d)[row(d)[lower.tri(d)]],
  Sample2  = colnames(d)[col(d)[lower.tri(d)]],
  Distance = round(d[lower.tri(d)], 4)
)
pairs$Cluster1 <- grp[pairs$Sample1]
pairs$Cluster2 <- grp[pairs$Sample2]
pairs$Type     <- ifelse(pairs$Cluster1 == pairs$Cluster2, "Within", "Between")
pairs <- pairs[order(-pairs$Distance), ]

cat("\n===== Overall =====\n")
cat("Pairs:", nrow(pairs),
    " min:", min(pairs$Distance), " max:", max(pairs$Distance),
    " mean:", round(mean(pairs$Distance), 4),
    " median:", round(median(pairs$Distance), 4), "\n")

write.csv(pairs, "pairwise_distances_all.csv", row.names = FALSE)

## ---- 4. Longest and shortest distances ------------------------------------
cat("\n===== 15 LONGEST distances (most different) =====\n")
print(head(pairs, 15), row.names = FALSE)

cat("\n===== 15 SHORTEST distances (most similar) =====\n")
print(head(pairs[order(pairs$Distance), ], 15), row.names = FALSE)

write.csv(head(pairs, 25), "distance_top25_longest.csv", row.names = FALSE)
write.csv(head(pairs[order(pairs$Distance), ], 25),
          "distance_top25_shortest.csv", row.names = FALSE)


## ---- 5. Per-accession summary ---------------------------------------------
d2 <- d; diag(d2) <- NA
per_acc <- data.frame(
  Sample       = rownames(d2),
  Cluster      = grp[rownames(d2)],
  MeanDistance = round(rowMeans(d2, na.rm = TRUE), 4),
  MinDistance  = round(apply(d2, 1, min, na.rm = TRUE), 4),
  NearestTo    = colnames(d2)[apply(d2, 1, which.min)],
  MaxDistance  = round(apply(d2, 1, max, na.rm = TRUE), 4),
  FarthestTo   = colnames(d2)[apply(d2, 1, which.max)]
)
per_acc <- per_acc[order(-per_acc$MeanDistance), ]

cat("\n===== 15 most distinct accessions (highest mean distance) =====\n")
print(head(per_acc, 15), row.names = FALSE)
write.csv(per_acc, "distance_per_accession.csv", row.names = FALSE)



## ---- 6. Distances within and between clusters -----------------------------
summ <- function(x) c(n = length(x), mean = round(mean(x), 4),
                      sd = round(sd(x), 4), min = round(min(x), 4),
                      max = round(max(x), 4))

cat("\n===== Within vs between clusters =====\n")
print(t(sapply(split(pairs$Distance, pairs$Type), summ)))

## every cluster combination
pairs$Combo <- apply(pairs[, c("Cluster1", "Cluster2")], 1,
                     function(z) paste(sort(z), collapse = " - "))
combo_tab <- as.data.frame(t(sapply(split(pairs$Distance, pairs$Combo), summ)))
combo_tab <- data.frame(Comparison = rownames(combo_tab), combo_tab, row.names = NULL)

cat("\n===== Mean distance for each cluster combination =====\n")
print(combo_tab, row.names = FALSE)
write.csv(combo_tab, "distance_by_cluster.csv", row.names = FALSE)
## same numbers as a small matrix (mean distance within/between clusters)
cl <- sort(unique(grp))
m  <- matrix(NA, length(cl), length(cl), dimnames = list(cl, cl))
for (i in cl) for (j in cl) {
  sel <- (pairs$Cluster1 == i & pairs$Cluster2 == j) |
    (pairs$Cluster1 == j & pairs$Cluster2 == i)
  m[i, j] <- round(mean(pairs$Distance[sel]), 4)
}
cat("\n===== Mean distance matrix (diagonal = within cluster) =====\n")
print(m)
write.csv(m, "distance_cluster_matrix.csv")

## ---- 7. Is within-cluster distance lower than between? --------------------
cat("\n===== Wilcoxon test: within vs between =====\n")
print(wilcox.test(Distance ~ Type, data = pairs))

## ---- 8. Specific accessions (e.g. the recorded assamica clones) -----------
check <- grep("Assam", rownames(d), value = TRUE)
if (length(check) > 1) {
  cat("\n===== Distances among recorded assamica clones =====\n")
  print(round(d[check, check], 4))
}



library(reshape2); library(ggplot2)

mm <- m
mm[upper.tri(mm)] <- NA
md <- melt(mm, na.rm = TRUE)
colnames(md) <- c("C1", "C2", "Distance")

ggplot(md, aes(C2, C1, fill = Distance)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.3f", Distance)), size = 6, fontface = "bold") +
  scale_fill_gradient(low = "#7F0000", high = "#FFFFE0",
                      name = "Mean\ndistance") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 14) +
  theme(axis.text  = element_text(face = "bold", size = 14, colour = "black"),
        panel.grid = element_blank(),
        legend.text = element_text(face = "bold"))

ggsave("Figure_cluster_distance_matrix.png", width = 6.5, height = 5.5, dpi = 600)

sub <- pairs[pairs$Combo == "Cluster2 - Cluster2", ]
print(sub[order(-sub$Distance), ][1:10, ], row.names = FALSE)


## H08_UGAbgTF's ancestry proportions and its closest relatives overall
asg[asg$IID == "H08_UGAbgTF", ]
head(pairs[pairs$Sample1 == "H08_UGAbgTF" | pairs$Sample2 == "H08_UGAbgTF", ][
  order(pairs$Distance[pairs$Sample1 == "H08_UGAbgTF" |
                         pairs$Sample2 == "H08_UGAbgTF"]), ], 10)

seed <- c("B09_VM02","C09_VM03","D09_VM04","E09_VM05","F09_VM06","G09_VM07","H09_VM08","A08_AssamTF")
cat("VMM to seedlings:      ", round(mean(d["A09_VMM", seed]), 4), "\n")
cat("UGAbgTF to seedlings:  ", round(mean(d["H08_UGAbgTF", seed]), 4), "\n")
cat("UGAbgTF to VMM:        ", round(d["H08_UGAbgTF", "A09_VMM"], 4), "\n")
cat("Collection mean:        0.2496\n")

cat(readLines("tea_all_dist.log"), sep = "\n")
```
## Methods and results

Assignment of the 96 accessions to their dominant ancestry component at K = 3 produced two large clusters (Cluster1 and Cluster3, n = 43 each) and one small cluster (Cluster2, n = 10). Thirty-two accessions (33%) had a maximum ancestry proportion below 0.8, nearly all of them in Cluster1 (16) and Cluster3 (15), whereas Cluster2 contained a single admixed accession and showed the highest mean ancestry proportion (maxQ = 0.948). Genetic diversity was similar in Cluster1 and Cluster3 (He = 0.237 and 0.243; π = 0.236 and 0.241) and approached that of the full collection (He = 0.245; π = 0.248), whereas Cluster2 was markedly less diverse (He = 0.155; π = 0.150), approximately 37% below the other clusters. Nucleotide diversity differed significantly among clusters (Friedman test, χ² = 19,070, df = 2, P < 2.2 × 10⁻¹⁶), although the effect size was small (Kendall's W = 0.126). Pairwise tests confirmed that Cluster2 was less diverse than both Cluster1 and Cluster3 (Bonferroni-corrected P < 2.2 × 10⁻¹⁶; mean differences in π of 0.086 and 0.091), whereas the difference between Cluster1 and Cluster3, though statistically significant (P = 2.6 × 10⁻²¹), was negligible in magnitude (0.005). Observed heterozygosity was consistently below expected heterozygosity in all clusters (Ho = 0.088–0.110; F<sub>IS</sub> = 0.435–0.604), a deficit comparable to that observed among geographic regions and likely reflecting, in part, the under-calling of heterozygous genotypes in GBS data.


Pairwise genetic distances among the 96 accessions ranged from 0.099 to 0.276 (mean = 0.250, median = 0.253), confirming a genetically uniform collection with no strongly divergent accessions. AMOVA partitioned 14.7% of the total variation among clusters and 85.3% within clusters (P = 0.001, 999 permutations), indicating that most genetic variation is held within rather than between the ADMIXTURE clusters. Differentiation between the two large clusters was low (F<sub>ST</sub> = 0.054), consistent with their similar diversity and with mean distances within Cluster1 (0.245) and Cluster3 (0.242) that were only marginally lower than between them (0.258). In contrast, Cluster2 was strongly differentiated from both (F<sub>ST</sub> = 0.219 and 0.220) and showed much lower internal distances (mean = 0.142). Critically, Cluster2 was no more distant from Cluster1 (0.250) or Cluster3 (0.251) than those clusters were from each other, indicating that its high F<sub>ST</sub> reflects allele-frequency shifts expected within a single seedling family rather than divergent ancestry. Taken together with its reduced diversity and near-complete ancestry assignment, these results indicate that the structure detected at K = 3 reflects pedigree relationships within one family superimposed on a shallow, continuous gradient of variation among the remaining accessions.

The distance data also resolved the family structure and two discrepancies in the collection records. The documented maternal tree A09_VMM showed a mean distance of 0.124 to the eight VM seedlings, and distances among the seedlings ranged from 0.099 to 0.147, consistent with parent–offspring and full-sib relationships, respectively. A ninth accession, H08_UGAbgTF, was intermediate between the family and the collection background, with comparable distances to the seedlings (0.200) and to the maternal tree (0.198), indicating a second-degree relationship to the maternal line rather than direct parentage. Among the three accessions recorded as clonal propagules of a single assamica tree, none was genetically identical: G07_AssamBT and H07_AssamST were related but distinct (0.150), whereas A08_AssamTF was unrelated to both (0.239 and 0.244) and instead showed the smallest pairwise distance in the entire collection with the VM seedling B09_VM02 (0.099), placing it within the VM family. These findings demonstrate that molecular verification is necessary to confirm accession identity and pedigree records in the collection.

Pairwise F<sub>ST</sub> among clusters was estimated following Weir and Cockerham (1984) using genet.dist in hierfstat on a random subset of [5,000] SNPs. The partitioning of genetic variation among and within clusters was assessed by AMOVA in poppr, with significance tested using 999 permutations.

Pairwise distances ranged from 0.099 to 0.276, with the largest values (0.271–0.276) involving a small number of accessions, principally F07_YunnanSJ and E02_RoseaER. Among the fifteen smallest distances, eleven involved members of the VM family (0.115–0.122). Four additional pairs fell below the VM full-sib range and are not recorded as related in collection records: F07_YunnanSJ–E02_RoseaER (0.104), H01_SmallLeaf–B02_TGMTCSL (0.108), G06_MSUS–F06_DaveFave3 (0.115) and D07_FRS01–C11_FRS02 (0.118).


