## Rstudio Code for the Structure analysis
```
## ===========================================================================
## ALL-IN-ONE STRUCTURE ANALYSIS SCRIPT
## Edit STEP 0, then run everything top to bottom (Ctrl+Shift+Enter in RStudio)
## ===========================================================================

## ---- STEP 0: EDIT THESE 4 LINES -------------------------------------------

setwd("/Users/ugawoody/Desktop/pca/Structure_Analysis") 
list.files()
```

[1] "tea_admix.3.Q"             "tea_admix.fam"            
[3] "tea_pca_nopruned.eigenval" "tea_pca_nopruned.eigenvec"
[5] "tea_pca.eigenval"          "tea_pca.eigenvec"  

```       
q_file <- "tea_admix.3.Q" # your ADMIXTURE K=3 Q file
fam_file    <- "tea_admix.fam"      # the .fam from the SAME plink dataset
popmap_file <- "popmap.txt"      # the popmap (sample, pop, region)   
```  
```                                            
## ---- STEP 2: load packages (install once if needed) ------------------------

# install.packages(c("dplyr","tidyr","ggplot2"))   # <- run once, then leave as comment
library(dplyr)
library(tidyr)
library(ggplot2)
```
```

## ---- STEP 3: read the files and join them ----------------------------------

Q <- read.table(q_file)
colnames(Q) <- c("Cluster1", "Cluster2", "Cluster3")

fam <- read.table(fam_file)
Q$sample <- fam$V2                       # sample names, same row order as Q

popmap <- read.table(popmap_file,
                     col.names = c("sample", "pop", "region"))

Q <- left_join(Q, popmap, by = "sample")

# safety check: errors here mean sample names in .fam and popmap don't match
stopifnot(!any(is.na(Q$region)))
```
```
## ---- STEP 4: STRUCTURE-style bar plot, grouped by region -------------------

Q_long <- Q %>%
  pivot_longer(cols = c(Cluster1, Cluster2, Cluster3),
               names_to = "cluster", values_to = "ancestry") %>%
  arrange(region, pop, sample) %>%
  mutate(sample = factor(sample, levels = unique(sample)))

p <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  facet_grid(~ region, scales = "free_x", space = "free_x") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Ancestry proportion (Q)", fill = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, size = 4, vjust = 0.5))

print(p)                                              # shows plot in RStudio
ggsave("structure_barplot.pdf", p, width = 12, height = 4)
```

```
## ---- STEP 5: assign each sample to a cluster (Q >= 0.8 rule) ---------------

qcols <- c("Cluster1", "Cluster2", "Cluster3")

Q$assignment <- apply(Q[, qcols], 1, function(x) {
  if (max(x) >= 0.8) names(x)[which.max(x)] else "Admixed"
})

## ---- STEP 6: tables that tell you WHAT the clusters are --------------------

cat("\n===== Region x Cluster =====\n")
print(table(Region = Q$region, Cluster = Q$assignment))

cat("\n===== Country x Cluster =====\n")
print(table(Country = Q$pop, Cluster = Q$assignment))
```
```

## ---- STEP 7: save results for the diversity analysis -----------------------

write.table(Q[, c("sample", "assignment")],
            "cluster_popmap.txt",
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

write.csv(Q, "Qmatrix_with_assignments.csv", row.names = FALSE)

cat("\nDONE. Files created in", getwd(), ":\n",
    "  structure_barplot.pdf\n",
    "  cluster_popmap.txt\n",
    "  Qmatrix_with_assignments.csv\n")
```
```
 Cluster
Region      Admixed Cluster1 Cluster2 Cluster3
  Caucasus        3        5        0        0
  EastAsia       17        2        0       12
  SouthAsia       3       12        1        4
  USA             9        8        8       12
```
```
  Cluster
Country        Admixed Cluster1 Cluster2 Cluster3
  Assam_hybrid       0        0        1        2
  China              7        0        0        4
  Georgia            0        5        0        0
  India              3        3        0        2
  Japan              6        1        0        8
  Korea              4        0        0        0
  Nepal              0        9        0        0
  Russia             3        0        0        0
  Taiwan             0        1        0        0
  USA_AL             1        0        0        0
  USA_GA             3        6        8        1
  USA_LA             1        0        0        1
  USA_SC             4        2        0       10
```
```
## ===========================================================================
## DST CHECK  (run in RStudio, in your Structure_Analysis folder)
## DST = proportion of identical genotypes between two samples.
##   ~0.99-1.0        -> clones / same plant
##   clearly above    -> siblings / close family
##   panel average    -> ordinary unrelated accessions
## ===========================================================================



kin <- read.table("tea_kinship.genome", header = TRUE)
clusters <- read.csv("Qmatrix_with_assignments.csv")

## ---- 0. Baseline: what does DST look like across the whole panel? ---------
cat("===== Panel-wide DST (baseline) =====\n")
print(summary(kin$DST))

## Helper: pull pairwise DST within a set of sample names
pairs_within <- function(samples) {
  out <- kin[kin$IID1 %in% samples & kin$IID2 %in% samples,
             c("IID1", "IID2", "DST", "IBS0")]
  out[order(-out$DST), ]
}

## ---- 1. VM family (Cluster2): siblings should be clearly above baseline ---
vm <- clusters$sample[clusters$assignment == "Cluster2"]
cat("\n===== Cluster2 / VM family pairs =====\n")
print(pairs_within(vm))

## ---- 2. vetmed family: same test ------------------------------------------
vet <- grep("vet", clusters$sample, ignore.case = TRUE, value = TRUE)
cat("\n===== vetmed samples found:", paste(vet, collapse = ", "), "=====\n")
if (length(vet) >= 2) print(pairs_within(vet))

## ---- 3. Assam samples: are they truly clones of one tree? -----------------
assam <- grep("assam", clusters$sample, ignore.case = TRUE, value = TRUE)
cat("\n===== Assam samples found:", paste(assam, collapse = ", "), "=====\n")
if (length(assam) >= 2) print(pairs_within(assam))
# READ IT LIKE THIS:
#   DST ~0.99+  -> yes, same plant (clones) -> cluster split was technical
#   DST lower   -> NOT the same plant -> labels/records are wrong somewhere

## ---- 4. Scan the WHOLE panel for hidden duplicates (DST > 0.95) -----------
cat("\n===== All pairs with DST > 0.95 anywhere in the panel =====\n")
dups <- kin[kin$DST > 0.95, c("IID1", "IID2", "DST", "IBS0")]
if (nrow(dups) == 0) cat("None found - no duplicated accessions.\n") else
  print(dups[order(-dups$DST), ])

## ---- 5. Save everything for reference --------------------------------------
write.csv(kin[order(-kin$DST),
              c("IID1","IID2","DST","IBS0","PI_HAT")],
          "all_pairwise_DST.csv", row.names = FALSE)
cat("\nSaved: all_pairwise_DST.csv (every pair, sorted by DST)\n")
```
```
## ===========================================================================
## FINAL PCA FIGURE (Yadav et al. style)
##  - all samples shown as filled dots, colored by region
##  - quadrant lines at x = 0 and y = 0
##  - bold axis titles and bold tick values
## Run in RStudio, in your Structure_Analysis folder.
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/Structure_Analysis/VMM_Drop")
list.files()

library(dplyr)
library(ggplot2)

## ---- 1. Read PCA output ----------------------------------------------------
pca <- read.table("tea_v2_pca.eigenvec")
colnames(pca) <- c("FID", "sample", paste0("PC", 1:(ncol(pca) - 2)))

eig <- scan("tea_v2_pca.eigenval")
pc1 <- round(100 * eig[1] / sum(eig), 1)
pc2 <- round(100 * eig[2] / sum(eig), 1)

popmap <- read.table("popmap.txt", col.names = c("sample", "pop", "region"))
pca <- left_join(pca, popmap, by = "sample")
stopifnot(!any(is.na(pca$region)))

## ---- 2. Plot ---------------------------------------------------------------
p <- ggplot(pca, aes(x = PC1, y = PC2, color = region)) +
  # quadrant lines (drawn first so points sit on top)
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  geom_point(size = 3.2, alpha = 0.9) +          # all dots, no shapes
  scale_color_manual(values = c(
    "Caucasus"  = "#E64B35",
    "EastAsia"  = "#3C5488",
    "SouthAsia" = "#00A087",
    "USA"       = "#F39B7F")) +
  labs(x = paste0("PC1 (", pc1, "%)"),
       y = paste0("PC2 (", pc2, "%)"),
       color = "Region") +
  theme_bw(base_size = 14) +
  theme(
    axis.title      = element_text(face = "bold", size = 14),
    axis.text       = element_text(face = "bold", size = 12, color = "black"),
    legend.title    = element_text(face = "bold", size = 13),
    legend.text     = element_text(size = 12),
    panel.grid.minor = element_blank(),
    panel.border    = element_rect(color = "black", linewidth = 0.8)
  )

print(p)

ggsave("Figure_PCA_final.pdf", p, width = 8, height = 6)
ggsave("Figure_PCA_final.png", p, width = 8, height = 6, dpi = 600)

cat("Saved: Figure_PCA_final.pdf and Figure_PCA_final.png\n")

## ---- 3. Optional: how many samples fall in each quadrant -------------------
pca$quadrant <- with(pca, ifelse(PC1 >= 0 & PC2 >= 0, "Q1 (+,+)",
                          ifelse(PC1 <  0 & PC2 >= 0, "Q2 (-,+)",
                          ifelse(PC1 <  0 & PC2 <  0, "Q3 (-,-)", "Q4 (+,-)"))))
cat("\n===== Samples per quadrant by region =====\n")
print(table(Region = pca$region, Quadrant = pca$quadrant))
```
```
Region      Q1 (+,+) Q2 (-,+) Q3 (-,-) Q4 (+,-)
  Caucasus         0        7        1        0
  EastAsia        17       10        2        2
  SouthAsia        3       13        2        2
  USA              3        6        0       13
```
## above after the VMM drop -15 with total 81 samples