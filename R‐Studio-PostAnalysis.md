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