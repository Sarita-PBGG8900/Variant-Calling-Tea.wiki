## R code for structure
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
pal <- c("Cluster1" = "#1F4E9C",      # blue
         "Cluster2" = "#F08000")      # orange

p <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  facet_grid(~ group, scales = "free_x", space = "free_x", switch = "x") +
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
    panel.spacing    = unit(0.15, "lines"),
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
pal <- c("Cluster1" = "#1F4E9C",      # blue
         "Cluster2" = "#F08000")      # orange

p1 <- ggplot(Q_long, aes(x = sample, y = ancestry, fill = cluster)) +
  geom_col(width = 1) +
  facet_grid(~ group, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_manual(values = pal) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Membership coefficient (Q)", fill = NULL) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 4, vjust = 0.5, hjust = 1),      # no sample names
    axis.title.y     = element_text(face = "bold", size = 14),
    axis.text.y      = element_text(face = "bold", size = 11, color = "black"),
    strip.text       = element_blank(),
    strip.background = element_rect(fill = "grey92", color = "black"),
    legend.text      = element_text(face = "bold", size = 11),
    panel.spacing    = unit(0, "lines"),
    panel.grid       = element_blank()
  )

print(p1)

ggsave("1Figure_STRUCTURE_K2.pdf", p1, width = 12, height = 4)
ggsave("1Figure_STRUCTURE_K2.png", p1, width = 12, height = 4, dpi = 600)

cat("\nSaved: 1Figure_STRUCTURE_K2.pdf / .png\n")
```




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

## NJT (previous based on region) Here colors were fixed according to Admixture (recent update)
```
## ===========================================================================
## NEIGHBOR-JOINING TREE — FINAL v3 (Yadav et al. Fig. 3A style)
##
##  - BOLD tip labels, colored by region
##  - BOLD (thick) branches, colored by region where a clade is region-pure
##  - plate-well prefixes stripped, labels offset so dots don't overlap text
##
## Input : tea_all_dist.mdist + tea_all_dist.mdist.id   (PLINK --distance)
##         popmap.txt
## Output: Figure_NJ_tree_labels.pdf/.png   (names + dots, for supplement)
##         Figure_NJ_tree_dots.pdf/.png     (dots only, for main figure)
##         tea_all_NJ.newick                (for FigTree / iTOL)
##
## RUN WITH: Cmd+Shift+S  (Source) so the whole file runs top to bottom.
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/NJT")
libr
# install.packages("ape")     # run once if needed
library(ape)

dist_file <- "tea_all_dist.mdist"     # 96-sample set; tea_v2_dist.mdist for 81
id_file   <- "tea_all_dist.mdist.id"

## ---- Appearance settings (tweak these if needed) --------------------------
LABEL_CEX    <- 0.70     # tip name size       (smaller if names crowd)
LABEL_OFFSET <- 0.006    # gap between dot and name
EDGE_WIDTH   <- 2.2      # branch thickness    (higher = bolder lines)
DOT_CEX      <- 0.8      # dot size on labeled figure

## ---- 1. Read the distance matrix ------------------------------------------
d   <- as.matrix(read.table(dist_file))
ids <- read.table(id_file)                         # V1 = FID, V2 = IID
rownames(d) <- colnames(d) <- ids$V2

## ---- 2. Attach region information ------------------------------------------
popmap <- read.table("popmap.txt", col.names = c("sample", "pop", "region"))
region <- popmap$region[match(rownames(d), popmap$sample)]
stopifnot(!any(is.na(region)))                     # stops if names don't match

region <- factor(region)

cols <- c("Caucasus"  = "#00FF00",   # green
         "EastAsia"  = "#FF0000",   # red 
         "SouthAsia" =  "#0000FF",   # blue
         "USA"       = "#FFA500")   # orange

tipcol <- cols[as.character(region)]
names(tipcol) <- rownames(d)                       # name by sample

## ---- 3. Build the neighbor-joining tree ------------------------------------
tree <- nj(as.dist(d))
tree <- ladderize(tree)

tip_colors <- tipcol[tree$tip.label]               # colors in tree tip order
stopifnot(!any(is.na(tip_colors)))

## ---- 4. Color the BRANCHES by region ---------------------------------------
## A branch takes a region color only if every tip below it is from that
## region; branches leading to mixed clades stay grey.
ntip  <- length(tree$tip.label)
nedge <- nrow(tree$edge)
edge_colors <- rep("grey60", nedge)

tip_region <- setNames(as.character(region)[match(tree$tip.label, rownames(d))],
                       tree$tip.label)

for (i in seq_len(nedge)) {
  node <- tree$edge[i, 2]
  tips <- if (node <= ntip) tree$tip.label[node] else
            extract.clade(tree, node)$tip.label
  regs <- unique(tip_region[tips])
  if (length(regs) == 1) edge_colors[i] <- cols[regs]
}

## ---- 5. Shorten tip names (drop plate-well prefix) -------------------------
## Display only — the well IDs remain in all your data files.
tree$tip.label    <- sub("^[A-H][0-9]{2}[_ ]", "", tree$tip.label)
names(tip_colors) <- tree$tip.label

## ---- 6. Version A: bold labels + bold branches + dots (supplement) --------
draw_labeled <- function() {
  plot(tree, type = "fan",
       tip.color    = tip_colors,
       edge.color   = edge_colors,
       edge.width   = EDGE_WIDTH,                  # bold branches
       cex          = LABEL_CEX,
       font         = 2,                           # bold labels
       label.offset = LABEL_OFFSET,
       no.margin    = TRUE)
  tiplabels(pch = 19, col = tip_colors, cex = DOT_CEX)
  legend("topright", legend = levels(region), text.font = 2,
         col = cols[levels(region)], pch = 19, bty = "n", cex = 1.1)
}

pdf("Figure_NJ_tree_labels.pdf", width = 14, height = 14); draw_labeled(); dev.off()
png("Figure_NJ_tree_labels.png", width = 14, height = 14,
    units = "in", res = 600);                      draw_labeled(); dev.off()

## ---- 7. Version B: dots only, bold branches (main figure) -----------------
draw_dots <- function() {
  plot(tree, type = "fan", show.tip.label = FALSE,
       edge.color = edge_colors,
       edge.width = EDGE_WIDTH,
       no.margin  = TRUE)
  tiplabels(pch = 19, col = tip_colors, cex = 1.3)
  legend("topright", legend = levels(region), text.font = 2,
         col = cols[levels(region)], pch = 19, bty = "n", cex = 1.2)
}

pdf("Figure_NJ_tree_dots.pdf", width = 9, height = 9); draw_dots(); dev.off()
png("Figure_NJ_tree_dots.png", width = 9, height = 9,
    units = "in", res = 600);                      draw_dots(); dev.off()

## ---- 8. Save tree file for FigTree / iTOL ----------------------------------
write.tree(tree, file = "tea_all_NJ.newick")

cat("Saved:\n",
    "  Figure_NJ_tree_labels.pdf / .png  (bold names + bold branches)\n",
    "  Figure_NJ_tree_dots.pdf / .png    (dots only)\n",
    "  tea_all_NJ.newick\n")

## ---- 9. Quick reference: VM / Assam samples on the tree -------------------
cat("\nVM / Assam samples present:\n")
print(grep("VM|Assam", tree$tip.label, value = TRUE))
```

## NJT (updated) based on the three cluster and admixture obtained recently updated 

```
## ===========================================================================
## NEIGHBOR-JOINING TREE — coloured by ADMIXTURE cluster + admixed group
##
## Input : tea_all_dist.mdist + tea_all_dist.mdist.id   (PLINK --distance)
##         pca_admixture_assignments.csv                (from the PCA script)
##         popmap.txt                                   (optional, for region)
## Output: Figure_NJ_cluster_labels.pdf/.png
##         Figure_NJ_cluster_dots.pdf/.png
##         tea_all_NJ.newick
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/NJT")
library(ape)

dist_file   <- "tea_all_dist.mdist"
id_file     <- "tea_all_dist.mdist.id"
assign_file <- "/Users/ugawoody/Desktop/pca/3_pca_final/pca_admixture_assignments.csv"

## ---- Appearance -----------------------------------------------------------
LABEL_CEX    <- 0.70
LABEL_OFFSET <- 0.006
EDGE_WIDTH   <- 2.2
DOT_CEX      <- 0.8

## ---- 1. Distance matrix ----------------------------------------------------
d   <- as.matrix(read.table(dist_file))
ids <- read.table(id_file)                      # V1 = FID, V2 = IID
rownames(d) <- colnames(d) <- ids$V2

## ---- 2. Attach ADMIXTURE group --------------------------------------------
asg <- read.csv(assign_file, stringsAsFactors = FALSE)

grp <- asg$Group[match(rownames(d), asg$IID)]

## If any sample is missing from the assignment file, report which:
if (any(is.na(grp))) {
  cat("Samples with no ADMIXTURE assignment:\n")
  print(rownames(d)[is.na(grp)])
  grp[is.na(grp)] <- "Unassigned"
}

grp <- factor(grp, levels = c("Cluster1", "Cluster2", "Cluster3",
                              "Admixed", "Unassigned"))
grp <- droplevels(grp)

cols <- c("Cluster1"   = "#0000FF",   # blue
          "Cluster2"   = "#FFA500",   # orange
          "Cluster3"   = "#FF0000",   # red
          "Admixed"    = "#00FF00",   # green
          "Unassigned" = "grey50")

tipcol <- cols[as.character(grp)]
names(tipcol) <- rownames(d)

## ---- 3. Build the NJ tree --------------------------------------------------
tree <- nj(as.dist(d))
tree <- ladderize(tree)

tip_colors <- tipcol[tree$tip.label]
stopifnot(!any(is.na(tip_colors)))

## ---- 4. Colour branches by cluster ----------------------------------------
## A branch is coloured only if every tip below it belongs to the same
## cluster. Admixed tips are ignored when judging purity, so a clade that is
## all Cluster1 plus a few admixed individuals still takes the Cluster1
## colour. Set IGNORE_ADMIXED <- FALSE to require strict purity instead.
IGNORE_ADMIXED <- TRUE

ntip  <- length(tree$tip.label)
nedge <- nrow(tree$edge)
edge_colors <- rep("grey60", nedge)

tip_grp <- setNames(as.character(grp)[match(tree$tip.label, rownames(d))],
                    tree$tip.label)

for (i in seq_len(nedge)) {
  node <- tree$edge[i, 2]
  tips <- if (node <= ntip) tree$tip.label[node] else
            extract.clade(tree, node)$tip.label
  regs <- unique(tip_grp[tips])
  if (IGNORE_ADMIXED) regs <- setdiff(regs, c("Admixed", "Unassigned"))
  if (length(regs) == 1) edge_colors[i] <- cols[regs]
}

## ---- 5. Shorten tip names (drop plate-well prefix) ------------------------
tree$tip.label    <- sub("^[A-H][0-9]{2}[_ ]", "", tree$tip.label)
names(tip_colors) <- tree$tip.label

## ---- 6. Version A: labels + dots ------------------------------------------
draw_labeled <- function() {
  plot(tree, type = "fan",
       tip.color    = tip_colors,
       edge.color   = edge_colors,
       edge.width   = EDGE_WIDTH,
       cex          = LABEL_CEX,
       font         = 2,
       label.offset = LABEL_OFFSET,
       no.margin    = TRUE)
  tiplabels(pch = 19, col = tip_colors, cex = DOT_CEX)
  legend("topright", legend = levels(grp), text.font = 2,
         col = cols[levels(grp)], pch = 19, bty = "n", cex = 1.1,
         title = "ADMIXTURE GROUP")
}

pdf("Figure_NJ_cluster_labels.pdf", width = 14, height = 14); draw_labeled(); dev.off()
png("Figure_NJ_cluster_labels.png", width = 14, height = 14,
    units = "in", res = 600);                                 draw_labeled(); dev.off()

## ---- 7. Version B: dots only (main figure) --------------------------------
draw_dots <- function() {
  plot(tree, type = "fan", show.tip.label = FALSE,
       edge.color = edge_colors,
       edge.width = EDGE_WIDTH,
       no.margin  = TRUE)
  tiplabels(pch = 19, col = tip_colors, cex = 1.3)
  legend("topright", legend = levels(grp), text.font = 2,
         col = cols[levels(grp)], pch = 19, bty = "n", cex = 1.2,
         title = "ADMIXTURE GROUP")
}

pdf("Figure_NJ_cluster_dots.pdf", width = 9, height = 9); draw_dots(); dev.off()
png("Figure_NJ_cluster_dots.png", width = 9, height = 9,
    units = "in", res = 600);                              draw_dots(); dev.off()

write.tree(tree, file = "tea_all_NJ.newick")

## ---- 8. Does the tree agree with ADMIXTURE? -------------------------------
## Cut the tree into K groups and cross-tabulate against the ADMIXTURE
## clusters — the same concordance check used for the PCA.
K <- 3
hc  <- hclust(as.dist(d), method = "average")     # UPGMA on the same distances
cut <- cutree(hc, k = K)
tab <- table(ADMIXTURE = grp[match(names(cut), rownames(d))], Tree = cut)
cat("\nADMIXTURE group vs tree cluster:\n"); print(tab)

## ---- 9. Optional: region colours alongside, as a second ring -------------
## Reads popmap.txt and adds an outer ring of region dots, so one figure
## shows both the genetic clusters and the geographic origin.
# popmap <- read.table("popmap.txt", col.names = c("sample","pop","region"))
# reg <- popmap$region[match(ids$V2, popmap$sample)]
# regcols <- c("Caucasus"="#FF0000","EastAsia"="#0000FF",
#              "SouthAsia"="#00FF00","USA"="#FFA500")
# draw_dots()
# tiplabels(pch = 19, col = regcols[as.character(reg)], cex = 1.0, offset = 0.012)
```

## Read Depth
```
## ===========================================================================
## READ DEPTH — summary statistics and boxplot by region
## Input : Tea_96_biallelic.vcf.gz, popmap.txt  (same folder)
## Output: Figure_read_depth.pdf / .png
## Note  : green horizontal line = overall mean read depth (not in legend;
##         describe it in the figure caption)
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/read_depth")

# install.packages("vcfR")
library(vcfR)

## ---- Settings --------------------------------------------------------------
VCF_FILE  <- "Tea_96_biallelic.vcf.gz"
POPMAP    <- "popmap.txt"
Y_MAX     <- 10          # y-axis upper limit
N_SUBSET  <- 5000        # SNPs sampled for the plot (NA = use all)

CEX_SAMPLE <- 0.55       # size of sample names on x-axis
CEX_YAXIS  <- 1.3        # size of y-axis numbers
CEX_LAB    <- 1.6        # size of "Read depth" label
CEX_MAIN   <- 1.8        # size of the title

LINE_COL   <- "#00A651"  # color of the mean-depth line
LINE_WD    <- 2.5        # thickness of the mean-depth line

## ---- 1. Read the VCF and extract read depth --------------------------------
vcf <- read.vcfR(VCF_FILE)
dp  <- extract.gt(vcf, element = "DP", as.numeric = TRUE)

cat("\nDP matrix:", nrow(dp), "SNPs x", ncol(dp), "samples\n")
cat("Non-missing values:", sum(!is.na(dp)), "\n")

## ---- 2. Summary statistics -------------------------------------------------
cat("\n===== Overall read depth =====\n")
print(summary(as.vector(dp)))

dp_sample <- colMeans(dp, na.rm = TRUE)
cat("\n===== Mean read depth per sample =====\n")
print(summary(dp_sample))
cat(sprintf("Mean across samples: %.2f  (range %.2f - %.2f)\n",
            mean(dp_sample), min(dp_sample), max(dp_sample)))

dp_snp <- rowMeans(dp, na.rm = TRUE)
cat("\n===== Mean read depth per SNP =====\n")
print(summary(dp_snp))

## ---- 3. Region colors ------------------------------------------------------
popmap <- read.table(POPMAP, col.names = c("sample", "pop", "region"))
reg    <- popmap$region[match(colnames(dp), popmap$sample)]
if (any(is.na(reg)))
  cat("\nWARNING: no region for:",
      paste(colnames(dp)[is.na(reg)], collapse = ", "), "\n")

pal <- c("Caucasus"  = "#00FF00",     # green
         "EastAsia"  = "#FF0000",     # red
         "SouthAsia" = "#0000FF",     # blue
         "USA"       = "#FFA500")     # orange


boxcol <- pal[reg]
boxcol[is.na(boxcol)] <- "grey80"

## ---- 4. Sample SNPs once so all figures match ------------------------------
set.seed(42)
idx <- if (is.na(N_SUBSET) || N_SUBSET >= nrow(dp)) seq_len(nrow(dp)) else
         sample(nrow(dp), N_SUBSET)
dp_plot <- dp[idx, ]
n <- ncol(dp_plot)

## overall MEAN read depth — drawn as the green reference line
mean_dp <- mean(dp, na.rm = TRUE)
cat(sprintf("\nOverall mean read depth: %.2f\n", mean_dp))

## ---- 5. Draw the figure ----------------------------------------------------
draw_depth <- function() {
  par(mar = c(9, 6, 4, 2))
  boxplot(dp_plot,
          ylim       = c(0, Y_MAX),
          outline    = FALSE,
          col        = boxcol,
          border     = "grey30",
          whisklty   = 1,                     # solid whiskers
          staplelty  = 1,                     # solid caps
          axes       = FALSE,                 # axes drawn separately below
          ann        = FALSE)

  ## green line at the overall mean read depth
  abline(h = mean_dp, col = LINE_COL, lwd = LINE_WD)

  ## x-axis: sample names, small but bold
  axis(1, at = 1:n, labels = colnames(dp_plot), las = 2,
       cex.axis = CEX_SAMPLE, font.axis = 2, tick = TRUE)

  ## y-axis: large bold numbers
  axis(2, las = 1, cex.axis = CEX_YAXIS, font.axis = 2)

  box()
  title(ylab = "Read depth", font.lab = 2, cex.lab = CEX_LAB, line = 3.5)
  title(main = "Read depth per sample", font.main = 2, cex.main = CEX_MAIN)

  ## legend: regions only (mean line described in the caption)
  legend("topleft", legend = names(pal), fill = pal,
         bty = "n", cex = 1.1, text.font = 2)
}

graphics.off()
draw_depth()                                   # on-screen preview

pdf("Figure_read_depth.pdLf", width = 16, height = 7)
draw_depth()
dev.off()

png("Figure_read_depthL.png", width = 16, height = 7, units = "in", res = 600)
draw_depth()
dev.off()

cat("\nSaved: Figure_read_depthL.pdf and Figure_read_depthL.png in", getwd(), "\n")
```