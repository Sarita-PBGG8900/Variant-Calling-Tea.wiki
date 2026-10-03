
## ADMIXTURE BAR PLOT (K = 3) — styled to match the STRUCTURE K=3 figure
Input : tea_admix.3.Q, tea_admix.fam(96-sample set)
popmap.txt  (only needed if GROUP_BY = "region")
Output: Figure_ADMIXTURE_K3.pdf / .png + assignment table

```
setwd("/Users/ugawoody/Desktop/pca/5_admix_3_clus")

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
split(out$sample, out$assignment)
```
```
split(out$sample, out$assignment)
```
```
Cluster1
 [1] "BC01TF"       "Vmed08"       "BC02Purple"   "India1202"    "Vmed02"       "Rog2"         "Vmed03"      
 [8] "ChiaTsao"     "Ilam05"       "Vmed04"       "India05"      "Rog5"         "Vmed05"       "Bulldog1"    
[15] "Ilam22"       "Rog6"         "Hawaii"       "Vmed06"       "Ilam06"       "India09"      "Vmed07"      
[22] "Rog1"         "Ilam02"       "LowlandNepal" "Ilam03"       "Rog3"         "IlamTF"       "SochiN"      
[29] "India13"      "India11"      "DaveFave3"    "MSUS"         "SuperSochi"   "Vmed55"       "JasonOlong"  
[36] "MSUSL"        "SochiSA"      "Vmed01"       "FairhopeS"    "KoreanTri"    "MSClone2"     "Korean01"    
[43] "MSClone1"    

$Cluster2
 [1] "AssamTF" "VMM"     "VM02"    "VM03"    "VM04"    "VM05"    "VM06"    "VM07"    "VM08"    "UGAbgTF"

$Cluster3
 [1] "LL01"       "UGA52MP"    "LL02"       "UGA68MP"    "LL03"       "FRS02"      "UGA90EF"    "Tetraploid"
 [9] "DaveFave1"  "FRS01"      "FRS04"      "TGMTCBL"    "BudyLee"    "DaveFave2"  "YunnanER"   "UGA19EF"   
[17] "Bigleaf"    "India08"    "UGA90TF"    "AssamST"    "AssamBT"    "Rosea"      "UGA19TF"    "UGA47MP"   
[25] "UGAbgYL"    "India04"    "SLR02"      "RoseaER"    "YunnanSJ"   "Yabukita"   "UGA46MP"    "UGA02EF"   
[33] "TGMTCSL"    "UGA04EF"    "SmallLeaf"  "Korean02"   "MSUBeau"    "Gangwondo"  "India06"    "Yutaka"    
[41] "CarolinaE"  "Rosea02"    "UGA06EF"   
```
```
===== Cluster x Region =====
          Region
Cluster    Caucasus EastAsia SouthAsia USA
  Cluster1        8       10        14  11
  Cluster2        0        0         1   9
  Cluster3        0       21         5  17
```

## PCA with admix (cluster 1, 2 and 3)
```
library(ggplot2)

setwd("/Users/ugawoody/Desktop/pca/3_pca_final")

K <- 3

## PCA
ev <- read.table("tea_pca.eigenvec")
colnames(ev) <- c("FID", "IID", paste0("PC", 1:(ncol(ev) - 2)))
eig <- scan("tea_pca.eigenval")
pve <- round(eig / sum(eig) * 100, 1)

## ADMIXTURE: assign each individual to its highest-Q cluster
Q   <- read.table(paste0("tea_admix.", K, ".Q"))
fam <- read.table("tea_admix.fam")
Q$IID     <- fam$V2
Q$Cluster <- factor(paste0("Cluster", max.col(Q[, 1:K])))

dat <- merge(ev, Q[, c("IID", "Cluster")], by = "IID")

## Plot
cols <- c("Cluster1" = "#0000FF", "Cluster2" = "#FFA500", "Cluster3" = "#FF0000")

p <- ggplot(dat, aes(PC1, PC2, colour = Cluster)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_point(size = 3.5) +
  scale_colour_manual(values = cols) +
  labs(x = paste0("PC1 (", pve[1], "%)"),
       y = paste0("PC2 (", pve[2], "%)")) +
  theme_bw(base_size = 14) +
  theme(axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"))

ggsave("PCA_by_cluster.png", p, width = 8, height = 7, dpi = 300)
```
## PCA with recent plot 
```
library(ggplot2)

setwd("/Users/ugawoody/Desktop/pca/3_pca_final")

K <- 3

## PCA
ev <- read.table("tea_pca.eigenvec")
colnames(ev) <- c("FID", "IID", paste0("PC", 1:(ncol(ev) - 2)))
eig <- scan("tea_pca.eigenval")
pve <- round(eig / sum(eig) * 100, 1)

## ADMIXTURE: assign each individual to its highest-Q cluster
Q   <- read.table(paste0("tea_admix.", K, ".Q"))
fam <- read.table("tea_admix.fam")
Q$IID     <- fam$V2
Q$Cluster <- factor(paste0("Cluster", max.col(Q[, 1:K])))

dat <- merge(ev, Q[, c("IID", "Cluster")], by = "IID")

p <- ggplot(dat, aes(PC1, PC2, colour = Cluster)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_point(size = 3.5) +
  scale_colour_manual(values = cols) +
  labs(x = paste0("PC1 (", pve[1], "%)"),
       y = paste0("PC2 (", pve[2], "%)")) +
  theme_bw(base_size = 14) +
  library(ggplot2)

setwd("/Users/ugawoody/Desktop/pca/3_pca_final")

K <- 3

## ---- PCA ----
ev <- read.table("tea_pca.eigenvec")
colnames(ev) <- c("FID", "IID", paste0("PC", 1:(ncol(ev) - 2)))
eig <- scan("tea_pca.eigenval")
pve <- round(eig / sum(eig) * 100, 1)

## ---- ADMIXTURE: each individual goes to its highest-Q cluster ----
Q   <- read.table(paste0("tea_admix.", K, ".Q"))
fam <- read.table("tea_admix.fam")
Q$IID     <- fam$V2
Q$Cluster <- factor(paste0("Cluster", max.col(Q[, 1:K], ties.method = "first")),
                    levels = paste0("Cluster", 1:K))

dat <- merge(ev, Q[, c("IID", "Cluster")], by = "IID")
print(table(dat$Cluster))

## ---- Colours ----
cols <- c("Cluster1" = "#0000FF",    # blue
          "Cluster2" = "#FFA500",    # orange
          "Cluster3" = "#FF0000")    # red

## ---- Theme ----
th <- theme_bw(base_size = 14) +
  theme(panel.border      = element_rect(colour = "black", fill = NA, linewidth = 1.1),
        panel.grid.major  = element_line(colour = "grey88", linewidth = 0.5),
        panel.grid.minor  = element_blank(),
        axis.title        = element_text(face = "bold", size = 17, colour = "black"),
        axis.text         = element_text(face = "bold", size = 14, colour = "black"),
        axis.ticks        = element_line(colour = "black", linewidth = 0.9),
        legend.title      = element_text(face = "bold", size = 15),
        legend.text       = element_text(face = "bold", size = 13),
        legend.key        = element_blank(),
        legend.background = element_blank(),
        legend.position      = c(0.05, 0.88),     # legend inside, top-left
        legend.justification = c(0, 0.5),
        plot.margin       = margin(12, 14, 10, 12))

## ---- Plot ----
p1 <- ggplot(dat, aes(PC1, PC2, colour = Cluster)) +
  geom_vline(xintercept = 0, colour = "grey25", linewidth = 0.8) +
  geom_hline(yintercept = 0, colour = "grey25", linewidth = 0.8) +
  geom_point(size = 3.6, shape = 16) +
  scale_colour_manual(values = cols, name = "Cluster") +
  labs(x = paste0("PC1 (", pve[1], "%)"),
       y = paste0("PC2 (", pve[2], "%)")) +
  th

ggsave("PCA_by_cluster.png",  p1, width = 8, height = 7, dpi = 300)
ggsave("PCA_by_cluster.tiff", p1, width = 8, height = 7, dpi = 300)
```

## NEIGHBOR-JOINING TREE coloured by ADMIXTURE cluster (3 clusters, no admixed)

```
setwd("/Users/ugawoody/Desktop/pca/NJT")
library(ape)

K <- 3

## ---- Input files ----
dist_file <- "tea_all_dist.mdist"
id_file   <- "tea_all_dist.mdist.id"
q_file    <- "/Users/ugawoody/Desktop/pca/3_pca_final/tea_admix.3.Q"
fam_file  <- "/Users/ugawoody/Desktop/pca/3_pca_final/tea_admix.fam"

## ---- Appearance ----
LABEL_CEX    <- 0.70
LABEL_OFFSET <- 0.006
EDGE_WIDTH   <- 2.2
DOT_CEX      <- 0.8

## ---- 1. Distance matrix ----
d   <- as.matrix(read.table(dist_file))
ids <- read.table(id_file)                       # V2 = sample ID
rownames(d) <- colnames(d) <- ids$V2

## ---- 2. ADMIXTURE cluster = highest Q value ----
Q   <- read.table(q_file)
fam <- read.table(fam_file)
stopifnot(nrow(Q) == nrow(fam))

clus <- paste0("Cluster", max.col(Q[, 1:K], ties.method = "first"))
names(clus) <- fam$V2

grp <- clus[rownames(d)]

## report any sample in the tree that is not in the ADMIXTURE run
if (any(is.na(grp))) {
  cat("Samples with no ADMIXTURE result:\n")
  print(rownames(d)[is.na(grp)])
  grp[is.na(grp)] <- "Unassigned"
}

grp <- droplevels(factor(grp, levels = c(paste0("Cluster", 1:K), "Unassigned")))

cols <- c("Cluster1"   = "#0000FF",   # blue
          "Cluster2"   = "#FFA500",   # orange
          "Cluster3"   = "#FF0000",   # red
          "Unassigned" = "grey50")

tipcol <- cols[as.character(grp)]
names(tipcol) <- rownames(d)

## ---- 3. Build the NJ tree ----
tree <- nj(as.dist(d))
tree <- ladderize(tree)

tip_colors <- tipcol[tree$tip.label]
stopifnot(!any(is.na(tip_colors)))

## ---- 4. Colour branches: coloured only if all tips below are one cluster ----
ntip  <- length(tree$tip.label)
nedge <- nrow(tree$edge)
edge_colors <- rep("grey60", nedge)

tip_grp <- setNames(as.character(grp[tree$tip.label]), tree$tip.label)

for (i in seq_len(nedge)) {
  node <- tree$edge[i, 2]
  tips <- if (node <= ntip) tree$tip.label[node] else
    extract.clade(tree, node)$tip.label
  g <- unique(tip_grp[tips])
  if (length(g) == 1) edge_colors[i] <- cols[g]
}

## ---- 5. Shorten tip names (drop plate-well prefix, e.g. "A09_") ----
tree$tip.label    <- sub("^[A-H][0-9]{2}[_ ]", "", tree$tip.label)
names(tip_colors) <- tree$tip.label

## ---- 6. Version A: labels + dots ----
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
         title = "ADMIXTURE CLUSTER")
}

pdf("Figure_NJ_cluster_labelsR.pdf", width = 14, height = 14); draw_labeled(); dev.off()
png("Figure_NJ_cluster_labelsR.png", width = 14, height = 14,
    units = "in", res = 600);                                 draw_labeled(); dev.off()

## ---- 7. Version B: dots only ----
draw_dots <- function() {
  plot(tree, type = "fan", show.tip.label = FALSE,
       edge.color = edge_colors,
       edge.width = EDGE_WIDTH,
       no.margin  = TRUE)
  tiplabels(pch = 19, col = tip_colors, cex = 1.3)
  legend("topright", legend = levels(grp), text.font = 2,
         col = cols[levels(grp)], pch = 19, bty = "n", cex = 1.2,
         title = "ADMIXTURE CLUSTER")
}

pdf("Figure_NJ_cluster_dotsRecent.pdf", width = 9, height = 9); draw_dots(); dev.off()
png("Figure_NJ_cluster_dotsR.png", width = 9, height = 9,
    units = "in", res = 600);                              draw_dots(); dev.off()

write.tree(tree, file = "tea_all_NJ.newick")
```
## Weighted neighbour-joining distance heatmap
## Sidebar coloured by the 3 ADMIXTURE clusters (highest Q, no admixed group)
## pictures were saved in the 3_pca_final

```
install.packages("gplots")
library(gplots)

setwd("/Users/ugawoody/Desktop/pca/4_HeatMap")

K <- 3

## ---- Input files ----
dist_file <- "tea_all_dist.mdist"
id_file   <- "tea_all_dist.mdist.id"
q_file    <- "/Users/ugawoody/Desktop/pca/3_pca_final/tea_admix.3.Q"
fam_file  <- "/Users/ugawoody/Desktop/pca/3_pca_final/tea_admix.fam"

strip_well <- function(x) sub("^[A-H][0-9]{2}[_ ]", "", x)

## ---- 1. Distance matrix ----
d   <- as.matrix(read.table(dist_file))
ids <- read.table(id_file)
rownames(d) <- colnames(d) <- strip_well(ids$V2)

## ---- 2. ADMIXTURE cluster = highest Q value ----
Q   <- read.table(q_file)
fam <- read.table(fam_file)
stopifnot(nrow(Q) == nrow(fam))

clus <- paste0("Cluster", max.col(Q[, 1:K], ties.method = "first"))
names(clus) <- strip_well(fam$V2)

grp <- clus[rownames(d)]
if (any(is.na(grp))) {
  cat("Samples with no ADMIXTURE result (shown in grey):\n")
  print(rownames(d)[is.na(grp)])
}
cat("\nAccessions per cluster:\n"); print(table(grp, useNA = "ifany"))

gcols <- c("Cluster1" = "#0000FF",    # blue
           "Cluster2" = "#FFA500",    # orange
           "Cluster3" = "#FF0000")    # red

side <- unname(gcols[grp])
side[is.na(side)] <- "grey70"

## legend entries: the 3 clusters, plus "Unassigned" only if needed
leg_names <- names(gcols)
leg_cols  <- unname(gcols)
if (any(is.na(grp))) {
  leg_names <- c(leg_names, "Unassigned")
  leg_cols  <- c(leg_cols, "grey70")
}

## ---- 3. Rescale colours to the real range of distances ----
d_plot <- d
diag(d_plot) <- NA
rng <- range(d_plot, na.rm = TRUE)
brk <- seq(rng[1], rng[2], length.out = 65)
cat("Distance range (off-diagonal):", round(rng, 4), "\n")

heat_cols <- colorRampPalette(
  c("#7F0000", "#E4002B", "#FF8C00", "#FFD700", "#FFFFE0"))(64)

## ---- 4. Heatmap ----
LINKAGE     <- "ward.D2"     # "mcquitty" (WPGMA), "average" (UPGMA), "ward.D2"
SHOW_LABELS <- TRUE          # FALSE for a clean main figure
## turns each name into a bold label
bold_lab <- function(x) as.expression(lapply(x, function(s) bquote(bold(.(s)))))
draw <- function() {
  heatmap.2(d_plot,
            distfun       = function(z) as.dist(replace(z, is.na(z), 0)),
            hclustfun     = function(z) hclust(z, method = LINKAGE),
            symm          = TRUE,
            trace         = "none",
            density.info  = "histogram",
            denscol       = "black",
            col           = heat_cols,
            breaks        = brk,
            na.color      = "white",
            RowSideColors = side,
            ColSideColors = side,
            labRow        = if (SHOW_LABELS) rownames(d_plot) else FALSE,
            labCol        = if (SHOW_LABELS) colnames(d_plot) else FALSE,
            key.title     = NA,
            key.xlab      = "Genetic distance",
            keysize       = 1.0,
            key.par       = list(mar = c(3.6, 3.0, 1.6, 0.5)),
            cexRow        = 0.40,
            cexCol        = 0.40,
            margins       = c(8, 9))
  
  par(xpd = NA)
  legend(x = grconvertX(0.02, "ndc", "user"),
         y = grconvertY(0.74, "ndc", "user"),
         legend = leg_names, fill = leg_cols, border = NA,
         bty = "n", cex = 0.6, title = "ADMIXTURE CLUSTER", title.adj = 0)
}

png("Figure_distance_heatmap_3clusters.png", width = 12, height = 11,
    units = "in", res = 600)
draw(); dev.off()

pdf("Figure_distance_heatmap_3clusters.pdf", width = 12, height = 11)
draw(); dev.off()

cat("Saved Figure_distance_heatmap_3clusters.png / .pdf\n")
```
