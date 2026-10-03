UPGMA dendrogram of 96 tea accessions

```
## ===========================================================================
## UPGMA DENDROGRAM of 96 tea accessions, coloured by ADMIXTURE cluster
## Compact publication figure: bold labels, axis starting at 0 at the root
##
## Input : tea_all_dist.mdist, tea_all_dist.mdist.id      (PLINK --distance)
##         admixture_K3_cluster_assignments.csv
##         tea_96.vcf                                     (only if BOOTSTRAP)
## Output: Figure_UPGMA_tree_pub.png / .pdf / .tiff, tea_UPGMA.newick
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/4_HeatMap")

library(ape)

## ---- SETTINGS --------------------------------------------------------------
BOOTSTRAP  <- TRUE          # TRUE = add bootstrap support values (needs VCF)
NBOOT      <- 100            # bootstrap replicates (use 1000 for the final run)
NSNP_BOOT  <- 10000          # random SNPs used for bootstrapping
CUTOFF     <- 50             # hide support values below this %
VCF_FILE   <- "/Users/ugawoody/Desktop/pca/Diversity_Study/Tea_96_biallelic.vcf.gz"

FIG_W      <- 6.7            # figure width in inches (journal full width)
FIG_H      <- 8.5            # increase if tip labels overlap
LABEL_CEX  <- 0.42           # tip label size
XLIM_FAC   <- 1.42           # space reserved for labels (lower = more compact)

cols <- c("Cluster1" = "#0000FF",    # blue
          "Cluster2" = "#FFA500",    # orange
          "Cluster3" = "#FF0000")    # red

## ---- 1. Distance matrix and cluster membership ----------------------------
d   <- as.matrix(read.table("tea_all_dist.mdist"))
ids <- read.table("tea_all_dist.mdist.id")            # V1 = FID, V2 = IID
rownames(d) <- colnames(d) <- ids$V2

asg <- read.csv("admixture_K3_cluster_assignments.csv", stringsAsFactors = FALSE)
grp <- asg$Cluster[match(rownames(d), asg$IID)]
names(grp) <- rownames(d)
if (any(is.na(grp))) {
  cat("Not found in the assignment file:\n"); print(rownames(d)[is.na(grp)])
  stop("Sample names do not match.")
}
cat("Accessions per cluster:\n"); print(table(grp))

## ---- 2. Build the UPGMA tree ----------------------------------------------
if (!BOOTSTRAP) {
  
  hc   <- hclust(as.dist(d), method = "average")      # average linkage = UPGMA
  tree <- as.phylo(hc)
  
} else {
  
  library(vcfR); library(poppr)
  
  vcf <- read.vcfR(VCF_FILE)
  gl  <- vcfR2genlight(vcf)
  pop(gl) <- factor(asg$Cluster[match(indNames(gl), asg$IID)])
  
  set.seed(42)
  if (nLoc(gl) > NSNP_BOOT) gl <- gl[, sample(nLoc(gl), NSNP_BOOT)]
  
  cat("Bootstrapping", NBOOT, "replicates on", nLoc(gl), "SNPs...\n")
  tree <- aboot(gl, tree = "upgma", distance = bitwise.dist,
                sample = NBOOT, cutoff = CUTOFF, showtree = FALSE, quiet = FALSE)
}

## ---- 3. Tip colours, then shorten the labels ------------------------------
tip_cols <- unname(cols[grp[tree$tip.label]])
tree$tip.label <- sub("^[A-H][0-9]{2}[_ ]", "", tree$tip.label)

write.tree(tree, file = "tea_UPGMA.newick")

## ---- 4. Compact publication figure ----------------------------------------
draw_pub <- function() {
  par(mar = c(3.2, 0.3, 0.3, 0.3), mgp = c(1.9, 0.5, 0),
      font = 2, font.axis = 2, font.lab = 2)
  
  plot(tree, type = "phylogram", direction = "rightwards",
       tip.color    = tip_cols,
       cex          = LABEL_CEX,
       font         = 2,                       # bold tip labels
       edge.width   = 0.8,
       label.offset = 0.0015,
       x.lim        = c(0, max(node.depth.edgelength(tree)) * XLIM_FAC),
       no.margin    = FALSE)
  
  ## bootstrap values at the nodes (only when BOOTSTRAP = TRUE)
  if (BOOTSTRAP && !is.null(tree$node.label)) {
    nodelabels(tree$node.label, adj = c(1.15, -0.35), frame = "none",
               cex = 0.38, font = 3)
  }
  
  ## axis: 0 at the root on the left, increasing towards the tips
  axisPhylo(side = 1, backward = FALSE, cex.axis = 0.75, font = 2, lwd = 1.1)
  mtext("Genetic distance from root (1 - IBS)",
        side = 1, line = 2.0, font = 2, cex = 0.8)
}

png("1Figure_UPGMA_tree_pub.png", width = FIG_W, height = FIG_H,
    units = "in", res = 600);  draw_pub(); dev.off()

pdf("1Figure_UPGMA_tree_pub.pdf", width = FIG_W, height = FIG_H)
draw_pub(); dev.off()

tiff("1Figure_UPGMA_tree_pub.tiff", width = FIG_W, height = FIG_H,
     units = "in", res = 600, compression = "lzw")
draw_pub(); dev.off()

cat("\nSaved: 1Figure_UPGMA_tree_pub.png / .pdf / .tiff, tea_UPGMA.newick\n")
```

The tree separates the collection into a largely blue upper section (Cluster1: Rog, Ilam, India, Vmed, Sochi), a largely red lower section (Cluster3: UGA, FRS, Yunnan, Rosea, Japanese cultivars, and the large-leaf group), and one tight orange clade (Cluster2: the VM family with AssamTF and UGAbgTF). Family-level groupings are strongly supported (mostly 90–100%), whereas the deep splits separating Cluster1 from Cluster3 lack support, showing that the two large clusters are shallow divisions of a continuous gene pool rather than distinct populations.


Figure [X]. UPGMA dendrogram of 96 tea accessions based on pairwise genetic distance (1 − IBS) calculated from [n] SNPs in PLINK v1.9. Tip colors indicate the three clusters identified by ADMIXTURE at K = 3 (blue, Cluster1; orange, Cluster2; red, Cluster3). Numbers at nodes are bootstrap support values from [100/1000] replicates of [10,000] randomly sampled SNPs; values below 50% are not shown. The scale bar indicates genetic distance from the root.

On the tree itself, I was wrong earlier. I predicted the blue and red tips would be fully interleaved. They aren't. The structure is clearer than the F<sub>ST</sub> of 0.054 led me to expect:

The top third is almost entirely blue (Cluster1): Rog, Ilam, India, Vmed, Sochi, Hawaii, LowlandNepal. That's South Asian and Caucasus material, matching the PC1 gradient in your draft.
The bottom half is almost entirely red (Cluster3): UGA, FRS, Yunnan, Rosea, Yabukita, Yutaka, Korean02, and the large-leaf group (BudyLee, LL01–03, Tetraploid, Bigleaf, AssamST, AssamBT).
The VM family (orange) forms one tight clade, with AssamTF and UGAbgTF attached, exactly as expected.
Only the middle section is mixed, where Korean01, KoreanTri, FairhopeS, Ilam06, IlamTF, MSClone1/2, India13, JasonOlong, MSUS and DaveFave3 (blue) sit among UGA06EF, CarolinaE, MSUBeau, SmallLeaf and TGMTCSL (red).

So the correct reading is that Cluster1 and Cluster3 are shallow but real, with a zone of intermediate accessions between them. That's consistent with a geographic gradient plus admixture, and it fits your 31 admixed accessions in those two clusters. The tree is a better result than I expected, and worth describing positively in the text rather than dismissing.

## UPGMA colored by the region 
```
## ===========================================================================
## UPGMA DENDROGRAM of 96 tea accessions
##  - BLACK branches
##  - accession names + tip dots coloured by REGION (same colours as NJ/PCA)
##
## Input : tea_all_dist.mdist, tea_all_dist.mdist.id      (PLINK --distance)
##         popmap.txt  (sample  pop  region)
##         Tea_96_biallelic.vcf.gz                         (only if BOOTSTRAP)
## Output: Figure_UPGMA_region_blackbranch.png / .pdf / .tiff
##         tea_UPGMA_region.newick
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/4_HeatMap")

library(ape)

## ---- SETTINGS --------------------------------------------------------------
F_POPMAP   <- "/Users/ugawoody/Desktop/pca/PCA/popmap.txt"   # sample pop region

BOOTSTRAP  <- TRUE           # TRUE = add bootstrap support values (needs VCF)
NBOOT      <- 100            # bootstrap replicates (use 1000 for the final run)
NSNP_BOOT  <- 10000          # random SNPs used for bootstrapping
CUTOFF     <- 50             # hide support values below this %
VCF_FILE   <- "/Users/ugawoody/Desktop/pca/Diversity_Study/Tea_96_biallelic.vcf.gz"

STRIP_TUBE_CODE <- FALSE     # FALSE = keep A01_ etc. in names
SHOW_DOTS       <- TRUE      # TRUE = coloured dot at each tip

FIG_W        <- 6.7          # figure width in inches (journal full width)
FIG_H        <- 8.5          # increase if tip labels overlap
LABEL_CEX    <- 0.42         # tip label size
LABEL_OFFSET <- 0.004        # gap between dot and name
DOT_CEX      <- 0.55         # tip dot size
EDGE_WIDTH   <- 1.0          # branch thickness
XLIM_FAC     <- 1.45         # space reserved for labels (lower = more compact)

OUT_NAME   <- "Figure_UPGMA_region_blackbranch"   # output file name (no extension)

region_cols <- c("Caucasus"  = "#00FF00",   # green
                 "EastAsia"  = "#FF0000",   # red
                 "SouthAsia" = "#0000FF",   # blue
                 "USA"       = "#FFA500")   # orange

## ---- 1. Distance matrix and region ----------------------------------------
d   <- as.matrix(read.table("tea_all_dist.mdist"))
ids <- read.table("tea_all_dist.mdist.id", stringsAsFactors = FALSE)
rownames(d) <- colnames(d) <- ids$V2

popmap <- read.table(F_POPMAP, col.names = c("sample", "pop", "region"),
                     stringsAsFactors = FALSE)
region <- popmap$region[match(rownames(d), popmap$sample)]
names(region) <- rownames(d)
if (any(is.na(region))) {
  cat("Not found in popmap.txt:\n"); print(rownames(d)[is.na(region)])
  stop("Sample names do not match.")
}
bad <- setdiff(unique(region), names(region_cols))
if (length(bad) > 0) stop("Region(s) without a colour: ", paste(bad, collapse = ", "))

cat("Accessions per region:\n"); print(table(region))

## ---- 2. Build the UPGMA tree ----------------------------------------------
if (!BOOTSTRAP) {
  
  hc   <- hclust(as.dist(d), method = "average")      # average linkage = UPGMA
  tree <- as.phylo(hc)
  
} else {
  
  library(vcfR); library(poppr)
  
  vcf <- read.vcfR(VCF_FILE)
  gl  <- vcfR2genlight(vcf)
  
  miss_vcf <- setdiff(indNames(gl), names(region))
  if (length(miss_vcf) > 0) {
    cat("VCF samples not in popmap.txt:\n"); print(miss_vcf)
    stop("VCF sample names do not match popmap.txt.")
  }
  pop(gl) <- factor(region[indNames(gl)])
  
  set.seed(42)
  if (nLoc(gl) > NSNP_BOOT) gl <- gl[, sample(nLoc(gl), NSNP_BOOT)]
  
  cat("Bootstrapping", NBOOT, "replicates on", nLoc(gl), "SNPs...\n")
  tree <- aboot(gl, tree = "upgma", distance = bitwise.dist,
                sample = NBOOT, cutoff = CUTOFF, showtree = FALSE, quiet = FALSE)
}

## ---- 3. Tip colours (before renaming tips) --------------------------------
tip_region <- region[tree$tip.label]
tip_cols   <- unname(region_cols[tip_region])
stopifnot(!any(is.na(tip_cols)))

## ---- 4. Tip names ----------------------------------------------------------
if (STRIP_TUBE_CODE)
  tree$tip.label <- sub("^[A-H][0-9]{2}[_ ]", "", tree$tip.label)

write.tree(tree, file = "tea_UPGMA_region.newick")

## ---- 5. Figure ------------------------------------------------------------
draw_pub <- function() {
  par(mar = c(3.2, 0.3, 0.3, 0.3), mgp = c(1.9, 0.5, 0),
      font = 2, font.axis = 2, font.lab = 2)
  
  plot(tree, type = "phylogram", direction = "rightwards",
       tip.color    = tip_cols,                 # names coloured by region
       edge.color   = "black",                  # all branches black
       edge.width   = EDGE_WIDTH,
       cex          = LABEL_CEX,
       font         = 2,                        # bold tip labels
       label.offset = LABEL_OFFSET,
       x.lim        = c(0, max(node.depth.edgelength(tree)) * XLIM_FAC),
       no.margin    = FALSE)
  
  ## region dots at the tips
  if (SHOW_DOTS)
    tiplabels(pch = 21, bg = tip_cols, col = "black", cex = DOT_CEX, lwd = 0.5)
  
  ## bootstrap values at the nodes
  if (BOOTSTRAP && !is.null(tree$node.label)) {
    nodelabels(tree$node.label, adj = c(1.15, -0.35), frame = "none",
               cex = 0.38, font = 3)
  }
  
  ## legend
  legend("bottomright", legend = names(region_cols),
         title = "Region", title.font = 2, title.adj = 0, text.font = 2,
         pt.bg = region_cols, col = "black", pch = 21,
         pt.cex = 1.3, cex = 0.8, bty = "n", inset = c(0.05, 0.01))
  
  ## axis: 0 at the root, increasing towards the tips
  axisPhylo(side = 1, backward = FALSE, cex.axis = 0.75, font = 2, lwd = 1.1)
  mtext("Genetic distance from root (1 - IBS)",
        side = 1, line = 2.0, font = 2, cex = 0.8)
}

print_screen <- TRUE
if (print_screen) draw_pub()                     # preview in the Plots pane

## ---- 6. Save (full paths + check) -----------------------------------------
out_dir <- getwd()
f_png  <- file.path(out_dir, paste0(OUT_NAME, ".png"))
f_pdf  <- file.path(out_dir, paste0(OUT_NAME, ".pdf"))
f_tiff <- file.path(out_dir, paste0(OUT_NAME, ".tiff"))
f_nwk  <- file.path(out_dir, "tea_UPGMA_region.newick")

png(f_png, width = FIG_W, height = FIG_H, units = "in", res = 600)
draw_pub(); dev.off()

pdf(f_pdf, width = FIG_W, height = FIG_H)
draw_pub(); dev.off()

tiff(f_tiff, width = FIG_W, height = FIG_H, units = "in", res = 600,
     compression = "lzw")
draw_pub(); dev.off()

cat("\nFiles written in", out_dir, "(check the time is NOW):\n")
print(file.info(c(f_png, f_pdf, f_tiff, f_nwk))[, "mtime", drop = FALSE])
```
# by Genetic Cluster similar figure style
```
## ===========================================================================
## UPGMA DENDROGRAM of 96 tea accessions
##  - BLACK branches
##  - accession names + tip dots coloured by ADMIXTURE GENETIC CLUSTER
##
## Input : tea_all_dist.mdist, tea_all_dist.mdist.id      (PLINK --distance)
##         admixture_K3_cluster_assignments.csv            (columns IID, Cluster)
##         Tea_96_biallelic.vcf.gz                         (only if BOOTSTRAP)
## Output: Figure_UPGMA_cluster_blackbranch.png / .pdf / .tiff
##         tea_UPGMA_cluster.newick
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/4_HeatMap")

library(ape)

## ---- SETTINGS --------------------------------------------------------------
F_CLUSTER  <- "admixture_K3_cluster_assignments.csv"   # columns: IID, Cluster

BOOTSTRAP  <- TRUE           # TRUE = add bootstrap support values (needs VCF)
NBOOT      <- 100            # bootstrap replicates (use 1000 for the final run)
NSNP_BOOT  <- 10000          # random SNPs used for bootstrapping
CUTOFF     <- 50             # hide support values below this %
VCF_FILE   <- "/Users/ugawoody/Desktop/pca/Diversity_Study/Tea_96_biallelic.vcf.gz"

STRIP_TUBE_CODE <- FALSE     # FALSE = keep A01_ etc. in names
SHOW_DOTS       <- TRUE      # TRUE = coloured dot at each tip

FIG_W        <- 6.7          # figure width in inches (journal full width)
FIG_H        <- 8.5          # increase if tip labels overlap
LABEL_CEX    <- 0.42         # tip label size
LABEL_OFFSET <- 0.004        # gap between dot and name
DOT_CEX      <- 0.55         # tip dot size
EDGE_WIDTH   <- 1.0          # branch thickness
XLIM_FAC     <- 1.45         # space reserved for labels (lower = more compact)

OUT_NAME   <- "Figure_UPGMA_cluster_blackbranch"   # output file name (no extension)

cluster_cols <- c("Cluster1" = "#0000FF",    # blue
                  "Cluster2" = "#FFA500",    # orange
                  "Cluster3" = "#FF0000",    # red
                  "Admixed"  = "#00FF00")    # green (used only if present)

## ---- 1. Distance matrix and cluster membership ----------------------------
d   <- as.matrix(read.table("tea_all_dist.mdist"))
ids <- read.table("tea_all_dist.mdist.id", stringsAsFactors = FALSE)
rownames(d) <- colnames(d) <- ids$V2

asg <- read.csv(F_CLUSTER, stringsAsFactors = FALSE)
asg$Cluster <- trimws(asg$Cluster)

grp <- asg$Cluster[match(rownames(d), asg$IID)]
names(grp) <- rownames(d)
if (any(is.na(grp))) {
  cat("Not found in the cluster file:\n"); print(rownames(d)[is.na(grp)])
  stop("Sample names do not match.")
}
bad <- setdiff(unique(grp), names(cluster_cols))
if (length(bad) > 0) stop("Cluster(s) without a colour: ", paste(bad, collapse = ", "))

## keep only clusters that actually occur (for the legend)
used_cols <- cluster_cols[names(cluster_cols) %in% unique(grp)]

cat("Accessions per cluster:\n"); print(table(grp))

## ---- 2. Build the UPGMA tree ----------------------------------------------
if (!BOOTSTRAP) {

  hc   <- hclust(as.dist(d), method = "average")      # average linkage = UPGMA
  tree <- as.phylo(hc)

} else {

  library(vcfR); library(poppr)

  vcf <- read.vcfR(VCF_FILE)
  gl  <- vcfR2genlight(vcf)

  miss_vcf <- setdiff(indNames(gl), names(grp))
  if (length(miss_vcf) > 0) {
    cat("VCF samples not in the cluster file:\n"); print(miss_vcf)
    stop("VCF sample names do not match the cluster file.")
  }
  pop(gl) <- factor(grp[indNames(gl)])

  set.seed(42)
  if (nLoc(gl) > NSNP_BOOT) gl <- gl[, sample(nLoc(gl), NSNP_BOOT)]

  cat("Bootstrapping", NBOOT, "replicates on", nLoc(gl), "SNPs...\n")
  tree <- aboot(gl, tree = "upgma", distance = bitwise.dist,
                sample = NBOOT, cutoff = CUTOFF, showtree = FALSE, quiet = FALSE)
}

## ---- 3. Tip colours (before renaming tips) --------------------------------
tip_cluster <- grp[tree$tip.label]
tip_cols    <- unname(cluster_cols[tip_cluster])
stopifnot(!any(is.na(tip_cols)))

## ---- 4. Tip names ----------------------------------------------------------
if (STRIP_TUBE_CODE)
  tree$tip.label <- sub("^[A-H][0-9]{2}[_ ]", "", tree$tip.label)

## ---- 5. Figure ------------------------------------------------------------
draw_pub <- function() {
  par(mar = c(3.2, 0.3, 0.3, 0.3), mgp = c(1.9, 0.5, 0),
      font = 2, font.axis = 2, font.lab = 2)

  plot(tree, type = "phylogram", direction = "rightwards",
       tip.color    = tip_cols,                 # names coloured by cluster
       edge.color   = "black",                  # all branches black
       edge.width   = EDGE_WIDTH,
       cex          = LABEL_CEX,
       font         = 2,                        # bold tip labels
       label.offset = LABEL_OFFSET,
       x.lim        = c(0, max(node.depth.edgelength(tree)) * XLIM_FAC),
       no.margin    = FALSE)

  ## cluster dots at the tips
  if (SHOW_DOTS)
    tiplabels(pch = 21, bg = tip_cols, col = "black", cex = DOT_CEX, lwd = 0.5)

  ## bootstrap values at the nodes
  if (BOOTSTRAP && !is.null(tree$node.label)) {
    nodelabels(tree$node.label, adj = c(1.15, -0.35), frame = "none",
               cex = 0.38, font = 3)
  }

  ## legend (bottom right)
  legend("bottomright", legend = names(used_cols),
         title = "Genetic cluster", title.font = 2, title.adj = 0, text.font = 2,
         pt.bg = used_cols, col = "black", pch = 21,
         pt.cex = 1.3, cex = 0.8, bty = "n", inset = c(0.05, 0.01))

  ## axis: 0 at the root, increasing towards the tips
  axisPhylo(side = 1, backward = FALSE, cex.axis = 0.75, font = 2, lwd = 1.1)
  mtext("Genetic distance from root (1 - IBS)",
        side = 1, line = 2.0, font = 2, cex = 0.8)
}

draw_pub()                                       # preview in the Plots pane

## ---- 6. Save (full paths + check) -----------------------------------------
out_dir <- getwd()
f_png  <- file.path(out_dir, paste0(OUT_NAME, ".png"))
f_pdf  <- file.path(out_dir, paste0(OUT_NAME, ".pdf"))
f_tiff <- file.path(out_dir, paste0(OUT_NAME, ".tiff"))
f_nwk  <- file.path(out_dir, "tea_UPGMA_cluster.newick")

write.tree(tree, file = f_nwk)

png(f_png, width = FIG_W, height = FIG_H, units = "in", res = 600)
draw_pub(); dev.off()

pdf(f_pdf, width = FIG_W, height = FIG_H)
draw_pub(); dev.off()

tiff(f_tiff, width = FIG_W, height = FIG_H, units = "in", res = 600,
     compression = "lzw")
draw_pub(); dev.off()

cat("\nFiles written in", out_dir, "(check the time is NOW):\n")
print(file.info(c(f_png, f_pdf, f_tiff, f_nwk))[, "mtime", drop = FALSE])
```
