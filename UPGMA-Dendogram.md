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


