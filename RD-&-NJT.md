## Read Depth
```
## ===========================================================================
## READ DEPTH — summary statistics and boxplot by region
## Input : Tea_96_biallelic.vcf.gz, popmap.txt  (same folder)
## Output: Figure_read_depthL.pdf / .png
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

## NJT (previous based on region). Here, colors were fixed according to Admixture (recent update)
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
# install.packages("ape")     # run once if needed
library(ape)

dist_file <- "tea_all_dist.mdist"     # 96-sample set; tea_v2_dist.mdist for 81
id_file   <- "tea_all_dist.mdist.id"

## ---- Appearance settings (tweak these if needed) --------------------------
LABEL_CEX    <- 0.70     # tip name size       (smaller if names crowd)
LABEL_OFFSET <- 0.010    # gap between dot and name
EDGE_WIDTH   <- 2.2      # branch thickness    (higher = bolder lines)
DOT_CEX      <- 1.4     # dot size on labeled figure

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
  legend(x = usr[2] * 0.70, y = usr[4] * 0.95,
         legend = levels(region), text.font = 2,
         col = cols[levels(region)], pch = 19, bty = "n", cex = 1.5)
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
```
## NJT Updated version with a few changes 

```
## ===========================================================================
## NEIGHBOR-JOINING TREE — FINAL v3 (Yadav et al. Fig. 3A style)
##
##  - BOLD tip labels, colored by region
##  - BOLD (thick) branches, colored by region where a clade is region-pure
##  - plate-well prefixes not stripped, labels offset so dots don't overlap text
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

# install.packages("ape")     # run once if needed
library(ape)

dist_file <- "tea_all_dist.mdist"     # 96-sample set; tea_v2_dist.mdist for 81
id_file   <- "tea_all_dist.mdist.id"

## ---- Appearance settings (tweak these if needed) --------------------------
LABEL_CEX    <- 0.70     # tip name size       (smaller if names crowd)
LABEL_OFFSET <- 0.010    # gap between dot and name
EDGE_WIDTH   <- 2.2      # branch thickness    (higher = bolder lines)
DOT_CEX      <- 1.4      # dot size on labeled figure

## ---- 1. Read the distance matrix ------------------------------------------
d   <- as.matrix(read.table(dist_file))
ids <- read.table(id_file)                         # V1 = FID, V2 = IID
rownames(d) <- colnames(d) <- ids$V2

## ---- 1b. Get the tube / well code for each sample --------------------------
## Pulls a code like A01 ... H12 out of the FID (V1) or IID (V2) in the .id file.
well_pattern <- "[A-H][0-9]{1,2}"

get_well <- function(x) {
  m <- regmatches(x, regexpr(well_pattern, x))
  out <- rep(NA_character_, length(x))
  out[grepl(well_pattern, x)] <- m
  out
}

tube <- get_well(ids$V1)                     # try FID first
tube[is.na(tube)] <- get_well(ids$V2)[is.na(tube)]   # then IID

## If your tube codes are in a separate file instead, use this:
##   tubes <- read.table("tube_codes.txt", col.names = c("sample", "tube"))
##   tube  <- tubes$tube[match(ids$V2, tubes$sample)]

names(tube) <- ids$V2
if (any(is.na(tube))) warning("No tube code found for: ",
                              paste(ids$V2[is.na(tube)], collapse = ", "))

## Label shown on the tree, e.g. "A01_TeaSample12"
## Label shown on the tree: only add the tube code if the name doesn't already have it
has_code <- !is.na(tube) & mapply(grepl, tube, ids$V2, fixed = TRUE)

display_label <- ifelse(is.na(tube) | has_code,
                        ids$V2,                         # already has the code, keep as is
                        paste0(tube, "_", ids$V2))      # add the code to the front
names(display_label) <- ids$V2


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



## ---- 6. Version A: black labels + colored branches + colored dots --------
tree_plot <- tree
tree_plot$tip.label <- display_label[tree$tip.label]   # add tube codes

draw_labeled <- function() {
  plot(tree_plot, type = "fan",
       tip.color    = "black",                     # black sample names
       edge.color   = edge_colors,                 # region-colored branches
       edge.width   = EDGE_WIDTH,
       cex          = LABEL_CEX,
       font         = 2.5,
       label.offset = LABEL_OFFSET,
       no.margin    = TRUE)
  tiplabels(pch = 19, col = tip_colors, cex = DOT_CEX)   # region-colored dots
  usr <- par("usr")                       # plot limits: x1, x2, y1, y2
  legend(x = usr[2] * 0.70, y = usr[4] * 0.95,
         legend = levels(region), text.font = 2,
         col = cols[levels(region)], pch = 19, bty = "n", cex = 1.5)
}


pdf("Figure_NJ_tree_labels.pdf", width = 14, height = 14); draw_labeled(); dev.off()
png("Figure_NJ_tree_labels.png", width = 14, height = 14,
    units = "in", res = 600);                      draw_labeled(); dev.off()



## ---- 7. Version B: region-colored labels + colored branches + colored dots --
draw_colored <- function() {
  plot(tree_plot, type = "fan",
       tip.color    = tip_colors,                  # labels colored by region
       edge.color   = edge_colors,                 # region-colored branches
       edge.width   = EDGE_WIDTH,
       cex          = LABEL_CEX,
       font         = 2.5,
       label.offset = LABEL_OFFSET,
       no.margin    = TRUE)
  tiplabels(pch = 19, col = tip_colors, cex = DOT_CEX)   # region-colored dots
  usr <- par("usr")                       # plot limits: x1, x2, y1, y2
  legend(x = usr[2] * 0.70, y = usr[4] * 0.95,
         legend = levels(region), text.font = 2,
         col = cols[levels(region)], pch = 19, bty = "n", cex = 1.5)
}

pdf("Figure_NJ_tree_colored_labels.pdf", width = 14, height = 14); draw_colored(); dev.off()
png("Figure_NJ_tree_colored_labels.png", width = 14, height = 14,
    units = "in", res = 600);                              draw_colored(); dev.off()


```