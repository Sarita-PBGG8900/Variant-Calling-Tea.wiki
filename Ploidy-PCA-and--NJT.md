```
## ===========================================================================
## PCA PLOT — PC1 vs PC2, colored by ploidy level
## Input : tea_pca.eigenvec + tea_pca.eigenval + ploidy.txt
##         ploidy.txt = sample ID + Diploid / Triploid / Tetraploid / Unknown
## Output: PCA_ploidy.pdf / .png / .tiff
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

library(ggplot2)

## ---- SETTINGS: edit these -------------------------------------------------
setwd("/Users/ugawoody/Desktop/pca/3_pca_final/PCA_Ploidy")
getwd()
list.files()

F_EIGENVEC <- "tea_pca.eigenvec"
F_EIGENVAL <- "tea_pca.eigenval"
F_PLOIDY   <- "ploidy.txt"

PT_SIZE    <- 3.6       # point size
PT_OUTLINE <- TRUE      # TRUE = thin black outline around points
ELLIPSE    <- FALSE     # TRUE = 95% ellipses (Unknown is skipped)
LEGEND_POS <- c(0.02, 0.98)   # legend inside, top-left; or "right"
FIG_W <- 8; FIG_H <- 7; DPI <- 600

ploidy_cols <- c("Diploid"    = "#9D00FF",   # electric violet
                 "Triploid"   =  "#DC143C",   # crimson
                 "Tetraploid" = "#00C957",   # emerald
                 "Unknown"    = "grey70")



## ---- 1. Read PCA (works for PLINK 1.9 and PLINK 2) ------------------------
ev <- read.table(F_EIGENVEC, comment.char = "", stringsAsFactors = FALSE)
if (grepl("^#", ev[1, 1])) ev <- ev[-1, ]              # drop plink2 header
colnames(ev) <- c("FID", "IID", paste0("PC", 1:(ncol(ev) - 2)))
for (i in 3:ncol(ev)) ev[[i]] <- as.numeric(ev[[i]])

eig <- scan(F_EIGENVAL, quiet = TRUE)
pve <- round(100 * eig / sum(eig), 1)

dat <- ev[, c("FID", "IID", "PC1", "PC2")]

## ---- 2. Read ploidy (header row optional) ---------------------------------
pl <- read.table(F_PLOIDY, header = FALSE, stringsAsFactors = FALSE)
pl <- pl[, 1:2]
colnames(pl) <- c("sample", "ploidy")
pl$ploidy <- trimws(pl$ploidy)
if (!pl$ploidy[1] %in% names(ploidy_cols)) pl <- pl[-1, ]   # drop header row

## IDs in ploidy.txt that are not in the PCA (usually typos)
missing_ids <- setdiff(pl$sample, dat$IID)
if (length(missing_ids) > 0)
  warning("IDs in ploidy.txt not found in PCA: ", paste(missing_ids, collapse = ", "))

dat$Ploidy <- pl$ploidy[match(dat$IID, pl$sample)]
dat$Ploidy[is.na(dat$Ploidy)] <- "Unknown"           # PCA samples not listed

bad <- setdiff(unique(dat$Ploidy), names(ploidy_cols))
if (length(bad) > 0)
  stop("Unexpected ploidy value(s): ", paste(bad, collapse = ", "),
       "\nCheck spelling in ploidy.txt (Diploid, Triploid, Tetraploid, Unknown)")

dat$Ploidy <- factor(dat$Ploidy, levels = names(ploidy_cols))

## draw Unknown first so colored points sit on top
dat <- dat[order(dat$Ploidy == "Unknown", decreasing = TRUE), ]

## ---- 3. Theme (same as the other PCA figures) -----------------------------
th <- theme_bw(base_size = 14) +
  theme(panel.border         = element_rect(colour = "black", fill = NA, linewidth = 1.1),
        panel.grid.major     = element_line(colour = "grey90", linewidth = 0.4),
        panel.grid.minor     = element_blank(),
        axis.title           = element_text(face = "bold", size = 17, colour = "black"),
        axis.text            = element_text(face = "bold", size = 14, colour = "black"),
        axis.ticks           = element_line(colour = "black", linewidth = 0.9),
        legend.title         = element_text(face = "bold", size = 15),
        legend.text          = element_text(face = "bold", size = 13),
        legend.key           = element_blank(),
        legend.background    = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.position      = LEGEND_POS,
        legend.justification = c(0, 1),
        plot.margin          = margin(12, 14, 10, 12))

## ---- 4. Plot --------------------------------------------------------------
p <- ggplot(dat, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.7) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.7)

if (ELLIPSE)
  p <- p + stat_ellipse(data = subset(dat, Ploidy != "Unknown"),
                        aes(colour = Ploidy, group = Ploidy),
                        type = "norm", level = 0.95, linewidth = 0.9,
                        show.legend = FALSE)

if (PT_OUTLINE) {
  p <- p +
    geom_point(aes(fill = Ploidy), shape = 21, colour = "black",
               stroke = 0.4, size = PT_SIZE, alpha = 0.95) +
    scale_fill_manual(values = ploidy_cols, name = "Ploidy", drop = FALSE) +
    scale_colour_manual(values = ploidy_cols, guide = "none") +
    guides(fill = guide_legend(override.aes = list(size = 4.5)))
} else {
  p <- p +
    geom_point(aes(colour = Ploidy), shape = 16, size = PT_SIZE, alpha = 0.95) +
    scale_colour_manual(values = ploidy_cols, name = "Ploidy", drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 4.5)))
}

p <- p +
  labs(x = paste0("PC1 (", pve[1], "%)"),
       y = paste0("PC2 (", pve[2], "%)")) +
  th

print(p)

## ---- 5. Save --------------------------------------------------------------
ggsave("PCA_ploidy.pdf",  p, width = FIG_W, height = FIG_H)
ggsave("PCA_ploidy.png",  p, width = FIG_W, height = FIG_H, dpi = DPI)
ggsave("PCA_ploidy.tiff", p, width = FIG_W, height = FIG_H, dpi = DPI,
       compression = "lzw")

## ---- 6. Summary -----------------------------------------------------------
cat("\nPloidy counts:\n"); print(table(dat$Ploidy))
cat("\nVariance explained (%):\n")
print(setNames(pve[1:min(10, length(pve))], paste0("PC", 1:min(10, length(pve)))))
cat("\nSaved: PCA_ploidy.pdf / .png / .tiff\n")

```

## NJT (by ploidy levels)
```## ===========================================================================
## NEIGHBOR-JOINING TREE — colored by PLOIDY
##  - dots + branches colored by ploidy (Diploid / Triploid / Tetraploid)
##  - Unknown samples in grey
##  - tube codes (A01 ...) included in tip names
##
## Input : tea_all_dist.mdist + tea_all_dist.mdist.id   (PLINK --distance)
##         ploidy.txt  (sample ID + Diploid / Triploid / Tetraploid / Unknown)
## Output: NJ_ploidy_black_labels.pdf / .png
##         NJ_ploidy_colored_labels.pdf / .png
##         tea_all_NJ_ploidy.newick
##
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

setwd("/Users/ugawoody/Desktop/pca/NJT")

library(ape)

dist_file   <- "tea_all_dist.mdist"
id_file     <- "tea_all_dist.mdist.id"
ploidy_file <- "ploidy.txt"          # full path if it is in another folder

## ---- Appearance settings --------------------------------------------------
LABEL_CEX    <- 0.70     # tip name size
LABEL_OFFSET <- 0.010    # gap between dot and name
EDGE_WIDTH   <- 2.2      # branch thickness
DOT_CEX      <- 1.4      # dot size
LEGEND_INSET <- c(0.06, 0.08)   # c(move left, move down)

## TRUE  = a clade is colored if all its KNOWN tips share one ploidy
##         (Unknown tips are ignored when deciding the clade color)
## FALSE = a clade is colored only if ALL tips share one ploidy (strict)
IGNORE_UNKNOWN <- FALSE

ploidy_cols <- c("Diploid"    = "#9D00FF",   # electric violet
                 "Triploid"   =  "#DC143C",   # crimson
                 "Tetraploid" = "#00C957",   # emerald
                 "Unknown"    = "grey70")

## ---- 1. Read the distance matrix ------------------------------------------
d   <- as.matrix(read.table(dist_file))
ids <- read.table(id_file, stringsAsFactors = FALSE)   # V1 = FID, V2 = IID
rownames(d) <- colnames(d) <- ids$V2

## ---- 1b. Tube / well codes for tip names -----------------------------------
well_pattern <- "[A-H][0-9]{1,2}"
get_well <- function(x) {
  out <- rep(NA_character_, length(x))
  hit <- grepl(well_pattern, x)
  out[hit] <- regmatches(x, regexpr(well_pattern, x))
  out
}
tube <- get_well(ids$V1)
tube[is.na(tube)] <- get_well(ids$V2)[is.na(tube)]

has_code <- !is.na(tube) & mapply(grepl, tube, ids$V2, fixed = TRUE)
display_label <- ifelse(is.na(tube) | has_code, ids$V2, paste0(tube, "_", ids$V2))
names(display_label) <- ids$V2

## ---- 2. Read ploidy (header row optional) ---------------------------------
pl <- read.table(ploidy_file, header = FALSE, stringsAsFactors = FALSE)[, 1:2]
colnames(pl) <- c("sample", "ploidy")
pl$ploidy <- trimws(pl$ploidy)
if (!pl$ploidy[1] %in% names(ploidy_cols)) pl <- pl[-1, ]   # drop header row

missing_ids <- setdiff(pl$sample, rownames(d))
if (length(missing_ids) > 0)
  warning("IDs in ploidy.txt not found in tree: ", paste(missing_ids, collapse = ", "))

ploidy <- pl$ploidy[match(rownames(d), pl$sample)]
ploidy[is.na(ploidy)] <- "Unknown"                 # samples not listed

bad <- setdiff(unique(ploidy), names(ploidy_cols))
if (length(bad) > 0)
  stop("Unexpected ploidy value(s): ", paste(bad, collapse = ", "))

ploidy <- factor(ploidy, levels = names(ploidy_cols))
names(ploidy) <- rownames(d)

cat("\nPloidy counts:\n"); print(table(ploidy))

## ---- 3. Build the neighbor-joining tree ------------------------------------
tree <- nj(as.dist(d))
tree <- ladderize(tree)

tip_ploidy <- as.character(ploidy[tree$tip.label])
names(tip_ploidy) <- tree$tip.label
tip_colors <- ploidy_cols[tip_ploidy]
stopifnot(!any(is.na(tip_colors)))

## ---- 4. Color the BRANCHES by ploidy ---------------------------------------
ntip  <- length(tree$tip.label)
nedge <- nrow(tree$edge)
edge_colors <- rep("grey60", nedge)

for (i in seq_len(nedge)) {
  node <- tree$edge[i, 2]
  tips <- if (node <= ntip) tree$tip.label[node] else
    extract.clade(tree, node)$tip.label
  regs <- unique(tip_ploidy[tips])
  if (IGNORE_UNKNOWN) regs <- setdiff(regs, "Unknown")
  if (length(regs) == 1 && regs != "Unknown") edge_colors[i] <- ploidy_cols[regs]
}

## ---- 5. Tree copy with tube codes in the names -----------------------------
tree_plot <- tree
tree_plot$tip.label <- display_label[tree$tip.label]

## label colors for the colored version (Unknown names darker so readable)
label_colors <- tip_colors
label_colors[tip_ploidy == "Unknown"] <- "grey45"

## ---- 6. Drawing function ---------------------------------------------------
draw_tree <- function(lab_col) {
  plot(tree_plot, type = "fan",
       tip.color    = lab_col,
       edge.color   = edge_colors,
       edge.width   = EDGE_WIDTH,
       cex          = LABEL_CEX,
       font         = 2,
       label.offset = LABEL_OFFSET,
       no.margin    = TRUE)
  tiplabels(pch = 21, bg = tip_colors, col = "black", cex = DOT_CEX)
  legend("topright", legend = names(ploidy_cols), text.font = 2,
         pt.bg = ploidy_cols, col = "black", pch = 21,
         pt.cex = 1.6, cex = 1.1, bty = "n", inset = LEGEND_INSET)
}

## ---- 7. Save both versions -------------------------------------------------
pdf("NJ_ploidy_black_labels.pdf", width = 14, height = 14); draw_tree("black"); dev.off()
png("NJ_ploidy_black_labels.png", width = 14, height = 14,
    units = "in", res = 600);                               draw_tree("black"); dev.off()

pdf("NJ_ploidy_colored_labels.pdf", width = 14, height = 14); draw_tree(label_colors); dev.off()
png("NJ_ploidy_colored_labels.png", width = 14, height = 14,
    units = "in", res = 600);                                 draw_tree(label_colors); dev.off()

## ---- 8. Save tree file -----------------------------------------------------
write.tree(tree_plot, file = "tea_all_NJ_ploidy.newick")

cat("\nSaved:\n",
    "  NJ_ploidy_black_labels.pdf / .png\n",
    "  NJ_ploidy_colored_labels.pdf / .png\n",
    "  tea_all_NJ_ploidy.newick\n")
```