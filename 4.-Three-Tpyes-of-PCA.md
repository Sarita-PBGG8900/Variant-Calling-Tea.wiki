```
## ===========================================================================
## PCA FIGURES — three matching plots (PC1 vs PC2)
##   A. colored by ADMIXTURE genetic cluster (dominant cluster, all samples)
##   B. colored by ADMIXTURE cluster + "Admixed" (max Q < threshold)
##   C. colored by geographic region (same colors as NJ tree)
##
## Output: PCA_A_cluster.pdf/.png/.tiff
##         PCA_B_cluster_admixed.pdf/.png/.tiff
##         PCA_C_region.pdf/.png/.tiff
##         PCA_combined_ABC.pdf/.png/.tiff   (if patchwork is installed)
##
## RUN WITH: Cmd+Shift+S (Source)
## ===========================================================================

library(ggplot2)

## ---- SETTINGS: edit these -------------------------------------------------
setwd("/Users/ugawoody/Desktop/pca/3_pca_final")

F_EIGENVEC <- "tea_pca.eigenvec"
F_EIGENVAL <- "tea_pca.eigenval"
K          <- 3                                   # must match your .Q file
F_Q        <- paste0("tea_admix.", K, ".Q")
F_FAM      <- "tea_admix.fam"
F_REGION   <- "/Users/ugawoody/Desktop/pca/PCA/popmap.txt"  # sample pop region

QTHRESH    <- 0.80      # max Q >= this = assigned, below = "Admixed"
PT_SIZE    <- 3.6       # point size
PT_OUTLINE <- TRUE      # TRUE = thin black outline around points
ELLIPSE    <- FALSE     # TRUE = 95% ellipses per group
LEGEND_POS <- c(0.02, 0.98)   # legend inside, top-left; use "right" to put it outside
FIG_W <- 8; FIG_H <- 7; DPI <- 600

## ---- Colors ---------------------------------------------------------------
region_cols <- c("Caucasus"  = "#00FF00",   # green
                 "EastAsia"  = "#FF0000",   # red
                 "SouthAsia" = "#0000FF",   # blue
                 "USA"       = "#FFA500")   # orange

cluster_cols <- c("Cluster1" = "#0000FF",   # blue
                  "Cluster2" = "#FFA500",   # orange
                  "Cluster3" = "#FF0000")   # red

group_cols <- c(cluster_cols, "Admixed" = "#00FF00")   # green

## ---- 1. Read PCA (works for PLINK 1.9 and PLINK 2) ------------------------
ev <- read.table(F_EIGENVEC, comment.char = "", stringsAsFactors = FALSE)
if (grepl("^#", ev[1, 1])) ev <- ev[-1, ]              # drop plink2 header
colnames(ev) <- c("FID", "IID", paste0("PC", 1:(ncol(ev) - 2)))
for (i in 3:ncol(ev)) ev[[i]] <- as.numeric(ev[[i]])

eig <- scan(F_EIGENVAL, quiet = TRUE)
pve <- round(100 * eig / sum(eig), 1)

dat <- ev[, c("FID", "IID", "PC1", "PC2")]

## ---- 2. ADMIXTURE clusters ------------------------------------------------
Q   <- read.table(F_Q)
fam <- read.table(F_FAM)
colnames(Q) <- paste0("Cluster", 1:K)
Q$IID <- fam$V2

Qm <- Q[match(dat$IID, Q$IID), ]
stopifnot(!any(is.na(Qm$Cluster1)))                    # stops if IDs mismatch

qmat        <- as.matrix(Qm[, 1:K])
dat$maxQ    <- apply(qmat, 1, max)
dat$Cluster <- factor(paste0("Cluster", max.col(qmat, ties.method = "first")),
                      levels = paste0("Cluster", 1:K))
dat$Group   <- factor(ifelse(dat$maxQ >= QTHRESH, as.character(dat$Cluster), "Admixed"),
                      levels = c(paste0("Cluster", 1:K), "Admixed"))

## ---- 3. Regions -----------------------------------------------------------
popmap <- read.table(F_REGION, col.names = c("sample", "pop", "region"),
                     stringsAsFactors = FALSE)
dat$Region <- factor(popmap$region[match(dat$IID, popmap$sample)],
                     levels = names(region_cols))
if (any(is.na(dat$Region)))
  stop("No region found for: ", paste(dat$IID[is.na(dat$Region)], collapse = ", "))

## ---- 4. Shared axis limits so all three panels line up --------------------
pad  <- function(r) r + c(-1, 1) * 0.05 * diff(r)
XLIM <- pad(range(dat$PC1))
YLIM <- pad(range(dat$PC2))

## ---- 5. One theme for every plot ------------------------------------------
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

## ---- 6. Plot function -----------------------------------------------------
make_pca <- function(var, pal, legend_title) {
  p <- ggplot(dat, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.7) +
    geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.7)
  
  if (ELLIPSE)
    p <- p + stat_ellipse(aes(colour = .data[[var]], group = .data[[var]]),
                          type = "norm", level = 0.95, linewidth = 0.9,
                          show.legend = FALSE)
  
  if (PT_OUTLINE) {
    p <- p +
      geom_point(aes(fill = .data[[var]]), shape = 21, colour = "black",
                 stroke = 0.4, size = PT_SIZE, alpha = 0.95) +
      scale_fill_manual(values = pal, name = legend_title, drop = FALSE) +
      scale_colour_manual(values = pal, guide = "none") +
      guides(fill = guide_legend(override.aes = list(size = 4.5)))
  } else {
    p <- p +
      geom_point(aes(colour = .data[[var]]), shape = 16,
                 size = PT_SIZE, alpha = 0.95) +
      scale_colour_manual(values = pal, name = legend_title, drop = FALSE) +
      guides(colour = guide_legend(override.aes = list(size = 4.5)))
  }
  
  p + coord_cartesian(xlim = XLIM, ylim = YLIM) +
    labs(x = paste0("PC1 (", pve[1], "%)"),
         y = paste0("PC2 (", pve[2], "%)")) +
    th
}

save_fig <- function(p, name, w = FIG_W, h = FIG_H) {
  ggsave(paste0(name, ".pdf"),  p, width = w, height = h)
  ggsave(paste0(name, ".png"),  p, width = w, height = h, dpi = DPI)
  ggsave(paste0(name, ".tiff"), p, width = w, height = h, dpi = DPI,
         compression = "lzw")
}

## ---- 7. Make the three figures --------------------------------------------
pA <- make_pca("Cluster", cluster_cols, "Genetic cluster")
pB <- make_pca("Group",   group_cols,   "Group")
pC <- make_pca("Region",  region_cols,  "Region")

save_fig(pA, "PCA_A_cluster")
save_fig(pB, "PCA_B_cluster_admixed")
save_fig(pC, "PCA_C_region")
print(pC)

## ---- 8. Optional combined A | B | C panel ---------------------------------
## install.packages("patchwork")   # run once if you want the combined figure
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  combo <- (pA | pB | pC) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 22))
  save_fig(combo, "PCA_combined_ABC", w = FIG_W * 3, h = FIG_H)
}

## ---- 9. Summary tables (useful for the results section) -------------------
cat("\nVariance explained (%):\n")
print(setNames(pve[1:min(10, length(pve))], paste0("PC", 1:min(10, length(pve)))))

cat("\nGroup membership at max Q >=", QTHRESH, ":\n"); print(table(dat$Group))
cat("\nGenetic cluster vs region:\n");                 print(table(dat$Region, dat$Cluster))
cat("\nGroup (incl. admixed) vs region:\n");           print(table(dat$Region, dat$Group))

dat$Quadrant <- with(dat, ifelse(PC1 >= 0 & PC2 >= 0, "Q1 (+,+)",
                                 ifelse(PC1 <  0 & PC2 >= 0, "Q2 (-,+)",
                                        ifelse(PC1 <  0 & PC2 <  0, "Q3 (-,-)", "Q4 (+,-)"))))
cat("\nIndividuals per quadrant, by region:\n"); print(table(dat$Region, dat$Quadrant))

write.csv(dat, "PCA_cluster_region_table.csv", row.names = FALSE)
cat("\nAll figures saved.\n")
```