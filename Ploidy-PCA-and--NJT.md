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