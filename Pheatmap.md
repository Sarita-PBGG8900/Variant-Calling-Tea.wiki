```
###############################################################################
# Pairwise genetic distance heatmap with separated blocks
# 96 tea accessions | PLINK v1.9 IBS distance | ADMIXTURE K = 3
###############################################################################

# ---------------------------- 1. Settings -----------------------------------
setwd("/Users/ugawoody/Desktop/pca/4_HeatMap")

dist_file    <- "tea_all_dist.mdist"       # PLINK distance matrix
id_file      <- "tea_all_dist.mdist.id"    # PLINK IDs (FID IID)
cluster_file <- "admixture_K3_cluster_assignments.csv"   # 2 columns: ID, Cluster (Cluster1/2/3)

n_blocks <- 7           # number of blocks to cut the dendrogram into (try 5-8)
hc_method <- "ward.D2"   # use the same method as your original heatmap

# ---------------------------- 2. Packages -----------------------------------
if (!requireNamespace("pheatmap", quietly = TRUE)) install.packages("pheatmap")
library(pheatmap)

# ---------------------------- 3. Read distance matrix -----------------------
d   <- as.matrix(read.table(dist_file, header = FALSE))
ids <- read.table(id_file, header = FALSE)[, 2]
ids <- sub("^[A-H][0-9]{2}_", "", ids)   # A01_LL01 -> LL01
dimnames(d) <- list(ids, ids)
cat("Accessions in distance matrix:", nrow(d), "\n")


# ---------------------------- 4. ADMIXTURE clusters -------------------------
C1 <- c("BC01TF","Vmed08","BC02Purple","India1202","Vmed02","Rog2","Vmed03","ChiaTsao",
        "Ilam05","Vmed04","India05","Rog5","Vmed05","Bulldog1","Ilam22","Rog6","Hawaii",
        "Vmed06","Ilam06","India09","Vmed07","Rog1","Ilam02","LowlandNepal","Ilam03","Rog3",
        "IlamTF","SochiN","India13","India11","DaveFave3","MSUS","SuperSochi","Vmed55",
        "JasonOlong","MSUSL","SochiSA","Vmed01","FairhopeS","KoreanTri","MSClone2",
        "Korean01","MSClone1")
C2 <- c("AssamTF","VMM","VM02","VM03","VM04","VM05","VM06","VM07","VM08","UGAbgTF")
C3 <- c("LL01","UGA52MP","LL02","UGA68MP","LL03","FRS02","UGA90EF","Tetraploid",
        "DaveFave1","FRS01","FRS04","TGMTCBL","BudyLee","DaveFave2","YunnanER","UGA19EF",
        "Bigleaf","India08","UGA90TF","AssamST","AssamBT","Rosea","UGA19TF","UGA47MP",
        "UGAbgYL","India04","SLR02","RoseaER","YunnanSJ","Yabukita","UGA46MP","UGA02EF",
        "TGMTCSL","UGA04EF","SmallLeaf","Korean02","MSUBeau","Gangwondo","India06",
        "Yutaka","CarolinaE","Rosea02","UGA06EF")

cl <- data.frame(ID = c(C1, C2, C3),
                 Cluster = rep(c("Cluster1", "Cluster2", "Cluster3"),
                               c(length(C1), length(C2), length(C3))))

cat("Matched accessions:", sum(ids %in% cl$ID), "of", length(ids), "\n")   # should be 96


# ---------------------------- 5. Clustering and blocks ----------------------
hc     <- hclust(as.dist(d), method = hc_method)
blocks <- cutree(hc, k = n_blocks)

# Renumber blocks in the order they appear in the dendrogram (left to right)
block_order <- unique(blocks[hc$order])
blocks <- match(blocks, block_order)
names(blocks) <- ids

# ---------------------------- 6. Annotation ---------------------------------
ann <- data.frame(
  Block   = factor(paste0("B", blocks[ids]), levels = paste0("B", 1:n_blocks)),
  Cluster = factor(cl$Cluster[match(ids, cl$ID)],
                   levels = c("Cluster1", "Cluster2", "Cluster3")),
  row.names = ids
)

block_cols <- setNames(grey.colors(n_blocks, start = 0.3, end = 0.9),
                       paste0("B", 1:n_blocks))
ann_colors <- list(
  Cluster = c(Cluster1 = "blue", Cluster2 = "orange", Cluster3 = "red"),
  Block   = block_cols
)

# Dark red = low distance (similar), light yellow = high distance (distinct)
heat_cols <- colorRampPalette(c("darkred", "red", "orange",
                                "yellow", "lightyellow"))(100)

# Keep the diagonal (self = 0) from compressing the color scale
d_plot <- d
diag(d_plot) <- NA
brks <- seq(min(d_plot, na.rm = TRUE), max(d_plot, na.rm = TRUE),
            length.out = 101)

# ---------------------------- 7. Plot heatmap -------------------------------
plot_heatmap <- function(file = NA, width = 14, height = 13) {
  pheatmap(d_plot,
           cluster_rows = hc, cluster_cols = hc,
           cutree_rows = n_blocks, cutree_cols = n_blocks,  # gaps between blocks
           annotation_row = ann, annotation_col = ann,
           annotation_colors = ann_colors,
           color = heat_cols, breaks = brks,
           na_col = "white",
           border_color = NA,
           fontsize_row = 5, fontsize_col = 5,
           main = "Pairwise genetic distance among 96 tea accessions",
           filename = file, width = width, height = height)
}

plot_heatmap()                                   # show in RStudio
plot_heatmap("Tea_distance_heatmap_blocks.pdf")  # save PDF
plot_heatmap("Tea_distance_heatmap_blocks.png")  # save PNG

# ---------------------------- 8. Block membership ---------------------------
block_df <- data.frame(ID = ids[hc$order],
                       Block = paste0("B", blocks[ids[hc$order]]),
                       Cluster = ann[ids[hc$order], "Cluster"])
write.csv(block_df, "block_membership.csv", row.names = FALSE)

cat("\nBlocks vs ADMIXTURE clusters:\n")
block_vs_cluster <- table(Block = block_df$Block, Cluster = block_df$Cluster)
print(block_vs_cluster)
write.csv(as.data.frame.matrix(block_vs_cluster), "block_vs_cluster.csv")

# ---------------------------- 9. Mean distance within/between blocks --------
mean_dist <- function(groups) {
  g <- sort(unique(groups))
  m <- matrix(NA, length(g), length(g), dimnames = list(g, g))
  for (i in g) for (j in g) {
    sub <- d[groups == i, groups == j, drop = FALSE]
    if (i == j) sub <- sub[upper.tri(sub)]
    m[i, j] <- round(mean(sub, na.rm = TRUE), 4)
  }
  m
}

block_mean   <- mean_dist(paste0("B", blocks[ids]))
cluster_mean <- mean_dist(as.character(ann$Cluster))

cat("\nMean distance within (diagonal) and between blocks:\n");   print(block_mean)
cat("\nMean distance within (diagonal) and between clusters:\n"); print(cluster_mean)
write.csv(block_mean,   "mean_distance_blocks.csv")
write.csv(cluster_mean, "mean_distance_clusters.csv")

# ---------------------------- 10. Most distant / most similar pairs ---------
du <- d
du[lower.tri(du, diag = TRUE)] <- NA
pairs <- na.omit(as.data.frame(as.table(du)))
names(pairs) <- c("Acc1", "Acc2", "Distance")
pairs$Cluster1 <- ann[as.character(pairs$Acc1), "Cluster"]
pairs$Cluster2 <- ann[as.character(pairs$Acc2), "Cluster"]
pairs <- pairs[order(-pairs$Distance), ]

cat("\nTop 10 most distant pairs:\n");  print(head(pairs, 10), row.names = FALSE)
cat("\nTop 10 most similar pairs:\n");  print(tail(pairs, 10), row.names = FALSE)

write.csv(head(pairs, 20), "top20_most_distant_pairs.csv", row.names = FALSE)
write.csv(tail(pairs, 20), "top20_most_similar_pairs.csv", row.names = FALSE)

cat("\nDone. Outputs saved in:", getwd(), "\n")

```