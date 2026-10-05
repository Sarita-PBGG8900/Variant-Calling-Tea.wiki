```
#!/bin/bash
#SBATCH --job-name=ploidy_extract
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=ploidy_extract.%j.out
#SBATCH --error=ploidy_extract.%j.err

## ===========================================================================
## STEP 0 - Extract genotypes (GT) and allelic depths (AD) for gbs2ploidy
## ===========================================================================

ml BCFtools/1.23.1-GCC-13.3.0

cd /scratch/sp66927/10_post_analysis/Ploidy_Analysis || exit 1
VCF=Tea_96_biallelic.vcf.gz

# 1. File and AD field must exist
[ -f "$VCF" ] || { echo "ERROR: $VCF not found"; exit 1; }
bcftools view -h "$VCF" | grep -q 'ID=AD' || { echo "ERROR: no AD FORMAT field in VCF"; exit 1; }

# 2. Sanity check: everything should already be biallelic SNPs
NONBI=$(bcftools view -H -e 'TYPE="snp" && N_ALT=1' "$VCF" | wc -l)
echo "Records that are not biallelic SNPs: $NONBI (expected 0)"
if [ "$NONBI" -gt 0 ]; then
    echo "Removing them -> ploidy_input.vcf.gz"
    bcftools view -m2 -M2 -v snps "$VCF" -Oz -o ploidy_input.vcf.gz
    VCF=ploidy_input.vcf.gz
fi

# 3. Sample names, genotypes and allele depths
bcftools query -l "$VCF" > samples.txt
bcftools query -f '%CHROM\t%POS[\t%GT]\n' "$VCF" > gt.txt
bcftools query -f '%CHROM\t%POS[\t%AD]\n' "$VCF" > ad.txt

echo "Samples: $(wc -l < samples.txt)   SNPs: $(wc -l < gt.txt)"
echo "First AD line (should look like 12,5):"
head -n 1 ad.txt | cut -f 1-5
```


```
## ===========================================================================
## PLOIDY ESTIMATION WITH gbs2ploidy  (Gompert & Mock 2017, Mol Ecol Res)
##
## Input : samples.txt, gt.txt, ad.txt   (from step0_extract_from_vcf.sh)
##         known_ploidy.txt               (two columns: sample  ploidy; known only)
## Output: ploidy_results.csv, ploidy_PCA.pdf, ploidy_allelic_props.pdf,
##         estprops_results.rds
## ===========================================================================

setwd("/Users/ugawoody/Desktop/ploidy_analysis")
library(gbs2ploidy)    # needs JAGS + rjags installed
library(parallel)

min_dp      <- 2       # min reads at a het site for ratio estimation (low-depth data: keep low)
max_loc_het <- 0.75    # drop loci het in > 75% of accessions (likely paralogs)
n_cores     <- max(1, detectCores() - 2)   # leaves 2 cores free so the Mac stays usable
n_classes   <- 3       # 2x, 3x, 4x present; use 2 if only two cytotypes occur

## ---- 1. Read and parse ----------------------------------------------------
ids <- scan("samples.txt", what = "character")
gt  <- as.matrix(read.table("gt.txt", sep = "\t", colClasses = "character"))[, -(1:2)]
ad  <- as.matrix(read.table("ad.txt", sep = "\t", colClasses = "character"))[, -(1:2)]
stopifnot(ncol(gt) == length(ids), ncol(ad) == length(ids))

gt <- gsub("|", "/", gt, fixed = TRUE)
is_het    <- gt == "0/1" | gt == "1/0"
is_called <- !(gt %in% c("./.", "."))
dim(is_called) <- dim(gt)

ad_split <- strsplit(ad, ",")
ref <- matrix(suppressWarnings(as.numeric(sapply(ad_split, `[`, 1))), nrow = nrow(ad))
alt <- matrix(suppressWarnings(as.numeric(sapply(ad_split, `[`, 2))), nrow = nrow(ad))
ref[is.na(ref)] <- 0; alt[is.na(alt)] <- 0
dp <- ref + alt

## ---- 2. Paralog filter (per locus) -----------------------------------------
locus_het <- rowSums(is_het) / pmax(rowSums(is_called), 1)
pdf("locus_heterozygosity_hist.pdf"); hist(locus_het, breaks = 50,
    main = "Per-locus heterozygosity", xlab = "Prop. accessions heterozygous"); dev.off()
keep <- locus_het <= max_loc_het
cat("Loci kept after paralog filter:", sum(keep), "of", length(keep), "\n")
is_het <- is_het[keep, ]; is_called <- is_called[keep, ]
ref <- ref[keep, ]; alt <- alt[keep, ]; dp <- dp[keep, ]

## ---- 3. Per-accession heterozygosity and depth ----------------------------
H     <- colSums(is_het) / colSums(is_called)                 # observed het
use   <- is_het & dp >= min_dp                                # sites used for ratios
n_het <- colSums(use)
D     <- sapply(seq_along(ids), function(j) mean(dp[use[, j], j]))  # depth at het SNPs
names(H) <- names(D) <- names(n_het) <- ids
print(summary(data.frame(H, D, n_het)))
# Paper: need hundreds-thousands of het SNPs per individual; < ~5x depth = less reliable

## ---- 4. Bayesian allelic proportions (paper step 4) ------------------------
## ratios 1:3, 1:2, 1:1, 2:1, 3:1  ->  allele proportions
props_ratio <- c(0.25, 1/3, 0.5, 2/3, 0.75)

run_one <- function(j) {
  s <- which(use[, j])
  estprops(cov1 = matrix(alt[s, j], nrow = 1),
           cov2 = matrix(ref[s, j], nrow = 1),
           props = props_ratio,
           mcmc.steps = 10000, mcmc.burnin = 1000, mcmc.thin = 3)[[1]]
}

## Quick test on one accession with a short chain (~1 min): confirms JAGS works
s1 <- which(use[, 1])
test <- estprops(cov1 = matrix(alt[s1, 1], nrow = 1), cov2 = matrix(ref[s1, 1], nrow = 1),
                 props = props_ratio, mcmc.steps = 500, mcmc.burnin = 100, mcmc.thin = 2)
print(test[[1]])

## Full run, CHECKPOINTED: each accession is saved as soon as it finishes,
## so if the Mac sleeps or R crashes, rerunning continues where it stopped.
outdir <- file.path(getwd(), "estprops_per_sample")
dir.create(outdir, showWarnings = FALSE)
sample_file <- function(i) file.path(outdir, paste0(i, ".rds"))

run_save <- function(j) {
  f <- sample_file(ids[j])
  if (file.exists(f)) return(f)
  r   <- run_one(j)
  tmp <- paste0(f, ".tmp")
  saveRDS(r, tmp); file.rename(tmp, f)   # atomic: no half-written files
  f
}

todo <- which(!file.exists(sample_file(ids)))
cat(length(ids) - length(todo), "of", length(ids), "accessions already done;",
    length(todo), "left to run\n")

if (length(todo) > 0) {
  cl <- makeCluster(n_cores)   # socket cluster: stable inside RStudio
  clusterEvalQ(cl, library(gbs2ploidy))
  clusterExport(cl, c("use", "alt", "ref", "props_ratio", "run_one",
                      "run_save", "sample_file", "ids", "outdir"))
  t0 <- Sys.time()
  invisible(parLapplyLB(cl, todo, run_save))   # LB = load-balanced
  stopCluster(cl)
  print(Sys.time() - t0)
}

## Combine once everything is done
stopifnot(all(file.exists(sample_file(ids))))
est <- lapply(ids, function(i) readRDS(sample_file(i)))
names(est) <- ids
saveRDS(est, "estprops_results.rds")
print(est[[1]])   # rows = 5 ratios, columns = posterior quantiles; check col 3 = median

alphas <- t(sapply(est, function(x) x[, 3]))  # posterior medians
colnames(alphas) <- c("p1_3", "p1_2", "p1_1", "p2_1", "p3_1")

## ---- 5-7a. Unsupervised: PCA + k-means + DA --------------------------------
set.seed(42)
o_un <- estploidy(alphas = alphas, het = H, depth = D, train = FALSE,
                  pl = NA, set = NA, nclasses = n_classes, ids = ids, pcs = 1:2)
cat("\nPC loadings (unsupervised) - group with high +1:1 / low het = diploid:\n")
print(o_un$pcwghts)

## ---- 5-7b. Supervised: known accessions as training set --------------------
known <- read.table("known_ploidy.txt", header = TRUE)       # sample  ploidy
pl    <- known$ploidy[match(ids, known$sample)]
set   <- which(!is.na(pl))
cat("Training accessions per ploidy:\n"); print(table(pl[set]))
## every cytotype must be in the training set, or DA can never assign it
stopifnot(length(unique(pl[set])) == n_classes)

o_sup <- estploidy(alphas = alphas, het = H, depth = D, train = TRUE,
                   pl = pl[set], set = set, nclasses = n_classes, ids = ids, pcs = 1:2)

## ---- 8. Results table ------------------------------------------------------
call_it <- function(pp) {
  lab <- colnames(pp); if (is.null(lab)) lab <- paste0("group", 1:ncol(pp))
  ifelse(apply(pp, 1, max) > 0.95, lab[apply(pp, 1, which.max)], "Uncertain")
}
res <- data.frame(sample = ids, known_ploidy = pl, het = round(H, 4),
                  depth = round(D, 1), n_het_sites = n_het, round(alphas, 3),
                  unsup_group = call_it(o_un$pp),
                  unsup_maxpp = round(apply(o_un$pp, 1, max), 3),
                  sup_call    = call_it(o_sup$pp),
                  sup_maxpp   = round(apply(o_sup$pp, 1, max), 3))
write.csv(res, "ploidy_results.csv", row.names = FALSE)

## Validation like the paper's Table 4: unsupervised groups vs known ploidy
cat("\nUnsupervised groups vs known ploidy:\n")
print(table(known = res$known_ploidy, gbs = res$unsup_group, useNA = "no"))

## Do known cytotypes show the expected ratio signatures?
## expected: 2x -> 1:1 ; 3x -> 1:2 + 2:1 ; 4x -> 1:3 + 1:1 + 3:1 (only clear at >~15x)
cat("\nMean allelic proportions and het by known ploidy:\n")
print(round(aggregate(cbind(alphas, het = H, depth = D) ~ pl, FUN = mean), 3))

## Does mis-assignment track coverage? (paper Fig. S3)
print(summary(res$depth[res$unsup_maxpp < 0.95]))

## ---- 9. Figures ------------------------------------------------------------
pdf("ploidy_PCA.pdf", width = 7, height = 6)
kcol <- c("2" = "orange", "3" = "blue", "4" = "darkgreen")
cc <- ifelse(is.na(pl), "grey60", kcol[as.character(pl)])
plot(o_un$pcscrs[, 1:2], pch = ifelse(is.na(pl), 1, 19), col = cc,
     xlab = "PC1", ylab = "PC2", main = "Residual het + allelic proportions")
legend("topright", c("known 2x", "known 3x", "known 4x", "unknown"),
       pch = c(19, 19, 19, 1), col = c("orange", "blue", "darkgreen", "grey60"), bty = "n")
dev.off()

## Fig. 4 style: allelic proportions with 95% intervals, one panel per accession
pdf("ploidy_allelic_props.pdf", width = 10, height = 8)
par(mfrow = c(3, 4), mar = c(4, 4, 2, 1))
for (j in seq_along(ids)) {
  x <- est[[j]]
  plot(1:5, x[, 3], ylim = c(0, 1), pch = 19, xaxt = "n",
       xlab = "Depth ratio", ylab = "Posterior prob.",
       main = paste0(ids[j], " (", round(D[j], 1), "x)"), cex.main = 0.8)
  axis(1, 1:5, c("1:3", "1:2", "1:1", "2:1", "3:1"))
  segments(1:5, x[, 1], 1:5, x[, ncol(x)])
}
dev.off()

## ---- 10. Hold-out validation (how accurate is it on YOUR data?) ------------
## Train on 70% of known accessions per ploidy, predict the hidden 30%, repeat 20x.
print(colnames(o_sup$pp))   # should be the ploidy labels, e.g. "2" "3" "4"
set.seed(1)
acc <- numeric(0)
for (r in 1:20) {
  tr <- unlist(lapply(split(set, pl[set]),
                      function(x) x[sample(length(x), ceiling(0.7 * length(x)))]))
  te <- setdiff(set, tr)
  if (length(te) == 0) next
  o  <- estploidy(alphas = alphas, het = H, depth = D, train = TRUE,
                  pl = pl[tr], set = tr, nclasses = n_classes, ids = ids, pcs = 1:2)
  pred <- colnames(o$pp)[apply(o$pp[te, , drop = FALSE], 1, which.max)]
  acc  <- c(acc, mean(pred == as.character(pl[te])))
}
cat("\nHold-out accuracy over", length(acc), "repeats: mean =", round(mean(acc), 3),
    " range =", round(min(acc), 3), "-", round(max(acc), 3), "\n")

cat("\nDone. See ploidy_results.csv, ploidy_PCA.pdf, ploidy_allelic_props.pdf\n")
```