# Unsupervised fuzzy c-means clustering (the algorithm Mfuzz wraps; via e1071)
# of WT DEG expression profiles across the four conditions, then cross-tabulate
# against the rule-based temporal classes. Honest comparison, not for the paper
# unless it adds value.
suppressMessages({library(e1071)})

BASE <- "/home/rstudio/project"
dir  <- file.path(BASE, "lifesci academic/projects/uv-skin-cosmetic-targets/manuscript/figures_panels_wt")
vstf <- file.path(BASE, "stg05B2_vst_blindFALSE/output/tables/stg05B2__vst__blindFALSE__gsm.tsv.gz")
smap <- file.path(BASE, "stg00_ingest_pinning/output/store/metadata/stg00__sample_map__raw.tsv")

sm <- read.delim(smap, stringsAsFactors = FALSE)
sm <- unique(sm[, c("gsm", "genotype", "time_point", "treatment")])
wt <- sm[sm$genotype == "WT", ]
wt$cond <- paste(wt$treatment, wt$time_point, sep = "_")     # None_06h, UV_06h, ...

vst <- read.delim(gzfile(vstf), row.names = 1, check.names = FALSE)
conds <- c("None_06h", "UV_06h", "None_24h", "UV_24h")
M <- sapply(conds, function(cc) {
  g <- wt$gsm[wt$cond == cc]; g <- intersect(g, colnames(vst))
  rowMeans(vst[, g, drop = FALSE])
})

cl <- read.delim(file.path(dir, "_temporal_classes.tsv"), stringsAsFactors = FALSE)
ids <- intersect(rownames(M), cl$ensg)               # union DEGs only
X <- M[ids, ]
Z <- t(scale(t(X)))                                  # per-gene z-score (Mfuzz standardise)
Z <- Z[complete.cases(Z), ]

set.seed(1)
k <- 6
fc <- cmeans(Z, centers = k, m = 1.25, iter.max = 200)
hard <- fc$cluster

# plot cluster centroids over the four conditions
composed <- file.path(BASE, "lifesci academic/projects/uv-skin-cosmetic-targets/manuscript/figures_composed")
png(file.path(composed, "FigS4_temporal_clusters.png"), width = 1000, height = 700, res = 130)
op <- par(mfrow = c(2, 3), mar = c(4, 4, 2, 1))
for (i in 1:k) {
  mem <- Z[hard == i, , drop = FALSE]
  matplot(t(mem), type = "l", col = "#cfe3f2", lty = 1, xaxt = "n",
          ylim = c(-2, 2), xlab = "", ylab = "z-score",
          main = sprintf("cluster %d (n=%d)", i, sum(hard == i)))
  lines(fc$centers[i, ], col = "#c0392b", lwd = 3)
  axis(1, at = 1:4, labels = conds, las = 2, cex.axis = 0.7)
}
par(op); dev.off()
cat("saved FigS4_temporal_clusters.png\n")

# cross-tabulate fuzzy clusters vs rule-based temporal classes
cls <- setNames(cl$class, cl$ensg)[rownames(Z)]
ct <- table(rule_class = cls, fuzzy_cluster = hard)
cat("\n== cross-tab: rule-based class (rows) vs fuzzy cluster (cols) ==\n")
print(ct)
# for each rule class, which fuzzy cluster holds the majority
cat("\n== each rule class -> dominant fuzzy cluster (fraction) ==\n")
for (rc in rownames(ct)) {
  v <- ct[rc, ]; j <- which.max(v)
  cat(sprintf("  %-16s -> cluster %d  (%.0f%% of %d genes)\n",
              rc, as.integer(colnames(ct)[j]), 100 * v[j] / sum(v), sum(v)))
}
