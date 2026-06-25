#!/usr/bin/env Rscript
## Formal time x UV interaction model (manuscript §5 support).
## WT subset of the stg06A fitted dds; LRT of full (~time+treat+time:treat)
## vs reduced (~time+treat) gives a per-gene interaction p-value, i.e. whether
## the ultraviolet effect differs between 6 h and 24 h. Cross-tabulated with the
## descriptive temporal classes (recomputed from the per-timepoint DEG calls).
suppressMessages({library(DESeq2)})
ROOT <- "/home/rstudio/project"
OUT  <- file.path(ROOT, "lifesci academic/projects/uv-skin-cosmetic-targets/interaction")
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

dds <- readRDS(file.path(ROOT,"stg06A_deseq2_fit_results/output/objects/stg06A__dds_infer__gsm__passS_passG__fit.rds"))
wt  <- dds[, colData(dds)$genotype=="WT"]
colData(wt)$time_point <- relevel(factor(as.character(colData(wt)$time_point)), "06h")
colData(wt)$treatment  <- relevel(factor(as.character(colData(wt)$treatment)),  "None")
cat("WT samples:", ncol(wt), " | per-cell:\n"); print(table(colData(wt)$time_point, colData(wt)$treatment))

design(wt) <- ~ time_point + treatment + time_point:treatment
wt <- DESeq(wt, test="LRT", reduced = ~ time_point + treatment, quiet=TRUE)
res <- results(wt)
rdf <- as.data.frame(res); rdf$ensg <- rownames(rdf)
write.table(rdf, file.path(OUT,"interaction_LRT.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
ntested <- sum(!is.na(res$padj)); nsig <- sum(res$padj < 0.05, na.rm=TRUE)
cat(sprintf("\nInteraction LRT: %d / %d tested genes padj<0.05 (%.1f%%)\n", nsig, ntested, 100*nsig/ntested))

## temporal classes from per-timepoint UV-vs-None DEG calls (padj<0.05 & |lfc|>0.585)
LFC <- 0.585
load_res <- function(f){ d<-read.delim(file.path(ROOT,f)); d[,c("ensg","log2FoldChange","padj")] }
r6  <- load_res("stg06A_deseq2_fit_results/output/tables/stg06A__results__UV_vs_None__WT_06h.tsv")
r24 <- load_res("stg06A_deseq2_fit_results/output/tables/stg06A__results__UV_vs_None__WT_24h.tsv")
names(r6)  <- c("ensg","lfc6","padj6"); names(r24) <- c("ensg","lfc24","padj24")
m <- merge(r6, r24, by="ensg", all=TRUE)
sig <- function(p,l) !is.na(p) & p<0.05 & !is.na(l) & abs(l)>LFC
m$s6 <- sig(m$padj6,m$lfc6); m$s24 <- sig(m$padj24,m$lfc24)
m$cls <- "unclassified"
m$cls[m$s6 & !m$s24] <- "6h-only"
m$cls[!m$s6 & m$s24] <- "24h-only"
m$cls[m$s6 & m$s24 & sign(m$lfc6)==sign(m$lfc24)] <- "persistent-same"
m$cls[m$s6 & m$s24 & sign(m$lfc6)!=sign(m$lfc24)] <- "reversed"
m <- merge(m, rdf[,c("ensg","padj")], by="ensg", all.x=TRUE)
names(m)[names(m)=="padj"] <- "interaction_padj"
m$int_sig <- !is.na(m$interaction_padj) & m$interaction_padj < 0.05

cat("\nClass sizes and interaction-significant fraction:\n")
classes <- c("6h-only","24h-only","persistent-same","reversed")
summ <- data.frame()
for (c in classes){
  idx <- m$cls==c; n <- sum(idx); k <- sum(m$int_sig[idx])
  cat(sprintf("  %-16s n=%-5d  interaction-sig=%-5d (%.1f%%)\n", c, n, k, 100*k/n))
  summ <- rbind(summ, data.frame(class=c, n=n, interaction_sig=k, pct=round(100*k/n,1)))
}
write.table(summ, file.path(OUT,"class_interaction_summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
writeLines(c(
  sprintf("interaction_LRT_padj_lt_0.05: %d / %d (%.1f%%)", nsig, ntested, 100*nsig/ntested),
  sprintf("reversed_class_interaction_sig_pct: %.1f", summ$pct[summ$class=="reversed"]),
  sprintf("persistent_same_interaction_sig_pct: %.1f", summ$pct[summ$class=="persistent-same"]),
  sprintf("DESeq2_version: %s", as.character(packageVersion("DESeq2")))
), file.path(OUT,"interaction_summary.txt"))
cat("\nDone. Outputs in interaction/.\n")
