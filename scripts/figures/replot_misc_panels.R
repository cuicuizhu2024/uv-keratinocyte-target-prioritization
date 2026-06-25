#!/usr/bin/env Rscript
## Clean re-plot of the 8 panels that still carried upstream "stg" titles:
##   Fig9 C/D (stgn5D), Fig10 B (stgn3), FigS2 A/C (stg11A/stg11B2),
##   FigS3 A/B/C (stg08E/stg10B). Re-plotted from the frozen data tables;
##   no stage titles, black readable fonts. Data values unchanged.
suppressMessages(library(ggplot2))
P <- "/home/rstudio/project"
OUT <- "/home/rstudio/project/lifesci academic/projects/uv-skin-cosmetic-targets/manuscript/figures_panels_wt"
rd <- function(p) read.delim(file.path(P,p), check.names=FALSE)
th <- theme_bw(base_size=15) + theme(
  axis.text=element_text(colour="black"), axis.title=element_text(colour="black"),
  plot.title=element_text(face="bold", size=16), legend.title=element_text(size=13),
  strip.text=element_text(face="bold", colour="black"), panel.grid.minor=element_blank())
div <- function(...) scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0, ...)
sav <- function(p,f,w,h) ggsave(file.path(OUT,f), p, width=w, height=h, dpi=300)

## ---- FigS2 A: STRING PPI hub genes (top 25 by degree) ----
h <- rd("stg11A_string_ppi/output/tables/stg11A__hub_genes__UV_WT.tsv")
h <- head(h[order(-h$degree),], 25); h$symbol <- factor(h$symbol, levels=rev(h$symbol))
h$dir <- ifelse(h$direction %in% c("up","Up","UP"), "Up-regulated", "Down-regulated")
sav(ggplot(h, aes(degree, symbol, fill=dir)) + geom_col(width=0.74) +
  scale_fill_manual(values=c("Up-regulated"="#b2182b","Down-regulated"="#2166ac"), name=NULL) +
  labs(title="Top STRING PPI hub genes (UV-responsive, WT)", x="Node degree", y=NULL) +
  th + theme(legend.position="top"), "hub_barplot_wt.png", 7.5, 7)

## ---- FigS3 C: TF activity (DoRothEA) top 25 by |score|, 24h ----
tf <- rd("stg10B_tf_activity/output/tables/stg10B__tf_activity__contrast__UV_vs_None__WT_24h.tsv")
tf <- head(tf[order(-abs(tf$score)),], 25); tf$dir <- ifelse(tf$score>0,"Activated","Inhibited")
tf$source <- factor(tf$source, levels=tf$source[order(tf$score)])
sav(ggplot(tf, aes(score, source, fill=dir)) + geom_col(width=0.74) +
  scale_fill_manual(values=c("Activated"="#b2182b","Inhibited"="#2166ac"), name=NULL) +
  labs(title="Transcription-factor activity — UV vs None, 24 h", x="Activity score (z)", y=NULL) +
  th + theme(legend.position="top"), "tf_barplot_wt_24h.png", 7.5, 7)

## ---- Fig9 D: compound skin-context score (top 20) ----
cs <- rd("stgn5D_skin_context/output/tables/stgn5D__compound_skin_coverage__wt.tsv")
cs <- head(cs[order(-cs$skin_context_score),], 20); cs$compound_id <- factor(cs$compound_id, levels=rev(cs$compound_id))
sav(ggplot(cs, aes(skin_context_score, compound_id)) +
  geom_segment(aes(x=0, xend=skin_context_score, yend=compound_id), colour="grey70") +
  geom_point(aes(size=n_skin_genes), colour="#b2182b") +
  scale_size_continuous(range=c(3,8), name="Skin genes") +
  labs(title="Compound skin-context coverage score (WT)", x="Skin-context score", y=NULL) + th,
  "compound_skin_score_wt.png", 7.5, 7)

## ---- Fig9 C: skin-context gene heatmap (6h vs 24h LFC) ----
sk <- rd("stgn5D_skin_context/output/tables/stgn5D__skin_gene_overlap__wt.tsv")
sk <- head(sk[order(-sk$integrated_score),], 30)
long <- rbind(data.frame(symbol=sk$symbol, tp="6 h", lfc=sk$lfc_06h),
              data.frame(symbol=sk$symbol, tp="24 h", lfc=sk$lfc_24h))
long$tp <- factor(long$tp, levels=c("6 h","24 h"))
long$symbol <- factor(long$symbol, levels=rev(sk$symbol[order(sk$lfc_06h)]))
sav(ggplot(long, aes(symbol, tp, fill=lfc)) + geom_tile(colour="white") +
  div(name="log2FC", limits=c(-max(abs(long$lfc)),max(abs(long$lfc)))) +
  labs(title="Skin-context genes (UV vs None, WT)", x=NULL, y=NULL) +
  th + theme(axis.text.x=element_text(angle=45, hjust=1)),
  "skin_heatmap_wt.png", 5.6, 3.0)

## ---- FigS2 C: WGCNA module GO:BP ORA dotplot (top 3 per module) ----
mo <- rd("stg11B_wgcna/output/tables/stg11B2__module_ora_gobp__wt.tsv")
mo <- do.call(rbind, by(mo, mo$module, function(x) head(x[order(x$p.adjust),], 3)))
mo$gr <- vapply(strsplit(mo$GeneRatio,"/"), function(x) as.numeric(x[1])/as.numeric(x[2]), numeric(1))
mo$Description <- factor(mo$Description, levels=unique(mo$Description[order(mo$module, mo$gr)]))
sav(ggplot(mo, aes(module, Description, size=Count, colour=-log10(p.adjust))) + geom_point() +
  scale_colour_gradient(low="#f4a582", high="#b2182b", name=expression(-log[10]~adj.~p)) +
  scale_size_continuous(range=c(2.5,7), name="Count") +
  labs(title="WGCNA module GO:BP over-representation (WT)", x="Module", y=NULL) +
  th + theme(axis.text.x=element_text(angle=25, hjust=1)), "module_ora_dotplot_wt.png", 9.5, 8)

## ---- FigS3 A/B: SPIA two-evidence plot ----
spia_panel <- function(tp, ttl, file){
  sp <- rd(sprintf("stg08E_spia/output/tables/stg08E__spia__UV_vs_None__WT_%sh.tsv",tp))
  sp <- sp[is.finite(sp$pNDE) & is.finite(sp$pPERT),]
  sp$sig <- sp$pGFdr < 0.05
  lab <- sp[sp$sig,]; lab <- head(lab[order(lab$pGFdr),], 8)
  p <- ggplot(sp, aes(-log10(pNDE), -log10(pPERT))) +
    geom_point(aes(colour=Status, size=pSize), alpha=0.8) +
    geom_text(data=lab, aes(label=Name), size=3.6, vjust=-0.8, check_overlap=TRUE) +
    scale_colour_manual(values=c("Activated"="#b2182b","Inhibited"="#2166ac"), name="Status") +
    scale_size_continuous(range=c(2,7), name="Pathway size") +
    scale_x_continuous(expand=expansion(mult=c(0.04,0.22))) +
    labs(title=ttl, x=expression(-log[10]~p[NDE]), y=expression(-log[10]~p[PERT])) + th
  sav(p, file, 8, 6.4)
}
spia_panel("06","SPIA pathway perturbation — UV vs None, 6 h","spia_wt_06h.png")
spia_panel("24","SPIA pathway perturbation — UV vs None, 24 h","spia_wt_24h.png")

## ---- Fig10 B: target x compound presence heatmap ----
ic <- rd("stgn3_intersection/output/tables/stgn3__intersection__per_compound.tsv")
ic <- ic[ic$in_layer2 %in% c("True","TRUE",TRUE),]
tgt <- names(sort(table(ic$symbol), decreasing=TRUE))
tgt <- tgt[tgt!="" & !is.na(tgt)][1:25]
ic2 <- ic[ic$symbol %in% tgt,]
ic2$val <- 1
ic2$symbol <- factor(ic2$symbol, levels=rev(tgt))
sav(ggplot(unique(ic2[,c("compound_id","symbol")]), aes(compound_id, symbol)) +
  geom_tile(fill="#b2182b", colour="white") +
  labs(title="Priority target × compound hits (Layer-2)", x="Compound", y="Target") +
  th + theme(axis.text.x=element_text(angle=45, hjust=1, size=9)),
  "target_compound_heatmap_wt.png", 10, 7.5)

cat("WROTE 8 panels\n")
