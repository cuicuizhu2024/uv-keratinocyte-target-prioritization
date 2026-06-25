#!/usr/bin/env Rscript
## Clean re-plot of Figure 3 panels A-C from upstream data tables.
## Replaces the embedded stg08A/stg08B PNGs (which carry "stg..." titles and
## small grey fonts) with publication panels: black larger fonts, no stage title.
suppressMessages(library(ggplot2))
ORA <- "/home/rstudio/project/stg08A_ora/output/tables"
GSEA<- "/home/rstudio/project/stg08B_gsea/output/tables"
WG  <- "/home/rstudio/project/stg11B_wgcna/output/tables"
OUT <- "/home/rstudio/project/lifesci academic/projects/uv-skin-cosmetic-targets/manuscript/figures_panels_wt"
th <- theme_bw(base_size=15) + theme(
  axis.text=element_text(colour="black"), axis.title=element_text(colour="black"),
  plot.title=element_text(face="bold", size=16),
  strip.text=element_text(face="bold", colour="black"),
  panel.grid.minor=element_blank())

## ---- A/B: ORA dotplots (top 8 UP + 8 DN GO:BP) ----
ora_panel <- function(tp, ttl, file){
  rd <- function(dir){ d<-read.delim(file.path(ORA,sprintf("stg08A__ora__UV_vs_None__WT_%sh__%s__GO_BP.tsv",tp,dir)))
    d$direction <- ifelse(dir=="UP","Up-regulated","Down-regulated"); d }
  d <- rbind(rd("UP"), rd("DN"))
  d$gr <- vapply(strsplit(d$GeneRatio,"/"), function(x) as.numeric(x[1])/as.numeric(x[2]), numeric(1))
  d <- do.call(rbind, by(d, d$direction, function(x) head(x[order(x$p.adjust),], 7)))
  d$Description <- factor(d$Description, levels=d$Description[order(d$direction, d$gr)])
  d$direction <- factor(d$direction, levels=c("Up-regulated","Down-regulated"))
  wrap <- function(l) vapply(as.character(l), function(s) paste(strwrap(s,26),collapse="\n"), "")
  p <- ggplot(d, aes(gr, Description, size=Count, colour=-log10(p.adjust))) +
    geom_point() + facet_wrap(~direction, scales="free") +
    scale_colour_gradient(low="#f4a582", high="#b2182b", name=expression(-log[10]~adj.~p)) +
    scale_size_continuous(range=c(3,8.5), name="Count") +
    scale_x_continuous(breaks=scales::pretty_breaks(3), expand=expansion(mult=c(0.14,0.20))) +
    scale_y_discrete(labels=wrap) +
    labs(title=ttl, x="Gene ratio", y=NULL) + th
  ggsave(file.path(OUT,file), p, width=12.5, height=5.0, dpi=150)
}
ora_panel("06","GO:BP over-representation — UV vs None, 6 h","ora_wt_06h.png")
ora_panel("24","GO:BP over-representation — UV vs None, 24 h","ora_wt_24h.png")

## ---- C: GSEA NES barplot (top 10 up + 10 down GO:BP) ----
g <- read.delim(file.path(GSEA,"stg08B__gsea__UV_vs_None__WT_06h__GOBP.tsv"))
g$dir <- ifelse(g$NES>0,"Up","Down")
top <- rbind(head(g[order(-g$NES),],10), head(g[order(g$NES),],10))
top$lab <- tolower(gsub("_"," ", sub("^GOBP_","", top$pathway)))
top$lab <- factor(top$lab, levels=top$lab[order(top$NES)])
p <- ggplot(top, aes(NES, lab, fill=dir)) + geom_col(width=0.72) +
  scale_fill_manual(values=c(Up="#b2182b", Down="#2166ac"), name=NULL) +
  labs(title="GSEA (GO:BP) — UV vs None, 6 h", x="Normalized enrichment score (NES)", y=NULL) +
  th + theme(legend.position="top")
ggsave(file.path(OUT,"gsea_wt_06h.png"), p, width=9, height=6.4, dpi=150)

## ---- F: WGCNA module-trait heatmap (clean re-plot of stg11B2 panel) ----
mt <- read.delim(file.path(WG,"stg11B2__module_trait_correlation__wt.tsv"))
mt$mod <- sub("^ME","",mt$module)
tl <- c(treatmentUV="UV treatment", time_24h="Time (24 h)", UV_x_time24h="UV × time")
mt$trait2 <- factor(tl[mt$trait], levels=tl)
ord <- mt$mod[mt$trait=="treatmentUV"][order(-mt$r[mt$trait=="treatmentUV"])]
mt$mod <- factor(mt$mod, levels=rev(ord))
star <- function(p) ifelse(p<0.001,"***",ifelse(p<0.01,"**",ifelse(p<0.05,"*","")))
mt$lab <- sprintf("%.2f%s", mt$r, star(mt$pval))
p <- ggplot(mt, aes(trait2, mod, fill=r)) + geom_tile(colour="white", linewidth=0.6) +
  geom_text(aes(label=lab), size=4.6, colour="black") +
  scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0,
                       limits=c(-1,1), name="Pearson r") +
  labs(title="WGCNA module–trait correlation (WT)", x=NULL, y="Module") + th +
  theme(axis.text.x=element_text(angle=18, hjust=1))
ggsave(file.path(OUT,"wgcna_module_trait_wt.png"), p, width=7.6, height=6.0, dpi=150)
cat("WROTE ora_wt_06h.png ora_wt_24h.png gsea_wt_06h.png wgcna_module_trait_wt.png\n")
