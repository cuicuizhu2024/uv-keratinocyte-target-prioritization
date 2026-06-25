## stgn5C_integrated_network.R
## 综合网络：整合 stgn3–5B 多层证据，生成核心靶点最终排名和化合物有效性评分
##
## 整合层级：
##   stgn3  — 化合物×疾病交集；优先靶点 composite_score；Layer2 标注
##   stgn4A — ORA 功能注释（GO-BP/KEGG/Reactome）
##   stgn4B — 方向性分析（direction_bias）
##   stgn5A — 化合物命中度（n_compounds targeting）
##   stgn5B — PPI 中心性（degree/betweenness/community）
##
## 综合评分（0–100）：
##   composite_score  (stgn3)   × 0.35
##   ppi_degree_rank             × 0.25
##   n_compounds_hitting         × 0.20
##   in_layer2                   × 0.15
##   betweenness_rank            × 0.05
##
## 输出：
##   stgn5C__core_targets__final.tsv
##   stgn5C__compound_efficacy_summary.tsv
##   stgn5C__integrated_score_plot.png
##   stgn5C__compound_ranking_plot.png

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(tools)
})

STAGE_DIR  <- "/home/rstudio/project/stgn5C_integrated_network"
STGN3_DIR  <- "/home/rstudio/project/stgn3_intersection"
STGN4A_DIR <- "/home/rstudio/project/stgn4A_ora"
STGN4B_DIR <- "/home/rstudio/project/stgn4B_direction"
STGN4C_DIR <- "/home/rstudio/project/stgn4C_summary"
STGN5A_DIR <- "/home/rstudio/project/stgn5A_comp_target_network"
STGN5B_DIR <- "/home/rstudio/project/stgn5B_ppi_network"

OUT_TABLES  <- file.path(STAGE_DIR, "output/tables")
OUT_FIGURES <- file.path(STAGE_DIR, "output/figures")
LOG_DIR     <- file.path(STAGE_DIR, "logs")

log_file <- file.path(LOG_DIR, "stgn5C__integrated_network.txt")
con_log  <- file(log_file, open = "wt")
sink(con_log, split = TRUE)
sink(con_log, type = "message", append = TRUE)
message("=== stgn5C_integrated_network  ", Sys.time(), " ===")

## ── [0] 加载数据 ──────────────────────────────────────────────────────────────
message("\n[0] Loading data from all upstream stages")

priority_dt  <- fread(file.path(STGN3_DIR,  "output/tables/stgn3__priority_targets__ranked.tsv"))
inter_dt     <- fread(file.path(STGN3_DIR,  "output/tables/stgn3__intersection__per_compound.tsv"))
fisher_dt    <- fread(file.path(STGN3_DIR,  "output/tables/stgn3__fisher_enrichment__per_compound.tsv"))
ora_top      <- fread(file.path(STGN4A_DIR, "output/tables/stgn4A__ora__combined_top.tsv"))
dir_l2       <- fread(file.path(STGN4B_DIR, "output/tables/stgn4B__direction__layer2__per_compound.tsv"))
comp_profile <- fread(file.path(STGN4C_DIR, "output/tables/stgn4C__summary__compound_profile.tsv"))
tgt_comp     <- fread(file.path(STGN5A_DIR, "output/tables/stgn5A__node_metrics__targets.tsv"))
ppi_metrics  <- fread(file.path(STGN5B_DIR, "output/tables/stgn5B__node_metrics__ppi.tsv"))
ppi_comm     <- fread(file.path(STGN5B_DIR, "output/tables/stgn5B__leiden_communities.tsv"))

message("  Priority targets: ", nrow(priority_dt))
message("  Compounds: ", uniqueN(inter_dt$compound_id))

## ── [1] 核心靶点综合评分 ──────────────────────────────────────────────────────
message("\n[1] Computing integrated target score")

## 基础表：从优先靶点出发
core <- copy(priority_dt[, .(
  ensg, symbol, composite_score, in_layer2,
  n_compounds_hitting, compounds_list,
  uv_lfc_06h, uv_direction_06h, uv_lfc_24h, uv_direction_24h,
  wgcna_module
)])

## 合并 stgn5A：化合物命中数（作为独立验证）
core <- merge(core,
              tgt_comp[, .(ensg, n_compounds_stgn5a = degree)],
              by = "ensg", all.x = TRUE)
core[is.na(n_compounds_stgn5a), n_compounds_stgn5a := 0L]

## 合并 stgn5B：PPI 中心性
core <- merge(core,
              ppi_metrics[, .(symbol, ppi_degree = degree,
                               ppi_betweenness = betweenness,
                               ppi_pagerank    = pagerank,
                               ppi_community   = as.integer(community),
                               is_hub)],
              by = "symbol", all.x = TRUE)
core[is.na(ppi_degree), ppi_degree     := 0L]
core[is.na(ppi_betweenness), ppi_betweenness := 0]
core[is.na(is_hub), is_hub             := FALSE]

## 合并 ORA 通路注释（取 top 3 terms per gene）
ensg2sym <- unique(inter_dt[, .(ensg, symbol)])
ora_sig  <- ora_top[padj < 0.05][order(padj)]
ensg_terms <- lapply(seq_len(nrow(ensg2sym)), function(i) {
  sym <- ensg2sym$symbol[i]
  eg  <- ensg2sym$ensg[i]
  matching <- ora_sig[grepl(paste0("(^|\\|)", sym, "(\\||$)"),
                             overlap_symbols, perl = TRUE)]
  if (nrow(matching) == 0)
    return(data.table(ensg = eg, top_ora_terms = NA_character_,
                      ora_source = NA_character_))
  data.table(ensg = eg,
             top_ora_terms = paste(head(matching$gene_set, 3), collapse = "; "),
             ora_source    = paste(head(unique(matching$source), 3), collapse = "|"))
})
ensg_terms_dt <- rbindlist(ensg_terms)
core <- merge(core, ensg_terms_dt, by = "ensg", all.x = TRUE)

## ── 综合评分 ──────────────────────────────────────────────────────────────────
## 各维度归一化到 [0,1]，再加权求和
normalize_01 <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (diff(r) == 0) return(rep(0.5, length(x)))
  (x - r[1]) / diff(r)
}

core[, score_composite   := normalize_01(composite_score)]
core[, score_ppi_degree  := normalize_01(ppi_degree)]
core[, score_n_compounds := normalize_01(n_compounds_hitting)]
core[, score_layer2      := as.numeric(in_layer2 == TRUE)]
core[, score_betweenness := normalize_01(ppi_betweenness)]

core[, integrated_score := round(100 * (
  score_composite   * 0.35 +
  score_ppi_degree  * 0.25 +
  score_n_compounds * 0.20 +
  score_layer2      * 0.15 +
  score_betweenness * 0.05
), 1)]

setorder(core, -integrated_score)
core[, rank := seq_len(.N)]

message("  Top 20 core targets:")
print(core[1:20, .(rank, symbol, integrated_score, composite_score,
                    ppi_degree, n_compounds_hitting, in_layer2,
                    uv_direction_06h, ppi_community)])

out_core <- file.path(OUT_TABLES, "stgn5C__core_targets__final.tsv")
fwrite(core, out_core, sep = "\t", quote = FALSE)
message("  Core targets saved: ", basename(out_core))

## ── [2] 化合物有效性综合评分 ──────────────────────────────────────────────────
message("\n[2] Compound efficacy summary")

## 每个化合物：其靶点的 integrated_score 分布
comp_tgt <- inter_dt[in_disease_union == TRUE, .(compound_id, ensg, symbol)]
comp_tgt <- merge(comp_tgt, core[, .(ensg, integrated_score, in_layer2,
                                      ppi_degree, is_hub, ppi_community)],
                  by = "ensg", all.x = TRUE)

comp_eff <- comp_tgt[, .(
  n_intersection          = .N,
  n_layer2_targets        = sum(in_layer2 == TRUE, na.rm = TRUE),
  n_hub_targets           = sum(is_hub == TRUE, na.rm = TRUE),
  n_communities_covered   = uniqueN(ppi_community, na.rm = TRUE),
  mean_integrated_score   = round(mean(integrated_score, na.rm = TRUE), 1),
  max_integrated_score    = round(max(integrated_score, na.rm = TRUE), 1),
  top_target_symbols      = paste(head(symbol[order(-integrated_score)], 5),
                                  collapse = "|")
), by = compound_id]

## 合并方向性
comp_eff <- merge(comp_eff,
                  dir_l2[, .(compound_id, n_targets_in_l2,
                              direction_bias_l2, direction_profile_l2)],
                  by = "compound_id", all.x = TRUE)

## 合并 Fisher 结果
comp_eff <- merge(comp_eff,
                  fisher_dt[, .(compound_id, odds_ratio, p_adj_bh, significant)],
                  by = "compound_id", all.x = TRUE)

## 化合物综合排名：Layer2靶点数 × 0.4 + mean_integrated × 0.4 + community覆盖 × 0.2
comp_eff[, efficacy_score := round(100 * (
  normalize_01(n_layer2_targets)       * 0.40 +
  normalize_01(mean_integrated_score)  * 0.40 +
  normalize_01(n_communities_covered)  * 0.20
), 1)]
setorder(comp_eff, -efficacy_score)
comp_eff[, compound_rank := seq_len(.N)]

message("  Compound efficacy ranking:")
print(comp_eff[, .(compound_rank, compound_id, n_intersection,
                    n_layer2_targets, n_hub_targets,
                    n_communities_covered,
                    mean_integrated_score, efficacy_score,
                    direction_profile_l2)])

out_eff <- file.path(OUT_TABLES, "stgn5C__compound_efficacy_summary.tsv")
fwrite(comp_eff, out_eff, sep = "\t", quote = FALSE)
message("  Compound efficacy saved: ", basename(out_eff))

## ── [3] 核心靶点气泡图 ────────────────────────────────────────────────────────
message("\n[3] Integrated score plot")

plot_core <- core[1:40]
plot_core[, label := ifelse(rank <= 20 | in_layer2 == TRUE, symbol, NA_character_)]
plot_core[, community_label := paste0("C", ppi_community)]
plot_core[is.na(ppi_community), community_label := "no PPI"]

p_score <- ggplot(plot_core,
                   aes(x = ppi_degree, y = composite_score,
                       size = n_compounds_hitting,
                       color = community_label,
                       shape = in_layer2)) +
  geom_point(alpha = 0.82) +
  geom_text_repel(aes(label = label), size = 2.8,
                   max.overlaps = 30, na.rm = TRUE) +
  scale_shape_manual(values = c("TRUE" = 17, "FALSE" = 16),
                     labels = c("TRUE" = "Layer2", "FALSE" = "Other"),
                     name = NULL) +
  scale_size_continuous(range = c(2, 9), name = "n compounds") +
  scale_color_brewer(palette = "Set1", name = "PPI community") +
  labs(
    title    = "stgn5C — 核心靶点综合评分（Top 40）",
    subtitle = "x = PPI degree；y = stgn3 composite score；大小 = 命中化合物数；▲ = Layer2",
    x = "PPI degree", y = "Composite score (stgn3)"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.text = element_text(size = 7))

out_score_plot <- file.path(OUT_FIGURES, "stgn5C__integrated_score_plot.png")
ggsave(out_score_plot, p_score, width = 10, height = 8, dpi = 120)
message("  Score plot saved: ", basename(out_score_plot))

## ── [4] 化合物排名条形图 ──────────────────────────────────────────────────────
message("\n[4] Compound ranking plot")

comp_plot <- comp_eff[!is.na(efficacy_score)]
comp_plot[, compound_id := factor(compound_id,
                                   levels = rev(comp_plot$compound_id))]
comp_plot[, dir_fill := fcase(
  direction_profile_l2 == "UV-UP enriched",   "UV-UP enriched",
  direction_profile_l2 == "UV-DOWN enriched",  "UV-DOWN enriched",
  !is.na(direction_profile_l2),               "Not significant",
  default =                                    "No L2 targets"
)]

p_comp <- ggplot(comp_plot,
                  aes(x = efficacy_score, y = compound_id, fill = dir_fill)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0("L2=", n_layer2_targets,
                                " | hub=", n_hub_targets,
                                " | C=", n_communities_covered)),
            hjust = -0.05, size = 2.5) +
  scale_fill_manual(values = c(
    "UV-UP enriched"   = "#d94801",
    "UV-DOWN enriched" = "#2166ac",
    "Not significant"  = "grey60",
    "No L2 targets"    = "grey85"
  ), name = "Layer2 direction") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(
    title    = "stgn5C — 化合物综合有效性评分排名",
    subtitle = "标签：L2=Layer2靶点数 | hub=PPI hub靶点数 | C=覆盖社区数",
    x = "Efficacy score (0–100)", y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(axis.text.y = element_text(size = 8),
        legend.position = "bottom")

out_comp_plot <- file.path(OUT_FIGURES, "stgn5C__compound_ranking_plot.png")
ggsave(out_comp_plot, p_comp,
       width = 10, height = max(5, nrow(comp_plot) * 0.38 + 2),
       dpi = 120)
message("  Compound ranking plot saved: ", basename(out_comp_plot))

## ── [5] Manifest ──────────────────────────────────────────────────────────────
message("\n[5] Writing manifest")
checksum <- function(p) if (file.exists(p)) unname(md5sum(p)) else NA_character_
mtime_s  <- function(p) if (file.exists(p))
  format(file.info(p)$mtime, "%Y-%m-%d %H:%M:%S") else NA_character_

inputs <- c(
  file.path(STGN3_DIR,  "output/tables/stgn3__priority_targets__ranked.tsv"),
  file.path(STGN3_DIR,  "output/tables/stgn3__intersection__per_compound.tsv"),
  file.path(STGN3_DIR,  "output/tables/stgn3__fisher_enrichment__per_compound.tsv"),
  file.path(STGN4A_DIR, "output/tables/stgn4A__ora__combined_top.tsv"),
  file.path(STGN4B_DIR, "output/tables/stgn4B__direction__layer2__per_compound.tsv"),
  file.path(STGN4C_DIR, "output/tables/stgn4C__summary__compound_profile.tsv"),
  file.path(STGN5A_DIR, "output/tables/stgn5A__node_metrics__targets.tsv"),
  file.path(STGN5B_DIR, "output/tables/stgn5B__node_metrics__ppi.tsv"),
  file.path(STGN5B_DIR, "output/tables/stgn5B__leiden_communities.tsv")
)
outputs <- c(out_core, out_eff, out_score_plot, out_comp_plot)

manifest <- data.frame(
  stage     = "stgn5C",
  role      = c(rep("input", length(inputs)), rep("output", length(outputs))),
  file_path = c(inputs, outputs),
  filename  = basename(c(inputs, outputs)),
  md5       = sapply(c(inputs, outputs), checksum),
  mtime     = sapply(c(inputs, outputs), mtime_s),
  note      = c("优先靶点", "交集表", "Fisher富集", "ORA联合结果",
                "Layer2方向性", "化合物综合画像", "stgn5A靶点度",
                "stgn5B PPI节点指标", "stgn5B Leiden社区",
                "核心靶点最终排名", "化合物有效性评分",
                "核心靶点综合评分气泡图", "化合物排名条形图"),
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  stringsAsFactors = FALSE
)
out_manifest <- file.path(STAGE_DIR, "output/manifests", "stgn5C__manifest.tsv")
fwrite(manifest, out_manifest, sep = "\t", quote = FALSE)
message("  Manifest saved: ", basename(out_manifest))

message("\n=== stgn5C_integrated_network DONE  ", Sys.time(), " ===")
sink(type = "message"); sink()
