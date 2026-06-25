## stgn5D_skin_context.R
## 化合物靶点在 UV 皮肤生物学语境中的交叉分析
##
## 两条交叉轴：
##   A. stg11D (CellChat/NicheNet) × 优先靶点
##      — 优先靶点作为配体/受体参与的显著 LR 对，按通路 + 时间点汇总
##      — 化合物能覆盖哪些 UV 细胞通信通路
##
##   B. stg11E (UV 皮肤生物学) × 优先靶点
##      — 黑素接收 / MMP家族 / p38反馈 模块中的重叠基因
##      — 结合 24h 时序模式，标注化合物干预时间窗
##
##   C. 化合物皮肤语境综合覆盖评分
##      — 每个化合物覆盖的 stg11D 通路数 + stg11E 模块数 + 加权评分
##      — 可视化：热图 + lollipop
##
## 输入：
##   stg11D: lr_all_pairs, nichenet_activity
##   stg11E: melanin_reception, mmp_family, p38_feedback__deg
##   stgn3:  priority_targets__ranked, intersection__per_compound
##   stgn5C: core_targets__final
##
## 输出：
##   stgn5D__lr_priority_overlap__wt.tsv
##   stgn5D__skin_gene_overlap__wt.tsv
##   stgn5D__compound_skin_coverage__wt.tsv
##   stgn5D__skin_heatmap__wt.png
##   stgn5D__compound_skin_score__wt.png
##   stgn5D__manifest.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(tools)
})

STAGE_DIR  <- "/home/rstudio/project/stgn5D_skin_context"
STG11D_DIR <- "/home/rstudio/project/stg11D_cellchat_nichenet"
STG11E_DIR <- "/home/rstudio/project/stg11E_uv_skin_biology"
STGN3_DIR  <- "/home/rstudio/project/stgn3_intersection"
STGN5C_DIR <- "/home/rstudio/project/stgn5C_integrated_network"

OUT_TAB  <- file.path(STAGE_DIR, "output/tables")
OUT_FIG  <- file.path(STAGE_DIR, "output/figures")
LOG_DIR  <- file.path(STAGE_DIR, "logs")

log_file <- file.path(LOG_DIR, "stgn5D__skin_context.txt")
con_log  <- file(log_file, open = "wt")
sink(con_log, split = TRUE)
sink(con_log, type = "message", append = TRUE)
message("=== stgn5D_skin_context  ", Sys.time(), " ===")

## ── [0] 加载数据 ──────────────────────────────────────────────────────────────
message("\n[0] Loading data")

## 优先靶点
priority_dt <- fread(file.path(STGN3_DIR, "output/tables/stgn3__priority_targets__ranked.tsv"))
p_sym <- unique(priority_dt$symbol)

## 化合物-靶点交叉表
inter_dt <- fread(file.path(STGN3_DIR, "output/tables/stgn3__intersection__per_compound.tsv"))

## stgn5C 综合评分（用于化合物排序背景）
core_dt <- fread(file.path(STGN5C_DIR, "output/tables/stgn5C__core_targets__final.tsv"))
comp_eff <- fread(file.path(STGN5C_DIR, "output/tables/stgn5C__compound_efficacy_summary.tsv"))

## stg11D LR pairs
lr_dt <- fread(file.path(STG11D_DIR, "output/tables/stg11D__lr_all_pairs__wt.tsv"))

## stg11E 三个模块
mel_dt <- fread(file.path(STG11E_DIR, "output/tables/stg11E__melanin_reception__wt.tsv"))
mmp_dt <- fread(file.path(STG11E_DIR, "output/tables/stg11E__mmp_family__wt.tsv"))
p38_dt <- fread(file.path(STG11E_DIR, "output/tables/stg11E__p38_feedback__deg__wt.tsv"))

message("  Priority targets: ", length(p_sym))
message("  Compounds: ", uniqueN(inter_dt$compound_id))
message("  LR pairs (all rows): ", nrow(lr_dt))
message("  stg11E genes — melanin: ", nrow(mel_dt),
        "  mmp: ", nrow(mmp_dt),
        "  p38: ", nrow(p38_dt))

## ── [1] stg11D × 优先靶点 ────────────────────────────────────────────────────
message("\n[1] stg11D LR pairs × priority targets")

## 标注 LR pair 中哪些是优先靶点（配体端或受体端）
lr_dt[, ligand_in_priority   := ligand.symbol %in% p_sym]
lr_dt[, receptor_syms        := lapply(strsplit(receptor.symbol, ",\\s*"), trimws)]
lr_dt[, receptor_priority    := sapply(receptor_syms, function(r) paste(r[r %in% p_sym], collapse = "|"))]
lr_dt[, has_receptor_priority := receptor_priority != ""]

## 筛选有优先靶点参与的 LR pairs
lr_hit <- lr_dt[(ligand_in_priority | has_receptor_priority)]
message("  LR pairs with priority overlap: ",
        nrow(lr_hit), " rows  (",
        uniqueN(lr_hit$interaction_name), " unique interactions)")

## 统计每个时间点的显著 LR 数
for (tp in c("WT_06h", "WT_24h")) {
  n_total <- sum(lr_hit$timepoint == tp)
  n_sig   <- sum(lr_hit$timepoint == tp & lr_hit$sig_ligand == TRUE)
  message("  ", tp, ": total=", n_total, "  sig=", n_sig)
}

## 构建输出表：每行一条 LR × 优先靶点记录
cell_cols <- c("melanocyte", "dermal_fibroblast", "langerhans_cell", "vascular_endothelial")

lr_out <- lr_hit[, {
  ligand_gene   <- fifelse(ligand_in_priority, ligand.symbol, NA_character_)
  receptor_gene <- fifelse(has_receptor_priority, receptor_priority, NA_character_)
  active_cells  <- paste(cell_cols[unlist(.SD[, ..cell_cols]) == TRUE], collapse = "|")
  .(
    timepoint       = timepoint,
    pathway         = pathway_name,
    interaction     = interaction_name,
    ligand          = ligand.symbol,
    receptor        = receptor.symbol,
    priority_ligand = ligand_gene,
    priority_receptor = receptor_gene,
    direction       = direction,
    sig_ligand      = sig_ligand,
    active_cell_types = active_cells
  )
}]

## 每个基因参与的 LR 数汇总（按时间点 + sig）
priority_lr_genes <- rbindlist(list(
  lr_out[!is.na(priority_ligand),
         .(gene = priority_ligand, role = "ligand",
           timepoint, pathway, sig_ligand, direction)],
  lr_out[!is.na(priority_receptor), {
    genes <- unlist(strsplit(priority_receptor, "\\|"))
    lapply(genes, function(g)
      data.table(gene = g, role = "receptor",
                 timepoint, pathway, sig_ligand, direction))
  }]
), fill = TRUE)

## 汇总：每个基因 × 时间点，统计参与的通路数和显著 LR 数
gene_lr_summary <- priority_lr_genes[, .(
  n_pathways = uniqueN(pathway),
  n_sig_lr   = sum(sig_ligand == TRUE, na.rm = TRUE),
  pathways   = paste(sort(unique(pathway)), collapse = "|"),
  role       = paste(sort(unique(role)), collapse = "/")
), by = .(gene, timepoint)]
setorder(gene_lr_summary, -n_sig_lr, gene)

message("\n  Gene-level LR summary:")
print(gene_lr_summary)

## 按通路汇总（sig only）
pathway_summary <- lr_out[sig_ligand == TRUE, .(
  n_interactions = .N,
  priority_ligands   = paste(sort(unique(na.omit(priority_ligand))), collapse = "|"),
  priority_receptors = paste(sort(unique(na.omit(priority_receptor))), collapse = "|"),
  directions         = paste(sort(unique(direction)), collapse = "/"),
  timepoints         = paste(sort(unique(timepoint)), collapse = "+")
), by = pathway]
setorder(pathway_summary, -n_interactions)

message("\n  Pathway summary (sig LR pairs with priority target):")
print(pathway_summary)

## 合并化合物信息到 gene_lr_summary
comp_per_gene <- inter_dt[, .(
  compounds    = paste(sort(unique(compound_id)), collapse = "|"),
  n_compounds  = uniqueN(compound_id)
), by = symbol]

gene_lr_summary <- merge(gene_lr_summary,
                          comp_per_gene, by.x = "gene", by.y = "symbol",
                          all.x = TRUE)
gene_lr_summary[is.na(n_compounds), n_compounds := 0L]
gene_lr_summary[is.na(compounds),   compounds   := ""]

fwrite(gene_lr_summary,
       file.path(OUT_TAB, "stgn5D__lr_priority_overlap__wt.tsv"),
       sep = "\t", quote = FALSE)
message("\n  Saved: stgn5D__lr_priority_overlap__wt.tsv")

## ── [2] stg11E × 优先靶点 ────────────────────────────────────────────────────
message("\n[2] stg11E skin biology modules × priority targets")

## 合并三个模块，统一 module 列
mel_dt[, module := "melanin_reception"]
mmp_dt[, module := "mmp_family"]
p38_dt[, module := "p38_feedback"]

## 统一 functional_group/family → subgroup
if (!"functional_group" %in% names(mmp_dt)) mmp_dt[, functional_group := family]
if (!"functional_group" %in% names(p38_dt)) p38_dt[, functional_group := "dusp_socs_p38"]

skin_dt <- rbindlist(list(
  mel_dt[, .(symbol, module, functional_group,
             baseMean, lfc_06h, padj_06h, sig_06h,
             lfc_24h, padj_24h, sig_24h)],
  mmp_dt[, .(symbol, module, functional_group,
              baseMean, lfc_06h, padj_06h, sig_06h,
              lfc_24h, padj_24h, sig_24h)],
  p38_dt[, .(symbol, module, functional_group = "dusp_socs_p38",
              baseMean, lfc_06h, padj_06h, sig_06h,
              lfc_24h, padj_24h, sig_24h)]
), fill = TRUE)

## 筛选优先靶点重叠
skin_priority <- skin_dt[symbol %in% p_sym]
message("  stg11E genes in priority targets: ", nrow(skin_priority))

## 添加时序模式标注
skin_priority[, temporal_pattern := fcase(
  sig_06h & sig_24h & sign(lfc_06h) != sign(lfc_24h), "biphasic",
  sig_06h & sig_24h & sign(lfc_06h) == sign(lfc_24h), "persistent",
  sig_06h & !sig_24h, "06h_only",
  !sig_06h & sig_24h, "24h_dominant",
  default = "not_sig"
)]

## 添加化合物信息
skin_priority <- merge(skin_priority, comp_per_gene,
                        by = "symbol", all.x = TRUE)
skin_priority[is.na(n_compounds), n_compounds := 0L]
skin_priority[is.na(compounds),   compounds   := ""]

## 添加 stgn5C 综合评分
skin_priority <- merge(skin_priority,
                        core_dt[, .(symbol, integrated_score)],
                        by = "symbol", all.x = TRUE)

setorder(skin_priority, module, -n_compounds)

message("\n  stg11E × priority overlap detail:")
print(skin_priority[, .(symbol, module, functional_group, temporal_pattern,
                         lfc_06h, sig_06h, lfc_24h, sig_24h,
                         n_compounds, compounds, integrated_score)])

fwrite(skin_priority,
       file.path(OUT_TAB, "stgn5D__skin_gene_overlap__wt.tsv"),
       sep = "\t", quote = FALSE)
message("\n  Saved: stgn5D__skin_gene_overlap__wt.tsv")

## ── [3] 化合物皮肤语境覆盖评分 ───────────────────────────────────────────────
message("\n[3] Compound skin context coverage scoring")

## 3A — stg11D 覆盖：每个化合物命中的显著 LR 通路数（06h + 24h）
## 先建"gene → compound"映射
gene_to_comps <- inter_dt[, .(compound_id, symbol)]

## stg11D：sig LR 中的优先靶点基因 → 对应化合物
sig_lr_genes <- priority_lr_genes[sig_ligand == TRUE,
                                   .(gene, timepoint, pathway, direction)]
sig_lr_genes <- unique(sig_lr_genes)

comp_lr <- merge(sig_lr_genes, gene_to_comps,
                  by.x = "gene", by.y = "symbol", allow.cartesian = TRUE)

comp_lr_summary <- comp_lr[, .(
  n_lr_pathways_06h = uniqueN(pathway[timepoint == "WT_06h"]),
  n_lr_pathways_24h = uniqueN(pathway[timepoint == "WT_24h"]),
  lr_pathways       = paste(sort(unique(pathway)), collapse = "|"),
  lr_genes_hit      = paste(sort(unique(gene)), collapse = "|")
), by = compound_id]

## 3B — stg11E 覆盖：每个化合物命中的 stg11E 优先靶点数 + 模块数
comp_skin_e <- merge(gene_to_comps,
                      skin_priority[, .(symbol, module, temporal_pattern,
                                         lfc_06h, lfc_24h)],
                      by = "symbol")

comp_skin_e_summary <- comp_skin_e[, .(
  n_skin_genes      = uniqueN(symbol),
  n_skin_modules    = uniqueN(module),
  skin_genes        = paste(sort(unique(symbol)), collapse = "|"),
  skin_modules      = paste(sort(unique(module)), collapse = "|"),
  has_biphasic      = any(temporal_pattern == "biphasic"),
  has_24h_dominant  = any(temporal_pattern == "24h_dominant")
), by = compound_id]

## 3C — 合并 + 综合覆盖评分
all_compounds <- data.table(compound_id = unique(inter_dt$compound_id))

comp_coverage <- merge(all_compounds, comp_lr_summary,  by = "compound_id", all.x = TRUE)
comp_coverage <- merge(comp_coverage, comp_skin_e_summary, by = "compound_id", all.x = TRUE)
comp_coverage <- merge(comp_coverage, comp_eff[, .(compound_id, efficacy_score, compound_rank)],
                        by = "compound_id", all.x = TRUE)

## 填充 NA
for (col in c("n_lr_pathways_06h","n_lr_pathways_24h","n_skin_genes","n_skin_modules")) {
  comp_coverage[is.na(get(col)), (col) := 0L]
}
comp_coverage[is.na(has_biphasic),     has_biphasic     := FALSE]
comp_coverage[is.na(has_24h_dominant), has_24h_dominant := FALSE]

## 皮肤语境覆盖评分（0-100）
normalize_01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (rng[1] == rng[2]) return(rep(0, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

comp_coverage[, skin_context_score := round(100 * (
  normalize_01(n_lr_pathways_06h + n_lr_pathways_24h) * 0.40 +
  normalize_01(n_skin_genes)                           * 0.35 +
  normalize_01(n_skin_modules)                         * 0.25
), 1)]

setorder(comp_coverage, -skin_context_score)
comp_coverage[, skin_rank := seq_len(.N)]

message("\n  Compound skin context coverage:")
print(comp_coverage[, .(compound_id, skin_rank, skin_context_score,
                          n_lr_pathways_06h, n_lr_pathways_24h,
                          n_skin_genes, n_skin_modules,
                          has_biphasic, has_24h_dominant,
                          efficacy_score)])

fwrite(comp_coverage,
       file.path(OUT_TAB, "stgn5D__compound_skin_coverage__wt.tsv"),
       sep = "\t", quote = FALSE)
message("\n  Saved: stgn5D__compound_skin_coverage__wt.tsv")

## 3D — 文章用汇总表：每个化合物一行，字段齐全，可直接引用
## 皮肤靶点（stg11E）列表，标注时序模式
skin_gene_per_comp <- comp_skin_e[, .(
  skin_targets_06h = paste(sort(unique(
    symbol[temporal_pattern %in% c("06h_only","persistent","biphasic")]
  )), collapse = "|"),
  skin_targets_24h = paste(sort(unique(
    symbol[temporal_pattern %in% c("24h_dominant","persistent","biphasic")]
  )), collapse = "|"),
  skin_targets_biphasic = paste(sort(unique(
    symbol[temporal_pattern == "biphasic"]
  )), collapse = "|")
), by = compound_id]

## LR 通路列表（06h / 24h 分开）— comp_lr 已仅含 sig=TRUE 行
lr_path_per_comp <- comp_lr[, .(
  lr_pathways_06h = paste(sort(unique(pathway[timepoint == "WT_06h"])), collapse = "|"),
  lr_pathways_24h = paste(sort(unique(pathway[timepoint == "WT_24h"])), collapse = "|"),
  lr_genes_06h    = paste(sort(unique(gene[timepoint == "WT_06h"])), collapse = "|"),
  lr_genes_24h    = paste(sort(unique(gene[timepoint == "WT_24h"])), collapse = "|")
), by = compound_id]

ranking_summary <- merge(
  comp_coverage[, .(compound_id, skin_rank, skin_context_score,
                     n_lr_pathways_06h, n_lr_pathways_24h,
                     n_skin_genes, n_skin_modules,
                     has_biphasic, has_24h_dominant,
                     efficacy_score, compound_rank)],
  lr_path_per_comp, by = "compound_id", all.x = TRUE
)
ranking_summary <- merge(ranking_summary, skin_gene_per_comp,
                          by = "compound_id", all.x = TRUE)

## 空字符填充
for (col in c("lr_pathways_06h","lr_pathways_24h",
              "lr_genes_06h","lr_genes_24h",
              "skin_targets_06h","skin_targets_24h","skin_targets_biphasic")) {
  ranking_summary[is.na(get(col)), (col) := ""]
}

## 定义时间窗标注
ranking_summary[, action_window := fcase(
  n_lr_pathways_06h > 0 & n_lr_pathways_24h > 0 & n_skin_genes > 0,
    "06h+24h (LR+skin)",
  n_lr_pathways_06h > 0 & n_lr_pathways_24h > 0,
    "06h+24h (LR)",
  n_lr_pathways_06h > 0 & n_skin_genes > 0,
    "06h (LR+skin)",
  n_lr_pathways_24h > 0 & n_skin_genes > 0,
    "24h (LR+skin)",
  n_skin_genes > 0,
    "skin only",
  default = "none"
)]

setorder(ranking_summary, skin_rank)
setcolorder(ranking_summary, c(
  "skin_rank", "compound_id", "skin_context_score", "efficacy_score",
  "compound_rank", "action_window",
  "n_lr_pathways_06h", "n_lr_pathways_24h",
  "lr_pathways_06h", "lr_pathways_24h",
  "lr_genes_06h", "lr_genes_24h",
  "n_skin_genes", "n_skin_modules",
  "skin_targets_06h", "skin_targets_24h", "skin_targets_biphasic",
  "has_biphasic", "has_24h_dominant"
))

message("\n  Ranking summary (article-ready):")
print(ranking_summary[, .(skin_rank, compound_id, skin_context_score,
                            efficacy_score, action_window,
                            n_lr_pathways_06h, n_lr_pathways_24h,
                            n_skin_genes)])

out_ranking <- file.path(OUT_TAB, "stgn5D__skin_ranking_summary__wt.tsv")
fwrite(ranking_summary, out_ranking, sep = "\t", quote = FALSE)
message("  Saved: stgn5D__skin_ranking_summary__wt.tsv")

## ── [4] 可视化 A：化合物 × 皮肤通路覆盖热图 ─────────────────────────────────
message("\n[4] Heatmap: compound × skin pathway")

## 构建化合物 × 通路矩阵（stg11D）
## 行：化合物，列：显著 LR 通路，值：该化合物在该通路中命中的靶点数
hm_lr <- comp_lr[, .(n_targets = uniqueN(gene)), by = .(compound_id, pathway)]

## 完整通路列表（出现在至少 1 个化合物的）
all_pathways <- sort(unique(hm_lr$pathway))
all_comps    <- comp_coverage[order(skin_rank), compound_id]

hm_wide <- dcast(hm_lr, compound_id ~ pathway,
                  value.var = "n_targets", fill = 0)
## 补充缺失化合物行
missing_comps <- setdiff(all_comps, hm_wide$compound_id)
if (length(missing_comps) > 0) {
  empty_rows <- data.table(compound_id = missing_comps)
  for (col in setdiff(names(hm_wide), "compound_id"))
    empty_rows[, (col) := 0L]
  hm_wide <- rbindlist(list(hm_wide, empty_rows), fill = TRUE)
}
## 按 skin_rank 排序化合物行
hm_wide[, compound_id := factor(compound_id, levels = rev(all_comps))]
setorder(hm_wide, compound_id)

## 转 long 格式绘图
hm_long <- melt(hm_wide, id.vars = "compound_id",
                 variable.name = "pathway", value.name = "n_targets")

## 加入 stg11E 模块信息（单独标注列）
skin_e_long <- comp_skin_e[, .(
  pathway = paste0("11E:", module),
  n_targets = uniqueN(symbol)
), by = .(compound_id, module)]
skin_e_long[, pathway := paste0("11E:", sub("_", "\n", module))]
skin_e_agg <- skin_e_long[, .(n_targets = sum(n_targets)), by = .(compound_id, pathway)]

## 合并两个部分
hm_long_all <- rbindlist(list(
  hm_long[n_targets > 0 | compound_id %in% all_comps],
  skin_e_agg
), fill = TRUE)

## 为通路添加来源前缀标签
hm_long_all[, source := fifelse(grepl("^11E:", pathway), "stg11E", "stg11D")]
hm_long_all[, pathway_label := as.character(pathway)]

## 只保留至少有 1 个化合物命中的通路列
active_paths <- hm_long_all[n_targets > 0, unique(pathway_label)]
hm_plot <- hm_long_all[pathway_label %in% active_paths]

## 通路排序：先 stg11D（按化合物总命中降序），后 stg11E
path_order_11d <- hm_plot[source == "stg11D",
                            .(total = sum(n_targets)), by = pathway_label][
  order(-total), pathway_label]
path_order_11e <- hm_plot[source == "stg11E",
                            .(total = sum(n_targets)), by = pathway_label][
  order(-total), pathway_label]
path_order <- c(path_order_11d, path_order_11e)

hm_plot[, pathway_label := factor(pathway_label, levels = path_order)]
hm_plot[, compound_id   := factor(compound_id,
                                   levels = rev(comp_coverage[order(skin_rank), compound_id]))]

p_hm <- ggplot(hm_plot, aes(x = pathway_label, y = compound_id,
                              fill = as.numeric(n_targets))) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(n_targets > 0, n_targets, "")),
            size = 6 / .pt, color = "white", fontface = "bold") +
  facet_grid(. ~ source, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#f0f4ff", high = "#1a3a6b",
                       name = "Targets\nhit", na.value = "grey95") +
  labs(
    title    = "stgn5D — Compound × UV skin pathway coverage",
    subtitle = paste0(
      "Left: stg11D significant LR pathways (sig_ligand, 06h+24h combined)  |  ",
      "Right: stg11E skin biology modules\n",
      "Value = number of priority targets hit by compound in that pathway; ",
      "rows ordered by skin_context_score"
    ),
    x = NULL, y = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title      = element_text(size = 9, face = "bold"),
    plot.subtitle   = element_text(size = 6.5, color = "grey40"),
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y     = element_text(size = 7),
    strip.text      = element_text(size = 7.5, face = "bold"),
    legend.text     = element_text(size = 7),
    panel.grid      = element_blank()
  )

out_hm <- file.path(OUT_FIG, "stgn5D__skin_heatmap__wt.png")
ggsave(out_hm, p_hm, width = 14, height = 7, dpi = 130)
message("  Saved: ", basename(out_hm))

## ── [5] 可视化 B：化合物皮肤语境覆盖 lollipop ───────────────────────────────
message("\n[5] Lollipop: compound skin context score")

lol_dt <- copy(comp_coverage)
setorder(lol_dt, skin_context_score)
lol_dt[, compound_id := factor(compound_id, levels = compound_id)]

## 分层标注
lol_dt[, label_tier := fcase(
  n_skin_genes >= 3 & n_lr_pathways_06h >= 5,  "High (LR+skin)",
  n_skin_genes >= 2 | n_lr_pathways_06h >= 3,  "Medium",
  default = "Low"
)]

tier_colors <- c("High (LR+skin)" = "#7b3294",
                  "Medium"         = "#2166ac",
                  "Low"            = "#92c5de")

p_lol <- ggplot(lol_dt, aes(x = skin_context_score, y = compound_id,
                              color = label_tier)) +
  geom_segment(aes(x = 0, xend = skin_context_score, yend = compound_id),
               linewidth = 0.6, color = "grey80") +
  geom_point(aes(size = n_skin_genes + n_lr_pathways_06h + n_lr_pathways_24h),
             alpha = 0.9) +
  geom_text(aes(label = paste0(
    "LR:", n_lr_pathways_06h, "/", n_lr_pathways_24h,
    "  E:", n_skin_genes
  )), hjust = -0.15, size = 6 / .pt, color = "grey30") +
  scale_color_manual(values = tier_colors, name = "Coverage tier") +
  scale_size_continuous(range = c(2, 7), name = "Total targets") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(
    title    = "stgn5D — Compound skin context coverage score",
    subtitle = paste0(
      "Score = LR pathway coverage (40%) + stg11E gene coverage (35%) + module breadth (25%)\n",
      "Label: LR=stg11D sig pathways (06h/24h)  E=stg11E priority targets"
    ),
    x = "Skin context score", y = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title    = element_text(size = 9, face = "bold"),
    plot.subtitle = element_text(size = 6.5, color = "grey40"),
    axis.text     = element_text(size = 7),
    legend.text   = element_text(size = 7),
    panel.grid.minor = element_blank()
  )

out_lol <- file.path(OUT_FIG, "stgn5D__compound_skin_score__wt.png")
ggsave(out_lol, p_lol,
       width = 9, height = max(5, nrow(lol_dt) * 0.30 + 2),
       dpi = 130)
message("  Saved: ", basename(out_lol))

## ── [6] Manifest ──────────────────────────────────────────────────────────────
message("\n[6] Writing manifest")

checksum <- function(p) if (file.exists(p)) unname(md5sum(p)) else NA_character_
mtime_s  <- function(p) if (file.exists(p))
  format(file.info(p)$mtime, "%Y-%m-%d %H:%M:%S") else NA_character_

inputs <- c(
  file.path(STG11D_DIR, "output/tables/stg11D__lr_all_pairs__wt.tsv"),
  file.path(STG11E_DIR, "output/tables/stg11E__melanin_reception__wt.tsv"),
  file.path(STG11E_DIR, "output/tables/stg11E__mmp_family__wt.tsv"),
  file.path(STG11E_DIR, "output/tables/stg11E__p38_feedback__deg__wt.tsv"),
  file.path(STGN3_DIR,  "output/tables/stgn3__priority_targets__ranked.tsv"),
  file.path(STGN3_DIR,  "output/tables/stgn3__intersection__per_compound.tsv"),
  file.path(STGN5C_DIR, "output/tables/stgn5C__core_targets__final.tsv"),
  file.path(STGN5C_DIR, "output/tables/stgn5C__compound_efficacy_summary.tsv")
)
outputs <- c(
  file.path(OUT_TAB, "stgn5D__lr_priority_overlap__wt.tsv"),
  file.path(OUT_TAB, "stgn5D__skin_gene_overlap__wt.tsv"),
  file.path(OUT_TAB, "stgn5D__compound_skin_coverage__wt.tsv"),
  file.path(OUT_TAB, "stgn5D__skin_ranking_summary__wt.tsv"),
  file.path(OUT_FIG, "stgn5D__skin_heatmap__wt.png"),
  file.path(OUT_FIG, "stgn5D__compound_skin_score__wt.png")
)

manifest <- data.frame(
  stage     = "stgn5D",
  role      = c(rep("input", length(inputs)), rep("output", length(outputs))),
  file_path = c(inputs, outputs),
  filename  = basename(c(inputs, outputs)),
  md5       = sapply(c(inputs, outputs), checksum),
  mtime     = sapply(c(inputs, outputs), mtime_s),
  note      = c(
    "stg11D LR pair 全表（06h+24h）",
    "stg11E 黑素接收模块",
    "stg11E MMP家族模块",
    "stg11E p38反馈模块（06h+24h）",
    "stgn3 优先靶点排名表",
    "stgn3 化合物-靶点交叉表",
    "stgn5C 核心靶点综合评分",
    "stgn5C 化合物有效性评分",
    "stg11D LR pairs × 优先靶点汇总",
    "stg11E × 优先靶点时序模式",
    "化合物皮肤语境覆盖评分（含所有字段）",
    "化合物皮肤语境排名汇总（文章用，含通路/靶点/时间窗）",
    "化合物 × 皮肤通路覆盖热图",
    "化合物皮肤语境评分 lollipop"
  ),
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  stringsAsFactors = FALSE
)

out_manifest <- file.path(STAGE_DIR, "output/manifests", "stgn5D__manifest.tsv")
fwrite(manifest, out_manifest, sep = "\t", quote = FALSE)
message("  Manifest saved: ", basename(out_manifest))

message("\n=== stgn5D_skin_context DONE  ", Sys.time(), " ===")
sink(type = "message"); sink()
