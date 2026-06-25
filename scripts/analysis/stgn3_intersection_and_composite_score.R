## stgn3_intersection.R
## Compound targets (stgn2A) × Disease gene sets (stgn0B) — intersection analysis
##
## Steps:
##   [0] Load data
##   [1] ENSG mapping (gene_symbol → ENSG via stg00 ID map + protein name remap table)
##   [2] Intersection: per-compound-target rows with disease annotations
##   [3] Fisher enrichment per compound (background: Layer 1, 8,145 genes)
##   [4] Priority targets ranked list
##   [5] Figures: UpSet plot + Fisher bubble
##   [6] Overlap audit
##   [7] Manifest

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(tools)
})

STAGE_DIR  <- "/home/rstudio/project/stgn3_intersection"
STG00_DIR  <- "/home/rstudio/project/stg00_ingest_pinning"
STGN0B_DIR <- "/home/rstudio/project/stgn0B_disease_target_ingest"
STGN2A_DIR <- "/home/rstudio/project/stgn2A_target_prediction"

OUT_TABLES  <- file.path(STAGE_DIR, "output/tables")
OUT_AUDITS  <- file.path(STAGE_DIR, "output/audits")
OUT_FIGURES <- file.path(STAGE_DIR, "output/figures")
OUT_MANIFESTS <- file.path(STAGE_DIR, "output/manifests")
LOG_DIR     <- file.path(STAGE_DIR, "logs")

for (d in c(OUT_TABLES, OUT_AUDITS, OUT_FIGURES, OUT_MANIFESTS, LOG_DIR))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(LOG_DIR, "stgn3__intersection.txt")
con_log  <- file(log_file, open = "wt")
sink(con_log, split = TRUE)
sink(con_log, type = "message", append = TRUE)
message("=== stgn3_intersection  ", Sys.time(), " ===")

## ── [0] Load data ─────────────────────────────────────────────────────────────
message("\n[0] Loading data")

id_map <- fread(
  file.path(STG00_DIR, "output/store/ref/id_maps/ensembl_to_symbol__3.18.0.tsv.gz"),
  sep = "\t"
)
message("  ID map: ", nrow(id_map), " rows  ",
        uniqueN(id_map$ensg), " ENSG  ", uniqueN(id_map$symbol), " symbols")

targets_dt <- fread(
  file.path(STGN2A_DIR, "output/store/plant_targets/stgn2A__targets__final.tsv"),
  sep = "\t"
)
message("  stgn2A targets: ", nrow(targets_dt), " rows  ",
        uniqueN(targets_dt$compound_id), " compounds  ",
        uniqueN(targets_dt$gene_symbol), " gene_symbols")

dis_union <- fread(
  file.path(STGN0B_DIR, "output/store/disease_targets/stgn0B__disease_genes__union.tsv"),
  sep = "\t"
)
dis_06h <- fread(
  file.path(STGN0B_DIR, "output/store/disease_targets/stgn0B__disease_genes__uv_06h.tsv"),
  sep = "\t"
)
dis_24h <- fread(
  file.path(STGN0B_DIR, "output/store/disease_targets/stgn0B__disease_genes__uv_24h.tsv"),
  sep = "\t"
)
message("  Disease genes — union: ", nrow(dis_union),
        "  06h: ", nrow(dis_06h), "  24h: ", nrow(dis_24h))

layer1 <- fread(
  file.path(STGN0B_DIR, "output/store/network_background/stgn0B__ppi_layer1_background.tsv"),
  sep = "\t"
)
layer2 <- fread(
  file.path(STGN0B_DIR, "output/store/network_background/stgn0B__double_confirmed_layer2.tsv"),
  sep = "\t"
)
message("  Layer 1 background: ", nrow(layer1), " genes")
message("  Layer 2 double-confirmed: ", nrow(layer2), " genes")

## ── [1] ENSG mapping ──────────────────────────────────────────────────────────
message("\n[1] Mapping gene_symbol → ENSG")

## Build SYMBOL → ENSG lookup (one ENSG per symbol; keep first)
sym2ensg <- unique(id_map[, .(symbol, ensg)])
sym2ensg <- sym2ensg[!is.na(symbol) & symbol != ""][!duplicated(symbol)]

## Step 1a: 直接 HGNC symbol 映射
targets_ensg <- merge(targets_dt, sym2ensg,
                      by.x = "gene_symbol", by.y = "symbol", all.x = TRUE)

## Step 1b: 对未映射靶点，使用蛋白质名补全映射表
remap_dt <- fread(
  file.path(OUT_TABLES, "stgn3__protein_name_remap.tsv"), sep = "\t"
)
message("  补全映射表: ", nrow(remap_dt), " 条记录")

unmapped_idx <- is.na(targets_ensg$ensg)
targets_ensg_unmapped <- targets_ensg[unmapped_idx]
targets_ensg_unmapped[, ensg := NULL]

remap_lookup <- remap_dt[!is.na(mapped_ensg),
                          .(gene_symbol, ensg = mapped_ensg, mapped_symbol)]
targets_remapped <- merge(targets_ensg_unmapped, remap_lookup,
                          by = "gene_symbol", all.x = TRUE)

## 合并：直接映射 + 补全映射
targets_ensg_direct <- targets_ensg[!unmapped_idx]
targets_ensg_direct[, mapped_symbol := gene_symbol]
targets_all <- rbindlist(list(targets_ensg_direct, targets_remapped), fill = TRUE)

n_total    <- uniqueN(targets_dt$gene_symbol)
n_mapped   <- uniqueN(targets_all[!is.na(ensg), gene_symbol])
n_unmapped <- n_total - n_mapped
message("  Unique gene_symbols: ", n_total,
        "  mapped (直接+补全): ", n_mapped,
        "  仍未映射: ", n_unmapped)

## Keep only mapped rows for downstream analysis
targets_mapped <- targets_all[!is.na(ensg)]
message("  Rows after ENSG filter: ", nrow(targets_mapped),
        "  compounds: ", uniqueN(targets_mapped$compound_id),
        "  unique ENSG: ", uniqueN(targets_mapped$ensg))

## ── 按 (compound_id, ensg) 去重，统一使用 canonical HGNC symbol ──────────────
## 同一 ENSG 可能来自多个原始名（如 AKR1B1 和 ALDO-KETO REDUCTASE...）
## 优先保留 confidence=high，其次保留先出现的行
ensg2sym <- unique(id_map[, .(ensg, symbol)])[!duplicated(ensg)]
targets_mapped <- merge(targets_mapped, ensg2sym,
                        by = "ensg", all.x = TRUE, suffixes = c("_orig", ""))
## symbol 列现在是 canonical HGNC symbol；gene_symbol 保留原始名供审计
conf_order <- c("high" = 1L, "medium" = 2L, "low" = 3L)
targets_mapped[, conf_rank := conf_order[confidence]]
targets_mapped[is.na(conf_rank), conf_rank := 9L]
setorder(targets_mapped, compound_id, ensg, conf_rank)
targets_mapped <- targets_mapped[!duplicated(paste(compound_id, ensg))]
targets_mapped[, conf_rank := NULL]

n_before <- nrow(targets_all[!is.na(ensg)])
n_after  <- nrow(targets_mapped)
message("  去重后 (compound_id × ENSG): ", n_after,
        " 行（去除重复 ", n_before - n_after, " 行）")
message("  唯一 canonical symbols: ", uniqueN(targets_mapped$symbol))

## ── [2] Intersection ──────────────────────────────────────────────────────────
message("\n[2] Building intersection: compound targets × disease gene sets")

dis_union_ensg <- dis_union$ensg
dis_06h_ensg   <- dis_06h$ensg
dis_24h_ensg   <- dis_24h$ensg
layer2_ensg    <- layer2$ensg

## Annotate each target row with disease membership
targets_mapped[, in_disease_union := ensg %in% dis_union_ensg]
targets_mapped[, in_disease_06h   := ensg %in% dis_06h_ensg]
targets_mapped[, in_disease_24h   := ensg %in% dis_24h_ensg]
targets_mapped[, in_layer2        := ensg %in% layer2_ensg]

## Attach disease gene annotations for union members
dis_union_ann <- dis_union[, .(ensg, lfc_06h, padj_06h, direction_06h,
                                lfc_24h, padj_24h, direction_24h,
                                in_06h, in_24h, consistent_direction)]
targets_ann <- merge(targets_mapped, dis_union_ann, by = "ensg", all.x = TRUE)

## Subset to intersection (in disease union)
intersect_dt <- targets_ann[in_disease_union == TRUE]
message("  Intersection rows (union): ", nrow(intersect_dt),
        "  compounds: ", uniqueN(intersect_dt$compound_id),
        "  unique targets: ", uniqueN(intersect_dt$ensg))
message("  Also in 06h: ", sum(intersect_dt$in_disease_06h, na.rm = TRUE),
        "  Also in 24h: ", sum(intersect_dt$in_disease_24h, na.rm = TRUE),
        "  In Layer 2: ", sum(intersect_dt$in_layer2, na.rm = TRUE))

## Attach Layer 2 annotations
layer2_ann <- layer2[, .(ensg, wgcna_module,
                          confirmed_06h, confirmed_24h,
                          leiden_community_06h, leiden_community_24h,
                          fisher_padj_06h, fisher_padj_24h,
                          uv_lfc_06h, uv_lfc_24h,
                          uv_direction_06h, uv_direction_24h)]
intersect_dt <- merge(intersect_dt, layer2_ann, by = "ensg", all.x = TRUE)

## Final column order
col_order <- c("compound_id", "symbol", "ensg", "gene_symbol", "target_name",
               "layer", "source", "confidence",
               "in_disease_union", "in_disease_06h", "in_disease_24h",
               "lfc_06h", "padj_06h", "direction_06h",
               "lfc_24h", "padj_24h", "direction_24h",
               "in_06h", "in_24h", "consistent_direction",
               "in_layer2", "wgcna_module",
               "confirmed_06h", "confirmed_24h",
               "uv_lfc_06h", "uv_lfc_24h",
               "uv_direction_06h", "uv_direction_24h",
               "fisher_padj_06h", "fisher_padj_24h")
col_order <- intersect(col_order, names(intersect_dt))
intersect_out <- intersect_dt[, col_order, with = FALSE]
setorder(intersect_out, compound_id, gene_symbol)

out_intersect <- file.path(OUT_TABLES, "stgn3__intersection__per_compound.tsv")
fwrite(intersect_out, out_intersect, sep = "\t", quote = FALSE)
message("  Intersection table saved: ", basename(out_intersect))

## ── [3] Fisher enrichment per compound ───────────────────────────────────────
message("\n[3] Fisher enrichment per compound (background: Layer 1, ",
        nrow(layer1), " genes)")

layer1_ensg <- layer1$ensg
N_bg <- length(layer1_ensg)

compounds <- unique(targets_mapped$compound_id)
fisher_rows <- lapply(compounds, function(cid) {
  comp_targets <- unique(targets_mapped[compound_id == cid, ensg])
  ## Restrict to Layer 1 background
  comp_in_bg   <- intersect(comp_targets, layer1_ensg)
  dis_in_bg    <- intersect(dis_union_ensg, layer1_ensg)
  a <- length(intersect(comp_in_bg, dis_in_bg))
  b <- length(comp_in_bg) - a
  c <- length(dis_in_bg)  - a
  d <- N_bg - a - b - c
  if (d < 0) d <- 0L
  ft <- fisher.test(matrix(c(a, b, c, d), 2, 2), alternative = "greater")
  data.table(
    compound_id         = cid,
    n_compound_targets  = length(comp_targets),
    n_in_layer1         = length(comp_in_bg),
    n_disease_genes     = length(dis_in_bg),
    n_intersection      = a,
    n_background        = N_bg,
    odds_ratio          = ft$estimate,
    p_value             = ft$p.value
  )
})
fisher_dt <- rbindlist(fisher_rows)
fisher_dt[, p_adj_bh := p.adjust(p_value, method = "BH")]
fisher_dt[, significant := p_adj_bh < 0.05]
setorder(fisher_dt, p_adj_bh)

message("  Compounds tested: ", nrow(fisher_dt))
message("  Significant (padj < 0.05): ", sum(fisher_dt$significant))
print(fisher_dt[, .(compound_id, n_compound_targets, n_in_layer1,
                     n_intersection,
                     OR   = round(odds_ratio, 2),
                     padj = signif(p_adj_bh, 3),
                     sig  = significant)])

out_fisher <- file.path(OUT_TABLES, "stgn3__fisher_enrichment__per_compound.tsv")
fwrite(fisher_dt, out_fisher, sep = "\t", quote = FALSE)
message("  Fisher table saved: ", basename(out_fisher))

## ── [4] Priority targets ──────────────────────────────────────────────────────
message("\n[4] Building priority targets ranked list")

## Per-target: how many compounds hit it (within intersection)
## Use canonical symbol (symbol column) for grouping
target_hits <- intersect_dt[, .(
  n_compounds_hitting = uniqueN(compound_id),
  compounds_list      = paste(sort(unique(compound_id)), collapse = "|"),
  confidence_best     = ifelse(any(confidence == "high"), "high", "medium")
), by = .(ensg, symbol)]

## Attach disease and Layer 2 annotations (one row per target)
dis_ann_1row <- dis_union_ann[!duplicated(ensg)]
target_hits  <- merge(target_hits, dis_ann_1row, by = "ensg", all.x = TRUE)
target_hits[, in_layer2 := ensg %in% layer2_ensg]

layer2_1row <- layer2_ann[!duplicated(ensg)]
target_hits  <- merge(target_hits, layer2_1row, by = "ensg", all.x = TRUE)

## Composite score: n_compounds_hitting (primary) + confidence (secondary) + Layer 2 bonus
target_hits[, score_conf    := ifelse(confidence_best == "high", 2, 1)]
target_hits[, score_layer2  := ifelse(in_layer2, 3, 0)]
target_hits[, composite_score := n_compounds_hitting * 10 + score_conf + score_layer2]

setorder(target_hits, -composite_score, -n_compounds_hitting)

## Clean output columns
priority_cols <- c("ensg", "symbol", "n_compounds_hitting", "compounds_list",
                   "confidence_best", "in_layer2", "wgcna_module",
                   "lfc_06h", "padj_06h", "direction_06h",
                   "lfc_24h", "padj_24h", "direction_24h",
                   "in_06h", "in_24h", "consistent_direction",
                   "confirmed_06h", "confirmed_24h",
                   "uv_lfc_06h", "uv_lfc_24h",
                   "uv_direction_06h", "uv_direction_24h",
                   "composite_score")
priority_cols <- intersect(priority_cols, names(target_hits))
priority_dt   <- target_hits[, priority_cols, with = FALSE]

message("  Priority targets: ", nrow(priority_dt))
message("  Hit by ≥2 compounds: ", sum(priority_dt$n_compounds_hitting >= 2))
message("  In Layer 2: ", sum(priority_dt$in_layer2, na.rm = TRUE))
message("\n  Top 15:")
print(priority_dt[1:min(15, .N),
                  .(symbol, n_compounds_hitting, confidence_best,
                    in_layer2, composite_score)])

out_priority <- file.path(OUT_TABLES, "stgn3__priority_targets__ranked.tsv")
fwrite(priority_dt, out_priority, sep = "\t", quote = FALSE)
message("  Priority targets saved: ", basename(out_priority))

## ── [5] Figures ───────────────────────────────────────────────────────────────
message("\n[5] Generating figures")

## ── Figure 1: Fisher bubble plot ────────────────────────────────────────────
fisher_plot <- fisher_dt[n_intersection > 0]

## Attach compound names
comp_names <- unique(targets_dt[, .(compound_id,
                                     compound_name = compound_id)])  # fallback if no name col
if ("compound_name" %in% names(targets_dt)) {
  comp_names <- unique(targets_dt[, .(compound_id, compound_name)])
}
fisher_plot <- merge(fisher_plot, comp_names, by = "compound_id", all.x = TRUE)
fisher_plot[, neg_log10_padj := -log10(p_adj_bh + 1e-10)]
fisher_plot[, label := ifelse(significant, compound_id, NA_character_)]

p_bubble <- ggplot(fisher_plot,
                   aes(x = odds_ratio, y = neg_log10_padj,
                       size = n_intersection, color = significant)) +
  geom_point(alpha = 0.75) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label), size = 2.8, max.overlaps = 20,
                  na.rm = TRUE) +
  scale_color_manual(values = c("TRUE" = "#d94801", "FALSE" = "#6baed6")) +
  scale_size_continuous(range = c(2, 10), name = "n intersection") +
  labs(title = "stgn3 — Fisher enrichment: compound targets × UV disease genes",
       x = "Odds ratio", y = "-log10(padj)",
       color = "padj < 0.05") +
  theme_bw(base_size = 11)

out_bubble <- file.path(OUT_FIGURES, "stgn3__fisher_bubble__compounds.png")
ggsave(out_bubble, p_bubble, width = 8, height = 6, dpi = 120)
message("  Fisher bubble plot saved: ", basename(out_bubble))

## ── Figure 2: Compound × Target heatmap (top targets) ───────────────────────
## UpSet requires UpSetR; use a simple compound × target presence heatmap instead
top_targets <- priority_dt[1:min(40, .N), symbol]
mat_dt <- intersect_out[symbol %in% top_targets,
                         .(compound_id, symbol, in_layer2)]
mat_dt[, value := 1]
mat_wide <- dcast(mat_dt, symbol ~ compound_id, value.var = "value", fill = 0)
mat_m <- as.matrix(mat_wide[, -1, with = FALSE])
rownames(mat_m) <- mat_wide$symbol

## Color by compound (presence/absence)
mat_melt <- as.data.table(reshape2::melt(mat_m, varnames = c("symbol", "compound_id"),
                                          value.name = "hit"))
mat_melt[, layer2 := symbol %in% priority_dt[in_layer2 == TRUE, symbol]]

p_heat <- ggplot(mat_melt, aes(x = compound_id, y = symbol, fill = factor(hit))) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c("0" = "grey92", "1" = "#d94801"),
                    labels = c("0" = "no", "1" = "hit"),
                    name = "target hit") +
  labs(title = "stgn3 — Top priority targets × compounds",
       x = NULL, y = NULL) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7))

out_heat <- file.path(OUT_FIGURES, "stgn3__target_compound_heatmap.png")
ggsave(out_heat, p_heat, width = 10, height = 8, dpi = 120)
message("  Target-compound heatmap saved: ", basename(out_heat))

## ── [6] Overlap audit ─────────────────────────────────────────────────────────
message("\n[6] Building overlap audit")

audit_rows <- lapply(compounds, function(cid) {
  comp_all   <- unique(targets_dt[compound_id == cid, gene_symbol])
  comp_ensg  <- unique(targets_mapped[compound_id == cid, ensg])
  comp_l1    <- intersect(comp_ensg, layer1_ensg)
  data.table(
    compound_id              = cid,
    n_targets_total          = length(comp_all),
    n_targets_mapped_ensg    = length(comp_ensg),
    n_targets_in_layer1      = length(comp_l1),
    n_intersect_disease_union = length(intersect(comp_ensg, dis_union_ensg)),
    n_intersect_disease_06h  = length(intersect(comp_ensg, dis_06h_ensg)),
    n_intersect_disease_24h  = length(intersect(comp_ensg, dis_24h_ensg)),
    n_intersect_layer2       = length(intersect(comp_ensg, layer2_ensg))
  )
})
audit_dt <- rbindlist(audit_rows)
setorder(audit_dt, -n_intersect_disease_union)

out_audit <- file.path(OUT_AUDITS, "stgn3__overlap_audit__compound_x_disease.tsv")
fwrite(audit_dt, out_audit, sep = "\t", quote = FALSE)
message("  Overlap audit saved: ", basename(out_audit))

## ── [7] Manifest ──────────────────────────────────────────────────────────────
message("\n[7] Writing manifest")
checksum <- function(p) if (file.exists(p)) unname(md5sum(p)) else NA_character_
mtime_s  <- function(p) if (file.exists(p))
  format(file.info(p)$mtime, "%Y-%m-%d %H:%M:%S") else NA_character_
nrow_f   <- function(p) if (file.exists(p)) nrow(fread(p, sep = "\t")) else NA_integer_

inputs <- c(
  file.path(STGN2A_DIR, "output/store/plant_targets/stgn2A__targets__final.tsv"),
  file.path(STG00_DIR,  "output/store/ref/id_maps/ensembl_to_symbol__3.18.0.tsv.gz"),
  file.path(STGN0B_DIR, "output/store/disease_targets/stgn0B__disease_genes__union.tsv"),
  file.path(STGN0B_DIR, "output/store/disease_targets/stgn0B__disease_genes__uv_06h.tsv"),
  file.path(STGN0B_DIR, "output/store/disease_targets/stgn0B__disease_genes__uv_24h.tsv"),
  file.path(STGN0B_DIR, "output/store/network_background/stgn0B__ppi_layer1_background.tsv"),
  file.path(STGN0B_DIR, "output/store/network_background/stgn0B__double_confirmed_layer2.tsv")
)
outputs <- c(
  out_intersect,
  out_fisher,
  out_priority,
  out_bubble,
  out_heat,
  out_audit
)

manifest <- data.frame(
  stage     = "stgn3",
  role      = c(rep("input", length(inputs)), rep("output", length(outputs))),
  file_path = c(inputs, outputs),
  filename  = basename(c(inputs, outputs)),
  md5       = c(sapply(inputs, checksum), sapply(outputs, checksum)),
  n_rows    = c(sapply(inputs, function(p) tryCatch(nrow_f(p), error = function(e) NA_integer_)),
                sapply(outputs, function(p) tryCatch(nrow_f(p), error = function(e) NA_integer_))),
  mtime     = c(sapply(inputs, mtime_s), sapply(outputs, mtime_s)),
  note      = c("stgn2A compound targets (no PharmMapper)",
                "stg00 ENSG→SYMBOL ID map",
                "stgn0B disease genes union (11824)",
                "stgn0B disease genes 06h (10139)",
                "stgn0B disease genes 24h (4953)",
                "stgn0B Layer 1 PPI background (8145)",
                "stgn0B Layer 2 double-confirmed (1487)",
                "intersection per compound-target",
                "Fisher enrichment per compound",
                "priority targets ranked",
                "Fisher bubble plot",
                "target-compound heatmap",
                "overlap audit"),
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  stringsAsFactors = FALSE
)

out_manifest <- file.path(OUT_MANIFESTS, "stgn3__manifest.tsv")
fwrite(manifest, out_manifest, sep = "\t", quote = FALSE)
message("  Manifest saved: ", basename(out_manifest))

message("\n=== stgn3_intersection DONE  ", Sys.time(), " ===")
sink(type = "message"); sink()
