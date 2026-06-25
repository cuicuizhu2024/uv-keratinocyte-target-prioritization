"""Build the final multi-panel publication figures (组图) for the merged
three-part manuscript, from real on-disk stage panels (figures-as-code).

Figure plan (2026-06-06 revision: knockout-free — every transcriptomics
panel is wild-type UV-vs-None only; KD samples/contrasts removed):
  Fig 1  WT overview            PCA (WT) | DEG counts (4 WT contrasts)
  Fig 2  WT volcano (2x2)       UVvNone 6h | UVvNone 24h | time-UV | time-None
  Fig 3  WT MA (2x2)            UVvNone 6h | UVvNone 24h | time-UV | time-None
  Fig 4  enrichment+regulatory  ORA 6h | ORA 24h | GSEA | convergence(WT)
                                | TF integration(WT) | WGCNA module-trait
  Fig 5  skin-relevant functional axes 5 axis log2FC bar charts
  Fig 6  skin-relevant mechanism      MMP family | p38-DUSP1 | melanin reception | p38 GSEA
  Fig 7  compound-target network bipartite | target degree | PPI sub | hub
  Fig 8  prioritization + skin   integrated score | ranking | skin heat | skin score
  Fig 9  docking / MD            RMSD | dH sensitivity | MM-PBSA decomp | COM traces

This module only LAYS OUT real panels; it never draws or alters data.
Writes new files into manuscript/figures_composed/. Run:
  PYTHONPATH="/home/rstudio/project/lifesci academic" \
    python3 -m writing_lab.paper_writer.build_figures
"""
from __future__ import annotations

from pathlib import Path

from writing_lab.paper_writer.figure_compose import compose_panels

B = Path("/home/rstudio/project")
LSA = B / "lifesci academic"
AX = LSA / "projects/uv-skin-cosmetic-targets/manuscript/figures"
WT = LSA / "projects/uv-skin-cosmetic-targets/manuscript/figures_panels_wt"
KIT = (LSA / "reference/md_to_docx_exemplar/drop_here/stg09_final_reporting"
       "/stg09_final_reporting/output/figures")
# docking/MD panels with their upstream "Figure A/B/C/D." title bands cropped off
DCK = LSA / "projects/uv-skin-cosmetic-targets/manuscript/figures_panels_docking_clean"
OUT = LSA / "projects/uv-skin-cosmetic-targets/manuscript/figures_composed"

# the four wild-type contrasts, in display order
WTC = ["UV_vs_None__WT_06h", "UV_vs_None__WT_24h",
       "24h_vs_06h__WT_UV", "24h_vs_06h__WT_None"]


def g(*parts):
    return B.joinpath(*parts)


# name -> (cols, [panel paths]) — all transcriptomics panels are WT-only
FIGS = {
    # merged overview (2026-06-18): PCA + DEG counts + the four volcano plots
    "Fig1_overview_wt": (2, [WT / "pca_wt.png", WT / "deg_counts_wt.png"]
                            + [WT / f"volcano__{c}.png" for c in WTC]),
    # Fig2 (PCA-axis characterization, promoted from old Supplementary Figure 5):
    # 4 panels from make_composite_figure.R (qc_pca/), composed here like every
    # other figure. A trajectory, B PC1 genes, C PC2 genes, D enrichment.
    "Fig2_pca_axes": (2, [WT / "pca_traj.png", WT / "pca_pc1_genes.png",
                          WT / "pca_pc2_genes.png", WT / "pca_enrich.png"]),
    # enrichment (3) + WT regulatory (2) + WGCNA (1) = 6 panels
    "Fig3_enrichment_regulatory": (2, [
        WT / "ora_wt_06h.png",   # clean re-plot (was stg08A dotplot: grey small fonts + stg title)
        WT / "ora_wt_24h.png",   # clean re-plot
        WT / "gsea_wt.png",      # clean re-plot, 6 h + 24 h (was stg08B 4-collection grid)
        WT / "convergence_wt.png",
        WT / "tf_integration_wt.png",
        WT / "wgcna_module_trait_wt.png"]),  # clean re-plot (was stg11B2 heatmap w/ stg title)
    # temporal dynamics: LFC scatter + GO-BP enrichment + upstream TF regulators
    # 2x2 grid (A scatter, B GO, C TF, 4th cell empty) so the figure fits a page
    "Fig4_temporal_dynamics": (2, [
        WT / "temporal_lfc_scatter.png", WT / "temporal_enrichment.png",
        WT / "temporal_regulators.png", WT / "temporal_class_heatmap.png"]),
    # 5 axis log2FC bar charts + their temporal-class composition (fills the 6th cell)
    "Fig5_cosmetic_axes": (2, [
        AX / "antioxidant.png", AX / "skin_barrier.png", AX / "anti_wrinkle_mmp.png",
        AX / "inflammation.png", AX / "pigmentation.png",
        WT / "axis_temporal_composition.png"]),
    # stg11E UV-skin-biology mechanism panels (all wild-type), 2x2
    "Fig6_cosmetic_mechanism": (2, [
        g("stg11E_uv_skin_biology/output/figures/stg11E__mmp_family__barplot__wt.png"),
        g("stg11E_uv_skin_biology/output/figures/stg11E__p38_feedback__lollipop__wt.png"),
        g("stg11E_uv_skin_biology/output/figures/stg11E__melanin_reception__scatter__wt.png"),
        g("stg11E_uv_skin_biology/output/figures/stg11E__p38_feedback__gsea_barplot__wt.png")]),
    # cell-cell communication (promoted from supplementary 2026-06-06): keratinocyte
    # -> melanocyte / dermal fibroblast / Langerhans / vascular endothelial (CellChat, WT 6h)
    # clean re-plot (replot_fig7_cellchat.py) from stg11D lr_pairs tables; the raw
    # stage dotplots carried "Sender -> Receiver" titles implying measured comms.
    "Fig7_cellchat_wt": (2, [
        WT / "cellchat_melanocyte_en.png",
        WT / "cellchat_dermal_fibroblast_en.png",
        WT / "cellchat_langerhans_cell_en.png",
        WT / "cellchat_vascular_endothelial_en.png"]),
    # network-pharm block: screen -> score -> deep-dive
    # all panels re-plotted in English (stgn_relabel_net A/C, stgn_relabel_more B/D);
    # upstream stage figures carry Chinese titles
    "Fig8_compound_target_network": (2, [
        WT / "stgn5A_bipartite_en.png",
        WT / "stgn5A_target_degree_en.png",
        WT / "stgn5B_ppi_subnetwork_en.png",
        WT / "stgn5B_hub_en.png"]),
    # stgn5C panels re-plotted in English (writing_lab.paper_writer.stgn5c_relabel);
    # upstream stage figures carry Chinese titles + an "Efficacy score" axis label
    "Fig9_prioritization_skin": (2, [
        WT / "stgn5C_integrated_score_en.png",
        WT / "stgn5C_compound_priority_en.png",
        WT / "skin_heatmap_wt.png",           # clean re-plot (was stgn5D, stg title)
        WT / "compound_skin_score_wt.png"]),  # clean re-plot (was stgn5D, stg title)
    # quercetin (CJ_F_066) deep-dive: targets vs UV genes + targets' temporal class
    # A re-plotted in English (stgn_relabel_net), C/D (stgn_relabel_more);
    # B (stgn3 heatmap) was already English
    "Fig10_bridge_quercetin": (2, [
        WT / "stgn4C_compound_profile_en.png",
        WT / "target_compound_heatmap_wt.png",  # clean re-plot (was stgn3, stg title)
        WT / "stgn4D_ora_dotplot_en.png",
        WT / "stgn4D_lfc_barplot_en.png",
        WT / "target_temporal_composition.png"]),
    "Fig11_docking_md": (2, [
        DCK / "F1_ligand_rmsd_6panel.png", DCK / "F2_dH_epsin_sensitivity.png",
        DCK / "F3_pb_decomposition.png", DCK / "F4_ea_com_traces.png"]),  # upstream title bands cropped
    # --- Supplementary figures (MA and PPI demoted here 2026-06-06) ---
    "FigS1_ma_wt": (2, [WT / f"ma__{c}.png" for c in WTC]),
    "FigS2_ppi_modules": (2, [
        WT / "hub_barplot_wt.png",   # clean re-plot (was stg11A, stg title)
        g("stg11C_ppi_ora_6h/output/figures/stg11C__ppi_degree_lfc_plot__wt_06h__pub.png"),
        WT / "module_ora_dotplot_wt.png",   # clean re-plot (was stg11B2, stg title)
        g("stg11B_wgcna/output/figures/stg11B2__ppi_leiden_module_overlap__wt__pub.png")]),
    # (cellchat promoted to main Fig7 2026-06-06; spia/tf and mfuzz renumbered)
    # SPIA + TF activity + PROGENy pathway-footprint activity (WT-only re-derived)
    "FigS3_spia_tf_wt": (2, [
        WT / "spia_wt_06h.png",        # clean re-plot (was stg08E, stg title)
        WT / "spia_wt_24h.png",        # clean re-plot (was stg08E, stg title)
        WT / "tf_barplot_wt_24h.png",  # clean re-plot (was stg10B, stg title)
        WT / "progeny_wt.png"]),
    # stg08G quercetin@AKR1B1 N=3 replicate-MD reproducibility (added 2026-06-23)
    "FigS5_md_replicates": (1, [
        WT / "md_rep_pocket.png",      # pocket-distance overlay (rep1 escape vs rep2/3 bound)
        WT / "md_rep_dH.png"]),        # MM-PBSA dH per replicate, N=2/N=3 SD bands
}


def build() -> list:
    rows = []
    for name, (cols, panels) in FIGS.items():
        have = [p for p in panels if p.exists()]
        miss = [p.name for p in panels if not p.exists()]
        if not have:
            rows.append(f"{name}: ALL PANELS MISSING -> skipped")
            continue
        # Fig10 has an odd 5th panel (E); masonry packing puts E flush under C
        # instead of leaving a tall whitespace gap below the short C panel.
        out = compose_panels(have, OUT / f"{name}.png", cols=cols,
                             masonry=(name == "Fig10_bridge_quercetin"))
        kb = out.stat().st_size // 1024
        rows.append(f"{name}: {len(have)} panels -> {out.name} ({kb} KB)"
                    + (f"  [MISSING {miss}]" if miss else ""))
    return rows


if __name__ == "__main__":
    for r in build():
        print(r)
