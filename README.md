# Reproducibility package — UV keratinocyte skin-relevant target prioritization

Analysis and figure-regeneration code, and the key data tables, supporting the
manuscript *"Computational prioritization of candidate skin-relevant targets in
the ultraviolet keratinocyte response: an integrated transcriptomic,
network-pharmacology and molecular-dynamics study"*. The discovery transcriptomic
data are public (SRA SRP501417 / BioProject PRJNA1099598; GEO samples listed in
the Methods); the independent-validation data are public (GEO GSE320415,
GSE289113). This package contains the derived tables and the code that produced
the manuscript-level results and figures — not the raw sequencing data and not
the manuscript-assembly framework.

## Layout

```
scripts/
  analysis/
    stgn3_intersection_and_composite_score.R   compound–target intersection, priority targets, composite score
    stgn5C_integrated_and_efficacy_score.R     0–100 integrated target score and compound priority score
    stgn5D_skin_context_score.R                skin-context score
    run_robustness.py                          scoring weight-sensitivity, permutation, degree-bias (Fig S6)
    run_validation.py                          independent-dataset marker-direction validation (Fig S7)
    run_interaction.R                          time×UV interaction LRT (DESeq2) + per-temporal-class fractions
  figures/
    build_figures.py, figure_compose.py        compose multi-panel main/supplementary figures
    run_chem_diversity.py                      chemical-diversity analysis: ECFP4, Tanimoto, Butina, Murcko, PCA (Figure 5 + Table S4)
    run_graphical_abstract.py                  graphical-abstract pipeline schematic
    axis_temporal.py                           skin-function-axis × temporal-class composition (Figure 4F)
    temporal_mfuzz.R                           fuzzy c-means temporal clustering (Fig S4)
    replot_fig3_abc.R, replot_misc_panels.R    panel re-plots
data/
  compound_target_scoring/                     core_targets_final, compound_efficacy_summary,
                                               priority_targets_ranked, compound_target_edges
  chem_diversity/                              chem_descriptors.tsv (Supplementary Table 4), compound_input_smiles.tsv
  SI_Table_S1_gene_axis_assignments.tsv        gene→axis assignments with evidence and PMIDs (Supplementary Table 1)
  SI_Table_S2_wgcna_module_enrichment.tsv      per-module GO:BP over-representation (Supplementary Table 2)
  SI_Table_S3_hallmark_gsea.tsv                Hallmark GSEA, WT UV-vs-None 6 h / 24 h (Supplementary Table 3)
  discovery_deg/                               DESeq2 UV-vs-None results, WT 6 h and 24 h
  validation/                                  validation_results.{tsv,json}, Fig_validation.png
  robustness/                                  robustness_results.json, rank_stability.tsv, Fig_robustness.png
  interaction/                                 class_interaction_summary.tsv, interaction_LRT.tsv, summary
  docking_md_config/                           AutoDock Vina conf and GROMACS .mdp (parameter-faithful), replicate seeds
env/
  sessionInfo.txt                              R / package / Python versions used
```

## Reproducing the key results

The manuscript-level analyses are in `scripts/`. They were written against the
upstream pipeline's absolute paths, so for a standalone run, first adjust the
input paths at the top of each script to point at this package's `data/`
directory. The comparison script additionally needs the two public GEO FPKM
tables (download URLs are in its header) with `VALIDATION_DATA_DIR` pointing at
them:

```bash
# 1. download the two GEO FPKM files (URLs in run_validation.py header), then:
VALIDATION_DATA_DIR=/path/to/geo_fpkm  python3 scripts/analysis/run_validation.py
python3 scripts/analysis/run_robustness.py     # edit the input-table paths at the top first
Rscript  scripts/analysis/run_interaction.R    # requires the upstream DESeq2 dds object
```

The pre-computed outputs of all three analyses are already included under `data/`
(`validation/`, `robustness/`, `interaction/`), so the results can be inspected
without re-running. The scoring scripts (`stgn3_*`, `stgn5C_*`, `stgn5D_*`)
likewise consume upstream pipeline outputs and are provided for transparency.

## Chemical-diversity analysis

`scripts/figures/run_chem_diversity.py` characterizes the 41 structurally resolved
*Camellia japonica* compounds (`data/chem_diversity/compound_input_smiles.tsv`)
with RDKit 2026.03.1: physicochemical descriptors and Lipinski compliance, ECFP4
(Morgan radius 2, 2048-bit) fingerprints, pairwise Tanimoto similarity, Butina
clustering (1 − Tanimoto distance, cutoff 0.65), Bemis-Murcko scaffolds and a
fingerprint-bit-matrix PCA. It writes `data/chem_diversity/chem_descriptors.tsv`
(Supplementary Table 4) and composes Figure 5.

## Environment

See `env/sessionInfo.txt`. Transcriptomic analyses were run in R 4.3.3
(Bioconductor 3.18) and Python 3.10; chemoinformatics used RDKit 2026.03.1
(ligand 3D preparation for docking used RDKit 2024.03.6). Docking/MD used
AutoDock Vina 1.2.5, GROMACS 2024.3 and gmx_MMPBSA 1.6.4 (configuration in
`data/docking_md_config/`).

## Citation / license

Please cite the manuscript. Released under the MIT License (see `LICENSE`) for academic reproducibility; configuration
files under `data/docking_md_config/` are parameter-faithful reconstructions of
the upstream run (see the Supplementary Information for provenance).
