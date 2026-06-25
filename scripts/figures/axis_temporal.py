"""Skin-relevant functional axis x temporal-class composition: stacked bars showing,
for each axis, how many of its genes fall in each temporal UV-response class.
Ties the skin-relevant functional axes (Figure 4) to the temporal dynamics (Figure 3). Reads
the curated axis gene lists + the temporal class table; colours match Fig 4A.
"""
from __future__ import annotations

import csv
import gzip
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path("/home/rstudio/project")
PROJ = BASE / "lifesci academic/projects/uv-skin-cosmetic-targets"
AXDIR = PROJ / "cosmetic_axes"
SYMMAP = BASE / "stg00_ingest_pinning/output/store/ref/id_maps/ensembl_to_symbol__3.18.0.tsv.gz"
CLASSES = PROJ / "manuscript/figures_panels_wt/_temporal_classes.tsv"
OUT = PROJ / "manuscript/figures_panels_wt/axis_temporal_composition.png"

# temporal class -> colour (matches temporal_plot.py / Fig 4A) + label
# nonDE ("not UV-responsive") is intentionally excluded from the plotted stack so
# panel F shows only the UV-responsive axis genes, matching panels A-E and the
# caption ("the significantly ultraviolet-responsive genes assigned to one axis").
ORDER = ["acute_6h", "up_then_down", "down_then_up",
         "persistent_up", "persistent_down", "delayed_24h"]
# "nonDE" stays in COL/LAB only as the counting bucket for axis genes that are not
# UV-responsive (see the cls.get(e, "nonDE") fallback below); it is intentionally
# absent from ORDER, so it is never drawn or shown in the legend.
COL = {"acute_6h": "#e67e22", "up_then_down": "#1a7a3a", "down_then_up": "#117a8b",
       "persistent_up": "#c0392b", "persistent_down": "#2c6fbf",
       "delayed_24h": "#8e44ad", "nonDE": "#cccccc"}
LAB = {"acute_6h": "acute (6h-only)", "up_then_down": "6h up → 24h down",
       "down_then_up": "6h down → 24h up", "persistent_up": "persistent up",
       "persistent_down": "persistent down", "delayed_24h": "delayed (24h-only)",
       "nonDE": "not UV-responsive"}
AXLAB = {"antioxidant": "antioxidant", "skin_barrier": "skin barrier",
         "anti_wrinkle_mmp": "anti-wrinkle/ECM", "inflammation": "inflammation",
         "pigmentation": "pigmentation"}
AXORDER = ["antioxidant", "skin_barrier", "anti_wrinkle_mmp", "inflammation", "pigmentation"]


def load_sym2ensg():
    m = {}
    with gzip.open(SYMMAP, "rt") as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        for r in rd:
            if len(r) > 1 and r[1]:
                m.setdefault(r[1], r[0].split(".")[0])
    return m


def main():
    s2e = load_sym2ensg()
    cls = {}
    with open(CLASSES) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cls[r["ensg"]] = r["class"]
    axis_counts = {}
    for ax in AXORDER:
        genes = set()
        with open(AXDIR / f"{ax}.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                g = (r.get("gene_symbol") or r.get("gene") or "").strip()
                if g:
                    genes.add(g)
        cnt = Counter()
        for g in genes:
            e = s2e.get(g)
            cnt[cls.get(e, "nonDE") if e else "nonDE"] += 1
        axis_counts[ax] = cnt

    fig, ax = plt.subplots(figsize=(5.0, 4.0), dpi=300)
    x = range(len(AXORDER))
    bottom = [0] * len(AXORDER)
    for cl in ORDER:
        vals = [axis_counts[a].get(cl, 0) for a in AXORDER]
        ax.bar(x, vals, bottom=bottom, color=COL[cl], label=LAB[cl],
               edgecolor="white", linewidth=0.3)
        bottom = [b + v for b, v in zip(bottom, vals)]
    ax.set_xticks(list(x))
    ax.set_xticklabels([AXLAB[a] for a in AXORDER], rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Number of ultraviolet-responsive axis genes", fontsize=9)
    ax.set_title("Temporal class composition of each functional axis", fontsize=9)
    ax.legend(fontsize=6, loc="upper left", bbox_to_anchor=(1.01, 1.0), framealpha=0.9)
    ax.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(OUT)
    plt.close(fig)
    print("->", OUT)
    for a in AXORDER:
        print(f"  {a:18}", dict(axis_counts[a]))


if __name__ == "__main__":
    main()
