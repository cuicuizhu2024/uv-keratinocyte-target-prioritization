#!/usr/bin/env python3
"""Graphical abstract (TOC image) for the Molecular Diversity submission:
a horizontal pipeline UV response -> skin-function axes -> Camellia japonica
chemical diversity -> network-pharmacology screen -> AKR1B1/quercetin docking.
Embeds a REAL ECFP4 chemical-space mini-plot and the quercetin structure (RDKit).
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from rdkit import Chem, DataStructs
from rdkit.Chem import Draw, rdFingerprintGenerator

ROOT = Path("/home/rstudio/project")
SRC  = ROOT/"stgn2A_target_prediction/input/query_list__for_manual_submission.tsv"
OUT  = ROOT/"lifesci academic/projects/uv-skin-cosmetic-targets/manuscript/figures_composed"

# ---- chemical space (ECFP4 PCA) ----
rows=[r for r in csv.DictReader(open(SRC),delimiter="\t") if r.get("smiles_canonical")]
mols=[Chem.MolFromSmiles(r["smiles_canonical"]) for r in rows]
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
X=np.zeros((len(mols),2048))
for i,m in enumerate(mols):
    DataStructs.ConvertToNumpyArray(gen.GetFingerprint(m),X[i])
Xc=X-X.mean(0); U,S,_=np.linalg.svd(Xc,full_matrices=False); PC=U[:,:2]*S[:2]
names=[r["compound_name"] for r in rows]
def idx(n): return next((i for i,x in enumerate(names) if x.strip().lower()==n),None)
act={a:idx(a) for a in ("quercetin","kaempferol","ellagic acid")}
querc=mols[act["quercetin"]]

fig=plt.figure(figsize=(13.5,3.9),dpi=300)
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,13.5); ax.set_ylim(0,3.9); ax.axis("off")
ax.text(6.75,3.62,"Computational prioritization of skin-relevant targets in the ultraviolet keratinocyte response",
        ha="center",va="center",fontsize=12.5,fontweight="bold")

STAGES=[
 (1.3,"Ultraviolet\nkeratinocyte response","transcriptomic\nreanalysis","#2166ac"),
 (3.7,"Five skin-function\naxes","antioxidant · barrier ·\nanti-wrinkle · inflammation ·\npigmentation","#1a7a3a"),
 (6.5,"Camellia japonica\nchemical diversity","41 compounds · ECFP4\n21 scaffolds · Tanimoto 0.23","#8e44ad"),
 (9.3,"Network-pharmacology\nscreen","202 priority targets","#e67e22"),
 (11.9,"AKR1B1 + quercetin","docking &\nmolecular dynamics","#c0392b"),
]
boxw,boxh,cy=2.0,1.35,2.55
for x,title,sub,col in STAGES:
    ax.add_patch(FancyBboxPatch((x-boxw/2,cy-boxh/2),boxw,boxh,
        boxstyle="round,pad=0.05,rounding_size=0.12",linewidth=1.6,edgecolor=col,facecolor="white"))
    ax.text(x,cy+0.36,title,ha="center",va="center",fontsize=8.4,fontweight="bold",color=col)
    ax.text(x,cy-0.34,sub,ha="center",va="center",fontsize=6.6,color="0.25")
for i in range(len(STAGES)-1):
    x0=STAGES[i][0]+boxw/2; x1=STAGES[i+1][0]-boxw/2
    ax.add_patch(FancyArrowPatch((x0,cy),(x1,cy),arrowstyle="-|>",mutation_scale=16,lw=1.8,color="0.45"))

# inset 1: chemical space mini under stage 3
ia=fig.add_axes([0.40,0.06,0.13,0.34])
cl_dummy=PC[:,0]
ia.scatter(PC[:,0],PC[:,1],s=10,c="#b0a0d0",edgecolor="none",alpha=0.8)
for a,i in act.items():
    if i is not None:
        ia.scatter(PC[i,0],PC[i,1],s=42,facecolor="#8e44ad",edgecolor="black",linewidth=0.6,zorder=4)
ia.set_xticks([]); ia.set_yticks([]); ia.set_title("chemical space",fontsize=6,pad=1)
for sp in ia.spines.values(): sp.set_edgecolor("0.6")

# inset 2: quercetin structure under stage 5
qimg=Draw.MolToImage(querc,size=(300,220))
ib=fig.add_axes([0.83,0.05,0.14,0.36]); ib.imshow(qimg); ib.axis("off")
ib.set_title("quercetin",fontsize=6,pad=1)

fig.savefig(OUT/"Graphical_abstract.png",bbox_inches="tight")
fig.savefig(OUT/"Graphical_abstract.pdf",bbox_inches="tight")
print("WROTE Graphical_abstract.png + .pdf")
