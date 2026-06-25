#!/usr/bin/env python3
"""Chemical-diversity characterization of the Camellia japonica compound library
(the 41 structurally resolved, MW<=1000 Da compounds) for the Molecular Diversity
submission. Real RDKit analysis on the curated SMILES; invents no structures.

Outputs (chem_diversity/):
  chem_descriptors.tsv     per-compound physicochemical descriptors + cluster + scaffold
  Fig_chem_diversity.png   4-panel: A property space, B ECFP4 PCA chemical space,
                           C Tanimoto similarity heatmap, D representative structures
"""
import csv, io
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Draw, QED, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.ML.Cluster import Butina

ROOT = Path("/home/rstudio/project")
SRC  = ROOT/"stgn2A_target_prediction/input/query_list__for_manual_submission.tsv"
OUT  = ROOT/"lifesci academic/projects/uv-skin-cosmetic-targets/chem_diversity"
OUT.mkdir(parents=True, exist_ok=True)
ACTIVES = {"Quercetin", "Kaempferol", "Ellagic acid"}   # exact names to highlight

# ---- load + parse ----
rows = []
for r in csv.DictReader(open(SRC), delimiter="\t"):
    smi = r.get("smiles_canonical") or ""
    m = Chem.MolFromSmiles(smi)
    if m is None:
        continue
    rows.append({"name": r["compound_name"], "cid": r.get("pubchem_cid", ""),
                 "smiles": smi, "mol": m})
print(f"parsed {len(rows)} compounds")

# ---- descriptors ----
for d in rows:
    m = d["mol"]
    d["MW"]   = Descriptors.MolWt(m)
    d["clogP"]= Crippen.MolLogP(m)
    d["TPSA"] = rdMolDescriptors.CalcTPSA(m)
    d["HBD"]  = rdMolDescriptors.CalcNumHBD(m)
    d["HBA"]  = rdMolDescriptors.CalcNumHBA(m)
    d["RotB"] = rdMolDescriptors.CalcNumRotatableBonds(m)
    d["ArRings"] = rdMolDescriptors.CalcNumAromaticRings(m)
    d["FracCsp3"] = rdMolDescriptors.CalcFractionCSP3(m)
    d["QED"]  = QED.qed(m)
    viol = sum([d["MW"]>500, d["clogP"]>5, d["HBD"]>5, d["HBA"]>10])
    d["Ro5_violations"] = viol
    scaff = MurckoScaffold.GetScaffoldForMol(m)
    d["scaffold"] = Chem.MolToSmiles(scaff) if scaff.GetNumAtoms() else ""

# ---- ECFP4 (Morgan r=2, 2048 bit) fingerprints ----
mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps = [mfpgen.GetFingerprint(d["mol"]) for d in rows]
n = len(fps)

# pairwise Tanimoto similarity matrix
S = np.ones((n, n))
for i in range(n):
    sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
    S[i, :] = sims
iu = np.triu_indices(n, 1)
mean_tan = float(S[iu].mean())

# ---- Butina clustering (distance = 1 - Tanimoto) ----
dists = []
for i in range(1, n):
    dists.extend([1.0 - S[i, j] for j in range(i)])
CUT = 0.65   # distance cutoff (Tanimoto similarity >= 0.35 to co-cluster)
clusters = Butina.ClusterData(dists, n, CUT, isDistData=True)
clusters = sorted(clusters, key=len, reverse=True)
cl_of = {}
for ci, members in enumerate(clusters):
    for idx in members:
        cl_of[idx] = ci
for i, d in enumerate(rows):
    d["cluster"] = cl_of[i]

n_scaffolds = len({d["scaffold"] for d in rows if d["scaffold"]})
print(f"clusters (cutoff {CUT}): {len(clusters)} | sizes {[len(c) for c in clusters]}")
print(f"unique Bemis-Murcko scaffolds: {n_scaffolds}")
print(f"mean pairwise Tanimoto: {mean_tan:.3f}")
print(f"Ro5-compliant (<=1 violation): {sum(1 for d in rows if d['Ro5_violations']<=1)}/{n}")

# ---- PCA of the fingerprint bit-matrix (2D chemical space) ----
X = np.zeros((n, 2048), dtype=float)
for i, fp in enumerate(fps):
    DataStructs.ConvertToNumpyArray(fp, X[i])
Xc = X - X.mean(0)
U, Sv, Vt = np.linalg.svd(Xc, full_matrices=False)
PC = U[:, :2] * Sv[:2]
ve = (Sv**2 / (Sv**2).sum())[:2] * 100

# ---- write descriptor table ----
cols = ["name","cid","cluster","MW","clogP","TPSA","HBD","HBA","RotB","ArRings",
        "FracCsp3","QED","Ro5_violations","scaffold","smiles"]
with open(OUT/"chem_descriptors.tsv","w",newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(cols)
    for d in rows:
        w.writerow([d["name"],d["cid"],d["cluster"],f"{d['MW']:.2f}",f"{d['clogP']:.2f}",
                    f"{d['TPSA']:.1f}",d["HBD"],d["HBA"],d["RotB"],d["ArRings"],
                    f"{d['FracCsp3']:.3f}",f"{d['QED']:.3f}",d["Ro5_violations"],d["scaffold"],d["smiles"]])
print("wrote chem_descriptors.tsv")

# ---- figure ----
def is_active(nm): return any(a.lower() in nm.lower() and len(nm)<=len(a)+4 for a in ACTIVES)
act_idx = {a: next((i for i,d in enumerate(rows) if d["name"].strip().lower()==a.lower()), None) for a in ACTIVES}

fig = plt.figure(figsize=(13, 11), dpi=300)
gs = GridSpec(2, 2, figure=fig, hspace=0.28, wspace=0.22)
PALETTE = plt.cm.tab10(np.linspace(0,1,10))
ccol = [PALETTE[rows[i]["cluster"] % 10] for i in range(n)]

# A: property space (clogP vs MW), size~TPSA, colour by Ro5 violations
axA = fig.add_subplot(gs[0,0])
viols = np.array([d["Ro5_violations"] for d in rows])
sc = axA.scatter([d["clogP"] for d in rows],[d["MW"] for d in rows],
                 s=[20+d["TPSA"]*0.7 for d in rows], c=viols, cmap="YlOrRd",
                 vmin=0, vmax=3, edgecolor="black", linewidth=0.4, alpha=0.85)
axA.axhline(500, ls="--", c="grey", lw=0.8); axA.axvline(5, ls="--", c="grey", lw=0.8)
OFFA={"Quercetin":(10,14),"Kaempferol":(14,-18),"Ellagic acid":(-52,10)}
for a,i in act_idx.items():
    if i is not None:
        axA.annotate(a.split()[0], (rows[i]["clogP"], rows[i]["MW"]), fontsize=8,
                     fontweight="bold", xytext=OFFA.get(a,(4,3)), textcoords="offset points",
                     arrowprops=dict(arrowstyle="-", lw=0.5, color="0.45"))
axA.set_xlabel("clogP"); axA.set_ylabel("Molecular weight (Da)")
axA.set_title("A  Physicochemical property space", fontweight="bold", loc="left", fontsize=11)
cb=fig.colorbar(sc, ax=axA, fraction=0.045, pad=0.03); cb.set_label("Lipinski violations", fontsize=8)
axA.text(0.02,0.02,f"size ∝ TPSA; dashed = Ro5 limits\n{sum(viols<=1)}/{n} Ro5-compliant",
         transform=axA.transAxes, fontsize=7, va="bottom")

# B: ECFP4 PCA chemical space
axB = fig.add_subplot(gs[0,1])
axB.scatter(PC[:,0], PC[:,1], s=70, c=ccol, edgecolor="black", linewidth=0.4, alpha=0.9)
for a,i in act_idx.items():
    if i is not None:
        axB.scatter(PC[i,0],PC[i,1], s=170, facecolor="none", edgecolor="black", linewidth=1.6, zorder=4)
        OFFB={"Quercetin":(8,-12),"Kaempferol":(8,8),"Ellagic acid":(-46,8)}
        axB.annotate(a.split()[0], (PC[i,0],PC[i,1]), fontsize=8, fontweight="bold",
                     xytext=OFFB.get(a,(5,4)), textcoords="offset points",
                     arrowprops=dict(arrowstyle="-", lw=0.5, color="0.45"))
axB.set_xlabel(f"PC1 ({ve[0]:.0f}%)"); axB.set_ylabel(f"PC2 ({ve[1]:.0f}%)")
axB.set_title("B  Chemical space (ECFP4 fingerprint PCA)", fontweight="bold", loc="left", fontsize=11)
axB.text(0.98,0.98,f"{len(clusters)} Butina clusters\nmean Tanimoto {mean_tan:.2f}",
         transform=axB.transAxes, fontsize=8, va="top", ha="right")

# C: Tanimoto similarity heatmap, ordered by cluster
axC = fig.add_subplot(gs[1,0])
order = sorted(range(n), key=lambda i: (rows[i]["cluster"], -rows[i]["MW"]))
Sord = S[np.ix_(order, order)]
im = axC.imshow(Sord, cmap="viridis", vmin=0, vmax=1, aspect="auto")
axC.set_xticks([]); axC.set_yticks([])
axC.set_title("C  Pairwise Tanimoto similarity (ECFP4), clustered", fontweight="bold", loc="left", fontsize=11)
# cluster boundary lines
b=0
for ci,members in enumerate(clusters):
    b+=len(members)
    if b<n: axC.axhline(b-0.5,c="white",lw=0.6); axC.axvline(b-0.5,c="white",lw=0.6)
cb2=fig.colorbar(im, ax=axC, fraction=0.045, pad=0.03); cb2.set_label("Tanimoto", fontsize=8)

# D: representative structures (cluster reps + 3 actives)
reps_idx = []
for members in clusters[:3]:
    reps_idx.append(max(members, key=lambda i: rows[i]["MW"]))  # one rep per top cluster
for a,i in act_idx.items():
    if i is not None and i not in reps_idx: reps_idx.append(i)
reps_idx = list(dict.fromkeys(reps_idx))[:6]
mols=[rows[i]["mol"] for i in reps_idx]
legs=[f"{rows[i]['name'][:20]} (cl{rows[i]['cluster']})" for i in reps_idx]
grid=Draw.MolsToGridImage(mols, molsPerRow=3, subImgSize=(420,330), legends=legs)
axD=fig.add_subplot(gs[1,1]); axD.imshow(grid); axD.axis("off")
axD.set_title("D  Representative structures & scaffolds", fontweight="bold", loc="left", fontsize=11)

fig.savefig(OUT/"Fig_chem_diversity.png", bbox_inches="tight")
print("wrote Fig_chem_diversity.png", )
