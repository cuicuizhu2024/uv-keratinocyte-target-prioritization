#!/usr/bin/env python3
"""Composite-score robustness & randomization for the network-pharmacology
prioritization (manuscript §3 robustness). Re-uses the EXISTING, documented
score components (stgn5C / stgn3 outputs); invents no new numbers.

Outputs (this dir):
  robustness_results.json   machine-readable summary
  rank_stability.tsv        per-compound efficacy rank-stability under weight perturbation
  Fig_robustness.png        3-panel figure (weight sensitivity, degree bias, permutation null)

Methods:
  A. Weight sensitivity  — perturb each documented weight by Uniform(0.5,1.5),
     renormalize to sum 1, re-rank; N draws, fixed seed. Frequency AKR1B1 /
     quercetin stay rank-1 / top-5 / top-10. Plus equal-weight & leave-one-out.
  B. Degree bias         — Spearman(score, network degree); quercetin edge-share.
  C. Target-convergence permutation — compound-degree-preserving random target
     draws from the observed target universe; empirical p for AKR1B1's observed
     10-compound convergence. Limitation: conditions on the observed target set.
"""
import csv, json, statistics
from pathlib import Path
import numpy as np

ROOT = Path("/home/rstudio/project")
PROJ = ROOT / "lifesci academic/projects/uv-skin-cosmetic-targets"
OUT  = PROJ / "robustness"
CORE = ROOT / "stgn5C_integrated_network/output/tables/stgn5C__core_targets__final.tsv"
COMP = ROOT / "stgn5C_integrated_network/output/tables/stgn5C__compound_efficacy_summary.tsv"
EDGE = ROOT / "stgn3_intersection/output/tables/stgn3__intersection__per_compound.tsv"

N = 20000
TARGET_W = {"score_composite":0.35,"score_ppi_degree":0.25,"score_n_compounds":0.20,
            "score_layer2":0.15,"score_betweenness":0.05}
COMP_RAW = ["n_layer2_targets","mean_integrated_score","n_communities_covered"]
COMP_W   = [0.40,0.40,0.20]
QUERCETIN = "CJ_F_066"

def rd(p):
    return list(csv.DictReader(open(p,encoding="utf-8"),delimiter="\t"))

def norm01(xs):
    lo,hi = min(xs),max(xs)
    return [0.0]*len(xs) if hi==lo else [(x-lo)/(hi-lo) for x in xs]

def spearman(a,b):
    ra,rb = _rank(a),_rank(b)
    n=len(a); ma=sum(ra)/n; mb=sum(rb)/n
    cov=sum((ra[i]-ma)*(rb[i]-mb) for i in range(n))
    va=sum((x-ma)**2 for x in ra)**0.5; vb=sum((x-mb)**2 for x in rb)**0.5
    return cov/(va*vb) if va and vb else float("nan")
def _rank(xs):
    order=sorted(range(len(xs)),key=lambda i:xs[i])
    r=[0]*len(xs); i=0
    while i<len(xs):
        j=i
        while j+1<len(xs) and xs[order[j+1]]==xs[order[i]]: j+=1
        avg=(i+j)/2+1
        for k in range(i,j+1): r[order[k]]=avg
        i=j+1
    return r

# ---------- load ----------
core = rd(CORE)
comp = rd(COMP)
edges = rd(EDGE)
res = {"n_targets":len(core),"n_compounds":len(comp),"n_edges":len(edges),"N_draws":N}

# ---------- A. target weight sensitivity ----------
tcomp = {k:np.array([float(r[k]) for r in core]) for k in TARGET_W}
tsym  = [r["symbol"] for r in core]
akr_i = tsym.index("AKR1B1")
rng = np.random.default_rng(0)
keys = list(TARGET_W)
base = np.array([TARGET_W[k] for k in keys])
comp_mat = np.vstack([tcomp[k] for k in keys])  # 5 x n
def topk_freq(idx, weight_draws):
    r1=t5=t10=0
    for w in weight_draws:
        s = w @ comp_mat
        order = np.argsort(-s)
        pos = int(np.where(order==idx)[0][0])
        if pos==0: r1+=1
        if pos<5: t5+=1
        if pos<10: t10+=1
    n=len(weight_draws)
    return {"rank1":r1/n,"top5":t5/n,"top10":t10/n}
draws = []
for _ in range(N):
    w = base * rng.uniform(0.5,1.5,size=len(base)); w/=w.sum(); draws.append(w)
draws=np.array(draws)
res["A_target_weight_sensitivity"] = {
    "perturbation":"each weight x Uniform(0.5,1.5), renormalized; N=%d seed=0"%N,
    "AKR1B1": topk_freq(akr_i, draws),
    "AKR1B1_equal_weights_rank": int(np.where(np.argsort(-(np.ones(5)/5 @ comp_mat))==akr_i)[0][0])+1,
}
# leave-one-component-out (renormalize remaining base weights)
loo={}
for drop in keys:
    w=base.copy(); w[keys.index(drop)]=0; w=w/w.sum()
    order=np.argsort(-(w @ comp_mat)); loo[drop]=int(np.where(order==akr_i)[0][0])+1
res["A_target_weight_sensitivity"]["AKR1B1_leave_one_out_rank"]=loo

# ---------- B (compound side) weight sensitivity ----------
craw = {k:[float(r[k]) for r in comp] for k in COMP_RAW}
cnorm = {k:norm01(craw[k]) for k in COMP_RAW}
csym = [r["compound_id"] for r in comp]
q_i = csym.index(QUERCETIN)
cmat = np.vstack([np.array(cnorm[k]) for k in COMP_RAW])  # 3 x 20
cbase = np.array(COMP_W)
cdraws=[]
for _ in range(N):
    w=cbase*rng.uniform(0.5,1.5,size=3); w/=w.sum(); cdraws.append(w)
cdraws=np.array(cdraws)
def cfreq(idx,dr):
    r1=t5=t10=0
    for w in dr:
        order=np.argsort(-(w@cmat)); pos=int(np.where(order==idx)[0][0])
        r1+= pos==0; t5+= pos<5; t10+= pos<10
    n=len(dr); return {"rank1":r1/n,"top5":t5/n,"top10":t10/n}
res["A_compound_weight_sensitivity"]={
    "perturbation":"each weight x Uniform(0.5,1.5), renormalized; N=%d"%N,
    "quercetin_CJ_F_066":cfreq(q_i,cdraws),
}
# per-compound mean rank over draws (rank-stability table)
ranks=np.zeros(len(comp))
for w in cdraws:
    order=np.argsort(-(w@cmat))
    for pos,ci in enumerate(order): ranks[ci]+=pos+1
mean_rank=ranks/N
with open(OUT/"rank_stability.tsv","w") as fh:
    fh.write("compound_id\tbase_efficacy_rank\tmean_perturbed_rank\tn_intersection\tefficacy_score\n")
    for r in sorted(comp,key=lambda z:int(z["compound_rank"])):
        ci=csym.index(r["compound_id"])
        fh.write(f"{r['compound_id']}\t{r['compound_rank']}\t{mean_rank[ci]:.2f}\t{r['n_intersection']}\t{r['efficacy_score']}\n")

# ---------- B. degree bias ----------
eff=[float(r["efficacy_score"]) for r in comp]
deg=[float(r["n_intersection"]) for r in comp]
tg_int=[float(r["integrated_score"]) for r in core]
tg_deg=[float(r["ppi_degree"]) for r in core]
tg_nc =[float(r["n_compounds_hitting"]) for r in core]
from collections import Counter
ec=Counter(e["compound_id"] for e in edges)
res["B_degree_bias"]={
    "compound_efficacy_vs_n_intersection_spearman":round(spearman(eff,deg),3),
    "quercetin_edge_share":f"{ec[QUERCETIN]}/{len(edges)} = {ec[QUERCETIN]/len(edges):.1%}",
    "target_integrated_vs_ppi_degree_spearman":round(spearman(tg_int,tg_deg),3),
    "target_integrated_vs_n_compounds_spearman":round(spearman(tg_int,tg_nc),3),
}

# ---------- C. target-convergence permutation ----------
# compound -> number of intersection targets (degree); universe = observed targets
comp_deg = dict(ec)
universe = sorted(set(e["symbol"] for e in edges))
U=len(universe); akr="AKR1B1"
obs_akr = comp_deg_hits = sum(1 for e in edges if e["symbol"]==akr)  # =10
rng2=np.random.default_rng(1)
uni_idx=np.arange(U); akr_u=universe.index(akr)
ge=0; null_max=[]
for _ in range(N):
    hits=np.zeros(U,dtype=int)
    for cid,d in comp_deg.items():
        pick=rng2.choice(U,size=int(d),replace=False)
        hits[pick]+=1
    if hits[akr_u]>=obs_akr: ge+=1
    null_max.append(int(hits.max()))
res["C_convergence_permutation"]={
    "method":"compound-degree-preserving random target draws from the %d observed targets; N=%d seed=1"%(U,N),
    "limitation":"conditions on the observed target set; preserves compound degree, not target degree",
    "AKR1B1_observed_compound_hits":obs_akr,
    "AKR1B1_empirical_p":(ge+1)/(N+1),
    "null_max_convergence_mean":round(float(np.mean(null_max)),2),
    "null_max_convergence_p95":int(np.percentile(null_max,95)),
}

json.dump(res, open(OUT/"robustness_results.json","w"), indent=2)

# ---------- figure ----------
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,3,figsize=(15,4.4),dpi=150)
# panel A: rank-stability bars
A=res["A_target_weight_sensitivity"]["AKR1B1"]; Aq=res["A_compound_weight_sensitivity"]["quercetin_CJ_F_066"]
x=np.arange(3); labs=["rank 1","top 5","top 10"]
ax[0].bar(x-0.2,[A["rank1"],A["top5"],A["top10"]],0.4,label="AKR1B1 (target)",color="#2980b9")
ax[0].bar(x+0.2,[Aq["rank1"],Aq["top5"],Aq["top10"]],0.4,label="quercetin (compound)",color="#27ae60")
ax[0].set_xticks(x); ax[0].set_xticklabels(labs); ax[0].set_ylim(0,1.05)
ax[0].set_ylabel("fraction of perturbed weightings"); ax[0].set_title("A  Weight-sensitivity rank stability\n(+/-50%% per-weight, N=%d)"%N)
ax[0].legend(fontsize=9); ax[0].grid(axis="y",alpha=0.3)
# panel B: degree bias scatter (compound)
ax[1].scatter(deg,eff,c="#8e44ad",s=40,zorder=3)
qi=csym.index(QUERCETIN); ax[1].scatter([deg[qi]],[eff[qi]],c="#e74c3c",s=90,zorder=4,label="quercetin")
ax[1].annotate("quercetin",(deg[qi],eff[qi]),xytext=(-55,-4),textcoords="offset points",fontsize=9,color="#e74c3c")
ax[1].set_xlabel("compound degree (n intersection targets)"); ax[1].set_ylabel("efficacy / priority score")
ax[1].set_title("B  Score vs degree (Spearman ρ=%.2f)"%res["B_degree_bias"]["compound_efficacy_vs_n_intersection_spearman"])
ax[1].grid(alpha=0.3); ax[1].legend(fontsize=9)
# panel C: permutation null
ax[2].hist(null_max,bins=range(min(null_max),max(null_max)+2),color="#95a5a6",align="left")
ax[2].axvline(obs_akr,color="#e74c3c",lw=2,label="AKR1B1 observed = %d"%obs_akr)
ax[2].set_xlabel("max per-target compound convergence (null)"); ax[2].set_ylabel("permutations")
pval=res["C_convergence_permutation"]["AKR1B1_empirical_p"]
ax[2].set_title("C  Convergence permutation\n(empirical p=%.4f)"%pval); ax[2].legend(fontsize=9)
fig.tight_layout(); fig.savefig(OUT/"Fig_robustness.png",bbox_inches="tight")
print(json.dumps(res,indent=2))
