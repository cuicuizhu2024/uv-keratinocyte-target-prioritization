#!/usr/bin/env python3
"""Independent transcriptomic validation (manuscript §2).

Tests the direction of UV-vs-control change for a fixed marker-gene panel in
TWO independent public UVB keratinocyte RNA-seq datasets, and compares with the
discovery dataset's UV-vs-None WT log2FC. Reports real effect directions/sizes;
invents no numbers. Datasets are independent of the discovery BioProject
PRJNA1099598.

  GSE320415  NHEK,  UVB, RNA-seq (FPKM, gene_name); Control_1-3 vs UVB_1-3
  GSE289113  HaCaT, UVB, RNA-seq (FPKM, GeneSymbol); Control1-3 vs UVB1-3

Discovery LFC: stg06A WT UV-vs-None at 6 h and 24 h (mapped ensg->symbol).
"""
import csv, gzip, json, math
from pathlib import Path
from statistics import mean, stdev

ROOT = Path("/home/rstudio/project")
OUT  = ROOT/"lifesci academic/projects/uv-skin-cosmetic-targets/validation"
MAP  = ROOT/"stg07_ranking/output/tables/stg07__rank__24h_vs_06h__KD_None.tsv"
DISC = {"06h":ROOT/"stg06A_deseq2_fit_results/output/tables/stg06A__results__UV_vs_None__WT_06h.tsv",
        "24h":ROOT/"stg06A_deseq2_fit_results/output/tables/stg06A__results__UV_vs_None__WT_24h.tsv"}
# Independent public GEO datasets -- download the author-provided FPKM tables first:
#   GSE320415 (NHEK):  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE320nnn/GSE320415/suppl/GSE320415_gene_fpkm.txt.gz  -> g320.gz
#   GSE289113 (HaCaT): https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289113/suppl/GSE289113_all.fpkm_anno.txt.gz -> g289.gz
# Set VALIDATION_DATA_DIR to the directory holding g320.gz and g289.gz (default: /tmp).
import os as _os
_DATA = Path(_os.environ.get("VALIDATION_DATA_DIR", "/tmp"))
G320 = _DATA / "g320.gz"; G289 = _DATA / "g289.gz"

MARKERS = ["AKR1B1","IL6","CXCL8","TNF","PTGS2","CCL20","NFE2L2","HMOX1","GCLC",
           "GCLM","SOD1","GPX1","FTH1","FTL","MMP3","TGFBR2","SMAD3","MAPK14"]

def welch_t(a,b):
    if len(a)<2 or len(b)<2: return float("nan"),float("nan")
    ma,mb=mean(a),mean(b); va,vb=stdev(a)**2,stdev(b)**2; na,nb=len(a),len(b)
    se=math.sqrt(va/na+vb/nb)
    if se==0: return float("nan"),float("nan")
    t=(ma-mb)/se
    df=(va/na+vb/nb)**2/((va/na)**2/(na-1)+(vb/nb)**2/(nb-1))
    # two-sided p via survival of |t| under t-dist (regularized incomplete beta)
    x=df/(df+t*t)
    p=_betai(df/2,0.5,x)
    return t,p
def _betai(a,b,x):
    if x<=0: return 0.0
    if x>=1: return 1.0
    lbeta=math.lgamma(a)+math.lgamma(b)-math.lgamma(a+b)
    front=math.exp(math.log(x)*a+math.log(1-x)*b-lbeta)/a
    # continued fraction
    c=1.0; d=1-(a+b)*x/(a+1); d=1e-30 if abs(d)<1e-30 else d; d=1/d; h=d
    for m in range(1,200):
        m2=2*m
        aa=m*(b-m)*x/((a+m2-1)*(a+m2)); d=1+aa*d; d=1e-30 if abs(d)<1e-30 else d
        c=1+aa/c; c=1e-30 if abs(c)<1e-30 else c; d=1/d; h*=d*c
        aa=-(a+m)*(a+b+m)*x/((a+m2)*(a+m2+1)); d=1+aa*d; d=1e-30 if abs(d)<1e-30 else d
        c=1+aa/c; c=1e-30 if abs(c)<1e-30 else c; d=1/d; de=d*c; h*=de
        if abs(1-de)<1e-10: break
    return front*h
def lfc(uvb,ctl):
    mu,mc=mean(uvb),mean(ctl)
    return math.log2((mu+1)/(mc+1))
def direction(x): return "UP" if x>0 else ("DOWN" if x<0 else "flat")

# ---- ensg<->symbol map ----
sym2ensg={}
for r in csv.DictReader(open(MAP),delimiter="\t"):
    if r["symbol"]: sym2ensg.setdefault(r["symbol"],r["ensg"])
ensg={m:sym2ensg.get(m) for m in MARKERS}

# ---- discovery LFC ----
disc={}
for tp,p in DISC.items():
    d={r["ensg"]:r for r in csv.DictReader(open(p),delimiter="\t")}
    for m in MARKERS:
        e=ensg[m]; row=d.get(e) if e else None
        if row and row["log2FoldChange"] not in ("","NA"):
            disc.setdefault(m,{})[tp]={"lfc":float(row["log2FoldChange"]),
                "padj":(float(row["padj"]) if row["padj"] not in ("","NA") else None)}

# ---- GSE320415 (NHEK) : gene_name, Control_1-3 vs UVB_1-3 ----
def parse_320():
    rows=list(csv.DictReader(gzip.open(G320,"rt"),delimiter="\t"))
    ctl=["Control_1","Control_2","Control_3"]; uvb=["UVB_1","UVB_2","UVB_3"]
    out={}
    for r in rows:
        g=r.get("gene_name")
        if g in MARKERS and g not in out:
            c=[float(r[x]) for x in ctl]; u=[float(r[x]) for x in uvb]
            t,p=welch_t([math.log2(v+1) for v in u],[math.log2(v+1) for v in c])
            out[g]={"lfc":round(lfc(u,c),3),"dir":direction(lfc(u,c)),
                    "ctl_mean":round(mean(c),2),"uvb_mean":round(mean(u),2),"p":(round(p,4) if p==p else None)}
    return out
# ---- GSE289113 (HaCaT) : GeneSymbol, Control1-3_FPKM vs UVB1-3_FPKM ----
def parse_289():
    rows=list(csv.DictReader(gzip.open(G289,"rt"),delimiter="\t"))
    ctl=["Control1_FPKM","Control2_FPKM","Control3_FPKM"]; uvb=["UVB1_FPKM","UVB2_FPKM","UVB3_FPKM"]
    out={}
    for r in rows:
        g=r.get("GeneSymbol")
        if g in MARKERS and g not in out:
            c=[float(r[x]) for x in ctl]; u=[float(r[x]) for x in uvb]
            t,p=welch_t([math.log2(v+1) for v in u],[math.log2(v+1) for v in c])
            out[g]={"lfc":round(lfc(u,c),3),"dir":direction(lfc(u,c)),
                    "ctl_mean":round(mean(c),2),"uvb_mean":round(mean(u),2),"p":(round(p,4) if p==p else None)}
    return out

v320=parse_320(); v289=parse_289()

# ---- assemble table + agreement ----
def disc_dir(m):
    # primary 6h (acute), fall back 24h
    for tp in ("06h","24h"):
        if m in disc and tp in disc[m]: return tp, disc[m][tp]["lfc"], disc[m][tp]["padj"]
    return None,None,None
rows=[]; agree320=agree289=tested320=tested289=0
for m in MARKERS:
    tp,dlfc,dpadj=disc_dir(m)
    dd=direction(dlfc) if dlfc is not None else "NA"
    r={"gene":m,"discovery_lfc_06h":round(disc[m]["06h"]["lfc"],3) if m in disc and "06h" in disc[m] else "NA",
       "discovery_lfc_24h":round(disc[m]["24h"]["lfc"],3) if m in disc and "24h" in disc[m] else "NA",
       "discovery_dir":dd,
       "GSE320415_NHEK_lfc":v320.get(m,{}).get("lfc","NA"),"GSE320415_dir":v320.get(m,{}).get("dir","NA"),"GSE320415_p":v320.get(m,{}).get("p","NA"),
       "GSE289113_HaCaT_lfc":v289.get(m,{}).get("lfc","NA"),"GSE289113_dir":v289.get(m,{}).get("dir","NA"),"GSE289113_p":v289.get(m,{}).get("p","NA")}
    a1 = (m in v320 and dd!="NA" and v320[m]["dir"]==dd)
    a2 = (m in v289 and dd!="NA" and v289[m]["dir"]==dd)
    if m in v320 and dd!="NA": tested320+=1; agree320+=a1
    if m in v289 and dd!="NA": tested289+=1; agree289+=a2
    r["agree_GSE320415"]="yes" if a1 else ("no" if (m in v320 and dd!="NA") else "NA")
    r["agree_GSE289113"]="yes" if a2 else ("no" if (m in v289 and dd!="NA") else "NA")
    rows.append(r)

with open(OUT/"validation_results.tsv","w") as fh:
    cols=list(rows[0].keys()); fh.write("\t".join(cols)+"\n")
    for r in rows: fh.write("\t".join(str(r[c]) for c in cols)+"\n")

summary={"marker_panel_n":len(MARKERS),
  "GSE320415_NHEK":{"directional_agreement":f"{agree320}/{tested320}","rate":round(agree320/tested320,3) if tested320 else None},
  "GSE289113_HaCaT":{"directional_agreement":f"{agree289}/{tested289}","rate":round(agree289/tested289,3) if tested289 else None},
  "AKR1B1":{"discovery_dir":disc_dir("AKR1B1")[0:1] and direction(disc_dir("AKR1B1")[1]),
            "GSE320415":v320.get("AKR1B1"),"GSE289113":v289.get("AKR1B1")}}
json.dump({"summary":summary,"rows":rows},open(OUT/"validation_results.json","w"),indent=2)
print(json.dumps(summary,indent=2))
print("\nAKR1B1 detail:",{"disc":disc.get("AKR1B1"),"NHEK":v320.get("AKR1B1"),"HaCaT":v289.get("AKR1B1")})
print("\nfull table:")
for r in rows: print(r["gene"],"| disc",r["discovery_dir"],"| NHEK",r["GSE320415_dir"],r["GSE320415_NHEK_lfc"],"| HaCaT",r["GSE289113_dir"],r["GSE289113_HaCaT_lfc"],"| agree",r["agree_GSE320415"],r["agree_GSE289113"])
