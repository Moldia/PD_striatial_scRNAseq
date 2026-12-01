"""Alternative reactivity gene sets, to test whether the missing Reactive PD association in external data is specific to modules m3/m22/m5.
For astrocytes and microglia:
  hotspot       all Hotspot modules of our striatal data (astrocytes 1-32, microglia 1-25)
  donor_group   genes higher in Reactive-group (and UPR-group) donors than in other donors (MAST with donor random effect, putamen and caudate; FDR < 0.05
                in both regions, top 150 by mean logFC). Derived in OUR cohort, so circular there; the test is whether they track PD in external data.
  state         top 100 markers of AR2 astrocytes / M1 microglia against all other cells of the cell type (results/20_amyloid)
  hallmark      MSigDB Hallmark sets (Enrichr 2020 release) related to inflammation and stress
  curated       literature signatures: pan-reactive and A1-like astrocytes (Liddelow 2017, Escartin 2021); disease-associated microglia, pro-inflammatory,
                interferon-response and antigen-presentation microglia
Output results/35_alt_reactivity/genesets.json  (cell type -> set name -> {family, genes})
"""
import json
import sys
from pathlib import Path
import pandas as pd
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA, MODULES_SC
OUT = RESULTS / "35_alt_reactivity"; OUT.mkdir(parents=True, exist_ok=True)
GS = {"Astrocytes": {}, "Microglia": {}}
for ct, sub in [("Astrocytes", "astrocytes"), ("Microglia", "microglia")]:
    for f in sorted((MODULES_SC / sub).glob("module*.csv"), key=lambda p: int(p.stem[6:])):
        n = int(f.stem[6:]); g = pd.read_csv(f)["Gene"].astype(str).tolist()
        if len(g) >= 8: GS[ct][f"Hotspot m{n}"] = dict(family="hotspot", genes=g)
# donor-group signatures
for ct in GS:
    for grp in ["Reactive", "UPR"]:
        up = []
        for reg in ["Putamen", "Caudate"]:
            d = pd.read_csv(RESULTS / "05_de" / "out" / f"{ct}_{reg}__{grp}_vs_Other__MAST_RE.csv")
            up.append(d[(d.padj < 0.05) & (d.logFC > 0)].set_index("primerid").logFC)
        both = pd.concat(up, axis=1, join="inner").mean(1).sort_values(ascending=False)
        genes = both.index.tolist()[:150] if len(both) >= 20 else pd.concat(up).groupby(level=0).mean().sort_values(ascending=False).index.tolist()[:150]
        GS[ct][f"{grp}-donor DEGs (up)"] = dict(family="donor_group", genes=genes)
        print(ct, grp, len(both), "genes in both regions;", len(genes), "used")
# state markers
for ct, f, nm in [("Astrocytes", "markers_AR2_vs_rest.csv", "AR2 markers"), ("Microglia", "markers_M1_vs_rest.csv", "M1 markers")]:
    d = pd.read_csv(RESULTS / "20_amyloid" / f); d = d[(d.pvals_adj < 0.05) & (d.logfoldchanges > 0.25)].sort_values("scores", ascending=False)
    GS[ct][nm] = dict(family="state", genes=d.names.astype(str).tolist()[:100])
# hallmark
H = {}
for l in open(Path.home() / ".cache" / "gseapy" / "Enrichr.MSigDB_Hallmark_2020.gmt"):
    p = l.rstrip("\n").split("\t"); H[p[0]] = [x for x in p[2:] if x]
HM = ["TNF-alpha Signaling via NF-kB", "Inflammatory Response", "IL-6/JAK/STAT3 Signaling", "Interferon Gamma Response", "Interferon Alpha Response", "Complement",
      "Allograft Rejection", "Hypoxia", "Reactive Oxygen Species Pathway", "Apoptosis", "Cholesterol Homeostasis", "Unfolded Protein Response"]
for ct in GS:
    for h in HM: GS[ct][f"Hallmark: {h}"] = dict(family="hallmark", genes=H[h])
CUR = {
 "Astrocytes": {
  "Curated: pan-reactive astrocyte": "GFAP VIM CD44 SERPINA3 LGALS3 HSPB1 TIMP1 S100A6 S100A10 LCN2 CP STEAP4 OSMR CXCL10 TGM1 CLCF1 TNC EMP1 ASPG GPX3 SPHK1 CD109 PTX3 CHI3L1".split(),
  "Curated: A1-like (neurotoxic) astrocyte": "C3 SERPING1 GBP2 FKBP5 PSMB8 SRGN AMIGO2 HLA-E CD14 TIMP1 LCN2 IGFBP3 GBP6 FBLN5 PSMB9 STAT1 IRF1 CXCL10 IL18 B2M HLA-A HLA-B".split(),
  "Curated: complement and antigen presentation (astro)": "C3 C1S C1R C4B SERPING1 CFB CD74 HLA-A HLA-B HLA-C HLA-E B2M TAP1 PSMB8 PSMB9 IFI6 IFITM3".split()},
 "Microglia": {
  "Curated: disease-associated microglia (DAM)": "TREM2 TYROBP APOE LPL CD9 SPP1 GPNMB ITGAX CST7 CD68 LGALS3 CTSD CTSB FTL FTH1 AXL CD63 CSF1 CCL2 CLEC7A CTSZ CD52 LILRB4 CTSL ANXA5 MYO1E".split(),
  "Curated: pro-inflammatory microglia": "IL1B TNF CCL3 CCL4 CXCL8 NFKBIA IL6 PTGS2 CD83 SOD2 CCL2 CXCL10 IER3 TNFAIP3 NFKB1 NLRP3 IL1A CD40 CXCL2 ICAM1 SOCS3 BCL2A1".split(),
  "Curated: interferon-response microglia": "ISG15 IFIT1 IFIT2 IFIT3 MX1 MX2 OAS1 OAS2 OAS3 STAT1 IRF7 IFI6 IFI44L IFI27 RSAD2 USP18 XAF1 IFITM3 CXCL10 BST2".split(),
  "Curated: antigen presentation (microglia)": "HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 CD74 HLA-DQA1 HLA-DQB1 HLA-DMA HLA-DMB HLA-A HLA-B HLA-C B2M CIITA".split()}}
for ct, d in CUR.items():
    for k, g in d.items(): GS[ct][k] = dict(family="curated", genes=g)
json.dump(GS, open(OUT / "genesets.json", "w"))
for ct in GS: print(ct, len(GS[ct]), pd.Series([v["family"] for v in GS[ct].values()]).value_counts().to_dict())
