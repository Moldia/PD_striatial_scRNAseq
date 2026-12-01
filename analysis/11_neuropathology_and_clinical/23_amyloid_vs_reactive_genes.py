"""Are the genes that rise with amyloid the same genes that define the Reactive program? (user question 2026-10-14)

Inflammatory signatures can share a label but differ in genes. For astrocytes and microglia this script compares the
amyloid-associated genes (step 22, limma-voom, all donors with a Thal phase, regions pooled) with four definitions of
the Reactive program:
  (i)   Hotspot modules: astrocytes m22 and m3, microglia m5;
  (ii)  subtype markers: AR2 vs other astrocytes, M1 vs other microglia (Wilcoxon on nuclei, BH < 0.05, log2FC > 0.5,
        top 200 by score), computed here from the snRNA-seq object;
  (iii) Reactive-program DEGs: Reactive vs Homeostatic samples, edgeR pseudobulk (step 05), FDR < 0.05 in either region;
  (iv)  genome-wide: correlation of the amyloid t-statistic with the Reactive-vs-Homeostatic log fold change (mean of
        the two regions), and the same for UPR-vs-Homeostatic as a reference.
Overlap of amyloid-up genes (p < 0.01, logFC > 0) with each set: counts, fraction, hypergeometric p (universe = genes
tested in both analyses). Leading-edge genes of the Reactive modules from GSEA prerank.
Outputs results/20_amyloid/amyloid_vs_reactive_*.csv, figures/20_amyloid/F30_amyloid_vs_reactive_genes
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import anndata as ad
import scanpy as sc
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, MODULES_SC, GLIA_H5AD, glia_counts
from style import apply_style, save_figure, GROUP_COLORS, INK, MUTED, GRID

OUT = RESULTS / "20_amyloid"; FIG = FIGURES / "20_amyloid"
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
CFG = {"Astrocytes": dict(sub="astrocytes", reac_mods={"Reactive m22": 22, "Reactive m3": 3}, upr_mod=1, subtype="AR2"),
       "Microglia": dict(sub="microglia", reac_mods={"Reactive m5": 5}, upr_mod=9, subtype="M1")}
P_AMY = 0.01


def module(sub, n):
    return set(pd.read_csv(MODULES_SC / sub / f"module{n}.csv")["Gene"])


def subtype_markers():
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    out = {}
    for pop, st in [("Astrocytes", "AR2"), ("Microglia", "M1")]:
        s = a[a.obs["population"] == pop].to_memory()
        s.X = glia_counts(s)   # counts rebuilt from X for oligodendrocytes, astrocytes, EpCs (layers["counts"] is wrong for them; step 38)
        sc.pp.normalize_total(s, target_sum=1e4); sc.pp.log1p(s)
        s.obs["is_st"] = (s.obs["subpopulations"].astype(str) == st).map({True: st, False: "rest"}).astype("category")
        sc.tl.rank_genes_groups(s, "is_st", groups=[st], reference="rest", method="wilcoxon")
        r = sc.get.rank_genes_groups_df(s, group=st)
        r = r[(r.pvals_adj < 0.05) & (r.logfoldchanges > 0.5)].sort_values("scores", ascending=False)
        r.to_csv(OUT / f"markers_{st}_vs_rest.csv", index=False)
        out[pop] = set(r.head(200).names)
        print(pop, st, "markers:", len(r), "top200 used", flush=True)
    return out


def program_de(ct, comp):
    f = [RESULTS / "05_de" / "out_edger" / f"{ct}_{reg}__{comp}_vs_Other__edgeR_pseudobulk.csv" for reg in ["Putamen", "Caudate"]]
    d = [pd.read_csv(x).set_index("primerid") for x in f]
    common = d[0].index.intersection(d[1].index)
    lfc = (d[0].loc[common, "logFC"] + d[1].loc[common, "logFC"]) / 2
    sig = set(common[(d[0].loc[common, "padj"] < 0.05) | (d[1].loc[common, "padj"] < 0.05)])
    sig_up = {g for g in sig if lfc[g] > 0}
    return lfc, sig_up


def main():
    lim = pd.concat([pd.read_csv(f) for f in sorted((OUT / "limma").glob("*__amyloid_limma.csv"))])
    lim = lim[lim.model == "ALL"]
    markers = subtype_markers()
    ov, cors, tops, lead = [], [], [], []
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6), gridspec_kw={"width_ratios": [1, 1, 1.1]})
    fig.subplots_adjust(wspace=0.35)
    for k, (ct, cfg) in enumerate(CFG.items()):
        a = lim[lim.celltype == ct].set_index("gene")
        reac_lfc, reac_up = program_de(ct, "Reactive")
        upr_lfc, _ = program_de(ct, "UPR")
        uni = a.index.intersection(reac_lfc.index).intersection(upr_lfc.index)
        amy_up = set(a.index[(a["P.Value"] < P_AMY) & (a.logFC > 0)]) & set(uni)
        sets = {**{n: module(cfg["sub"], m) for n, m in cfg["reac_mods"].items()},
                f"{cfg['subtype']} markers (top 200)": markers[ct],
                "Reactive-vs-Homeostatic DEGs (up)": reac_up,
                f"UPR m{cfg['upr_mod']} (reference)": module(cfg["sub"], cfg["upr_mod"])}
        for name, s in sets.items():
            s = set(s) & set(uni)
            x = len(amy_up & s)
            p = stats.hypergeom.sf(x - 1, len(uni), len(s), len(amy_up)) if x > 0 else 1.0
            ov.append(dict(celltype=ct, gene_set=name, n_set_tested=len(s), n_amyloid_up=len(amy_up), n_overlap=x,
                           frac_amyloid_up_in_set=x / max(1, len(amy_up)), expected=len(s) * len(amy_up) / len(uni),
                           p_hypergeom=p, overlap_genes=",".join(sorted(amy_up & s))))
        for lab, l in [("Reactive vs Homeostatic", reac_lfc), ("UPR vs Homeostatic", upr_lfc)]:
            r, p = stats.spearmanr(a.loc[uni, "t"], l.loc[uni])
            cors.append(dict(celltype=ct, comparison=lab, spearman_rho=r, p=p, n_genes=len(uni)))
        t = a.loc[uni].sort_values("P.Value").head(40).copy()
        t["in_reactive_module"] = [g in set().union(*[module(cfg["sub"], m) for m in cfg["reac_mods"].values()]) for g in t.index]
        t[f"{cfg['subtype']}_marker"] = [g in markers[ct] for g in t.index]
        t["reactive_DEG_up"] = [g in reac_up for g in t.index]
        t["reactive_vs_homeo_logFC"] = reac_lfc.reindex(t.index).values
        t["celltype"] = ct
        tops.append(t.reset_index())
        # leading edge of Reactive modules in the amyloid ranking
        rnk = a["t"].dropna().sort_values(ascending=False)
        gs = {n: sorted(module(cfg["sub"], m)) for n, m in cfg["reac_mods"].items()}
        res = gp.prerank(rnk=rnk, gene_sets=gs, permutation_num=1000, min_size=5, max_size=1000, seed=0, outdir=None,
                         threads=2, verbose=False).res2d
        for _, r in res.iterrows():
            le = str(r["Lead_genes"]).split(";")
            lead.append(dict(celltype=ct, gene_set=r["Term"], NES=float(r["NES"]), fdr=float(r["FDR q-val"]),
                             n_module=len(gs[r["Term"]]), n_leading_edge=len(le), leading_edge=",".join(le)))
        # scatter: amyloid t vs Reactive-vs-Homeostatic logFC
        ax = axes[k]
        mod = set().union(*[module(cfg["sub"], m) for m in cfg["reac_mods"].values()])
        x, y = reac_lfc.loc[uni], a.loc[uni, "t"]
        inm = np.array([g in mod for g in uni])
        ax.scatter(x[~inm], y[~inm], s=2, c="#d4d4d4", rasterized=True, lw=0)
        ax.scatter(x[inm], y[inm], s=6, c=GROUP_COLORS["Reactive"], lw=0, label="Reactive module genes")
        lab = a.loc[uni][a.loc[uni].index.isin(amy_up) & ~a.loc[uni].index.str.match(r"^(A[CLP]\d|LINC)")].nsmallest(10, "P.Value")
        for g, r in lab.iterrows():
            ax.annotate(g, (reac_lfc[g], r.t), xytext=(3, 2), textcoords="offset points", fontsize=6.5, color=INK)
        ax.axhline(0, color=GRID, lw=0.8); ax.axvline(0, color=GRID, lw=0.8)
        c = [q for q in cors if q["celltype"] == ct and q["comparison"] == "Reactive vs Homeostatic"][0]
        ax.set_xlabel("log2FC Reactive vs Homeostatic samples (program DE)")
        ax.set_ylabel("t, amyloid-positive vs amyloid-free donors")
        ax.set_title(f"{'ab'[k]}  {ct}: genome-wide ρ = {c['spearman_rho']:.2f}\n(magenta = Reactive module genes)", fontsize=8.5, loc="left")
        ax.legend(fontsize=6.5, loc="lower right", markerscale=2)
    O = pd.DataFrame(ov); C = pd.DataFrame(cors); T = pd.concat(tops); L = pd.DataFrame(lead)
    O.to_csv(OUT / "amyloid_vs_reactive_overlap.csv", index=False)
    C.to_csv(OUT / "amyloid_vs_reactive_genomewide_correlation.csv", index=False)
    T.to_csv(OUT / "amyloid_vs_reactive_top_genes.csv", index=False)
    L.to_csv(OUT / "amyloid_vs_reactive_leading_edge.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 140)
    print(O.drop(columns="overlap_genes").round(4).to_string(), flush=True)
    print(O[["celltype", "gene_set", "overlap_genes"]].to_string(), flush=True)
    print(C.round(3).to_string(), flush=True)
    print(L.round(4).to_string(), flush=True)
    cols = [c for c in ["celltype", "gene", "logFC", "P.Value", "in_reactive_module", "AR2_marker", "M1_marker",
                        "reactive_DEG_up", "reactive_vs_homeo_logFC"] if c in T.columns]
    print(T[cols].groupby("celltype").head(25).round(4).to_string(), flush=True)
    # overlap bars
    ax = axes[2]
    o = O.copy(); o["lab"] = o.celltype.str[:5] + " · " + o.gene_set
    y = np.arange(len(o))[::-1]
    ax.barh(y, o.frac_amyloid_up_in_set, color=[GROUP_COLORS["UPR"] if "UPR" in g else GROUP_COLORS["Reactive"] for g in o.gene_set], height=0.6)
    ax.scatter(o.expected / o.n_amyloid_up.clip(lower=1), y, marker="|", s=80, color=INK, zorder=3, label="expected by chance")
    for yi, (_, r) in zip(y, o.iterrows()):
        ax.text(r.frac_amyloid_up_in_set + 0.005, yi, f"{r.n_overlap}/{r.n_amyloid_up}  p={r.p_hypergeom:.1g}", va="center", fontsize=6.5)
    ax.set_yticks(y, o.lab, fontsize=7); ax.set_xlabel(f"fraction of amyloid-up genes (p < {P_AMY}) in the set")
    ax.legend(fontsize=6.5, loc="lower right")
    ax.set_title("c  Overlap of amyloid-up genes with Reactive definitions", fontsize=8.5, loc="left")
    save_figure(fig, FIG / "F30_amyloid_vs_reactive_genes")
    print("done", flush=True)


if __name__ == "__main__":
    main()
