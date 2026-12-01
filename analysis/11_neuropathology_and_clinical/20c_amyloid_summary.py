"""Summarise 20b (expression vs amyloid in PD donors): DEG counts and whether program gene sets shift with amyloid.

For each cell type x region and model (binary Thal >= 1 vs 0; ordinal Thal), gene-set shift = Mann-Whitney U of the
module genes' log fold changes against all other tested genes (two-sided), and the fraction of module genes with a
negative log fold change (i.e. lower in amyloid-positive donors). Gene sets: astrocytic UPR (module 1) and Reactive
(module 22), microglial UPR (module 9) and Reactive (module 5), heat-shock genes, DAM markers.
Outputs results/20_amyloid/amyloid_deg_counts.csv, amyloid_geneset_shift.csv, figures/20_amyloid/F26_amyloid_expression
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, MODULES_SC, bh, anon
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)
from style import apply_style, save_figure, CMAP_DIV, INK, heatmap

OUT = RESULTS / "20_amyloid"; FIG = FIGURES / "20_amyloid"
apply_style(**{"font__size": 8})
HEAT = ["HSPA1A", "HSPA1B", "DNAJB1", "HSPH1", "BAG3", "HSPB1", "CRYAB", "HSP90AA1", "HSPD1", "HSPE1"]
DAM = ["APOE", "TREM2", "CD9", "GPNMB", "LPL", "SPP1", "CTSD", "CST7", "ITGAX", "CD68", "FTL", "FTH1"]


def mod(sub, n):
    return pd.read_csv(MODULES_SC / sub / f"module{n}.csv")["Gene"].tolist()


SETS = {"Astrocytes": {"UPR (m1)": mod("astrocytes", 1), "Reactive (m22)": mod("astrocytes", 22), "heat shock": HEAT},
        "Microglia": {"UPR (m9)": mod("microglia", 9), "Reactive (m5)": mod("microglia", 5), "heat shock": HEAT, "DAM": DAM},
        "Oligodendrocytes": {"heat shock": HEAT}, "OPCs": {"heat shock": HEAT}}


def main():
    d = pd.concat([pd.read_csv(f) for f in sorted((OUT / "edger").glob("*__amyloid_edger.csv"))])
    cnt = d.groupby(["dataset", "model", "subset"]).agg(n_tested=("gene", "size"), n_FDR05=("FDR", lambda x: int((x < 0.05).sum())),
                                                        n_up_in_amyloid=("FDR", lambda x: 0), n_units=("n_units", "first"),
                                                        n_amyloid_pos=("n_amyloid_pos", "first"), n_amyloid_neg=("n_amyloid_neg", "first")).reset_index()
    up = d[d.FDR < 0.05].groupby(["dataset", "model", "subset"]).logFC.apply(lambda s: int((s > 0).sum()))
    cnt["n_up_in_amyloid"] = cnt.set_index(["dataset", "model", "subset"]).index.map(up).fillna(0).astype(int)
    cnt.to_csv(OUT / "amyloid_deg_counts.csv", index=False)
    print(cnt.to_string(), flush=True)
    rows = []
    for (ds, m, s), g in d.groupby(["dataset", "model", "subset"]):
        ct = ds.split("_")[0]
        g = g.set_index("gene")
        for name, genes in SETS.get(ct, {}).items():
            gs = [x for x in genes if x in g.index]
            if len(gs) < 5:
                continue
            rest = g.logFC.drop(gs)
            p = stats.mannwhitneyu(g.logFC[gs], rest).pvalue
            rows.append(dict(dataset=ds, model=m, subset=s, gene_set=name, n_genes=len(gs),
                             median_logFC=g.logFC[gs].median(), median_logFC_rest=rest.median(),
                             frac_lower_in_amyloid=float((g.logFC[gs] < 0).mean()), p_mwu=p,
                             n_FDR05_in_set=int((g.FDR[gs] < 0.05).sum())))
    S = pd.DataFrame(rows)
    S["q_bh"] = S.groupby(["model", "subset"])["p_mwu"].transform(lambda p: bh(p.values))
    S.to_csv(OUT / "amyloid_geneset_shift.csv", index=False)
    print(S.round(4).to_string(), flush=True)

    # camera (inter-gene-correlation-aware) gene-set tests ----------------------------------------------------------
    cam = pd.concat([pd.read_csv(f) for f in sorted((OUT / "edger").glob("*__amyloid_camera.csv"))])
    cam.to_csv(OUT / "amyloid_camera.csv", index=False)
    print(cam.round(4).to_string(), flush=True)
    sets = ["astro_UPR_m1", "astro_Reactive_m22", "micro_UPR_m9", "micro_Reactive_m5", "heat_shock", "DAM"]
    labels = {"astro_UPR_m1": "astro UPR (m1)", "astro_Reactive_m22": "astro Reactive (m22)", "micro_UPR_m9": "micro UPR (m9)",
              "micro_Reactive_m5": "micro Reactive (m5)", "heat_shock": "heat shock", "DAM": "DAM"}
    dss = ["Astrocytes_Putamen", "Astrocytes_Caudate", "Microglia_Putamen", "Microglia_Caudate"]
    panels = [("binary", "PD donors", "a  Thal ≥ 1 vs Thal 0 (PD donors)"),
              ("binary", "PD donors without E8", f"b  same, without {anon(raw('E8'))}"),
              ("binary_groupadj", "PD donors", "c  adjusted for donor group (UPR-high, Reactive)")]
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.6))
    fig.subplots_adjust(wspace=0.6)
    for ax, (m, sub, title) in zip(axes, panels):
        x = cam[(cam.model == m) & (cam.subset == sub)]
        V = np.full((len(dss), len(sets)), np.nan); A = [[""] * len(sets) for _ in dss]
        for i, ds in enumerate(dss):
            for j, gs in enumerate(sets):
                own = (gs.startswith("astro") and ds.startswith("Astro")) or (gs.startswith("micro") and ds.startswith("Micro")) \
                      or gs == "heat_shock" or (gs == "DAM" and ds.startswith("Micro"))
                r = x[(x.dataset == ds) & (x.gene_set == gs)]
                if not own or not len(r): continue
                r = r.iloc[0]; sgn = 1 if r.Direction == "Up" else -1
                V[i, j] = sgn * min(-np.log10(r.FDR), 4)
                A[i][j] = ("↑" if sgn > 0 else "↓") + ("*" if r.FDR < 0.05 else "")
        im = heatmap(ax, V, cmap=CMAP_DIV, vmin=-4, vmax=4)
        ax.set_facecolor("#eeeeee")
        for i in range(len(dss)):
            for j in range(len(sets)):
                ax.text(j, i, A[i][j], ha="center", va="center", fontsize=8, color=INK)
        ax.set_xticks(range(len(sets)), [labels[s] for s in sets], rotation=40, ha="right", fontsize=7)
        ax.set_yticks(range(len(dss)), [d.replace("_", " ") for d in dss], fontsize=7)
        ax.set_title(title, fontsize=9, loc="left")
    cb = fig.colorbar(im, ax=axes, fraction=0.02, pad=0.01)
    cb.set_label("signed −log10 FDR (camera)\nred: higher in amyloid-positive")
    save_figure(fig, FIG / "F26_amyloid_expression")
    print("done", flush=True)


if __name__ == "__main__":
    main()
