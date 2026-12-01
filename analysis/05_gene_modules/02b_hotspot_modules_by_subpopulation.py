"""Reviewer 1, comment 11: Hotspot gene modules across astrocyte and microglia subpopulations (Response Figure 22).

All de novo Hotspot modules of each population (32 astrocytic, 25 microglial; modules_sc/<population>/moduleN.csv),
scored per nucleus with scanpy score_genes on the stored log-expression (adata.X), as in step 02 (the module score is
the mean expression of the module genes minus that of expression-matched control genes). Per module and subpopulation:
 - mean score, z-scored across subpopulations (heatmap colour: z of the subpopulation mean);
 - AUROC of the score for that subpopulation against all other nuclei of the population (one versus rest).
Modules discussed in the text are marked: astrocytic UPR m1 (AR1) and Reactive m22 (AR2); microglial UPR m9 (MH-HSP)
and Reactive m5 (M1).
Outputs results/02_cell_scores/hotspot_modules_by_subpopulation.csv, figures/02_cell_scores/F36_hotspot_modules.{pdf,png}
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, GLIA_H5AD, MODULES_SC
from style import apply_style, save_figure, CMAP_DIV, INK, heatmap

OUT = RESULTS / "02_cell_scores"; FIG = FIGURES / "02_cell_scores"; FIG.mkdir(parents=True, exist_ok=True)
apply_style(**{"font__size": 8})
POPS = {"Astrocytes": ("astrocytes", ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"], {1: "AR1", 22: "AR2"}),
        "Microglia": ("microglia", ["MH", "MH_HSP", "DAM", "M1"], {9: "MH_HSP", 5: "M1"})}


def main():
    A = ad.read_h5ad(GLIA_H5AD)
    rows = []
    for pop, (sub, order, used) in POPS.items():
        b = A[A.obs.population == pop].copy()
        y = b.obs.subpopulations.astype(str).to_numpy()
        files = sorted((MODULES_SC / sub).glob("module*.csv"), key=lambda f: int(re.findall(r"\d+", f.stem)[0]))
        for f in files:
            n = int(re.findall(r"\d+", f.stem)[0])
            genes = [g for g in pd.read_csv(f)["Gene"] if g in b.var_names]
            if len(genes) < 3:
                continue
            sc.tl.score_genes(b, genes, score_name="_s", random_state=0)
            s = b.obs["_s"].to_numpy()
            for c in order:
                rows.append(dict(population=pop, module=n, n_genes=len(genes), subpopulation=c, mean_score=s[y == c].mean(),
                                 auroc=roc_auc_score(y == c, s)))
        print(pop, "modules scored:", len(files), flush=True)
    D = pd.DataFrame(rows)
    D["z"] = D.groupby(["population", "module"]).mean_score.transform(lambda v: (v - v.mean()) / (v.std() + 1e-9))
    D.to_csv(OUT / "hotspot_modules_by_subpopulation.csv", index=False)
    for pop, (_, _, used) in POPS.items():
        for m, c in used.items():
            r = D[(D.population == pop) & (D.module == m) & (D.subpopulation == c)].iloc[0]
            print(f"{pop} module {m} -> {c}: AUROC {r.auroc:.3f}", flush=True)

    fig, axes = plt.subplots(1, 2, figsize=(12, 10), gridspec_kw={"width_ratios": [6, 4.6], "wspace": 0.6})
    for ax, (pop, (_, order, used)) in zip(axes, POPS.items()):
        d = D[D.population == pop]
        Z = d.pivot(index="module", columns="subpopulation", values="z").reindex(columns=order)
        U = d.pivot(index="module", columns="subpopulation", values="auroc").reindex(index=Z.index, columns=order)
        Z = Z.loc[Z.idxmax(axis=1).map({c: i for i, c in enumerate(order)}).sort_values(kind="stable").index]
        U = U.loc[Z.index]
        im = heatmap(ax, Z.values, cmap=CMAP_DIV, vmin=-2, vmax=2)
        for i, m in enumerate(Z.index):
            for j, c in enumerate(order):
                if used.get(m) == c:
                    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor=INK, lw=1.5))
                    ax.text(j, i, f"{U.loc[m, c]:.2f}", ha="center", va="center", fontsize=6.5, fontweight="bold")
        ax.set_yticks(range(len(Z)), [f"module {m}" + (" (UPR)" if m in used and "HSP" in used[m] or used.get(m) == "AR1" else " (Reactive)" if m in used else "") for m in Z.index], fontsize=6.5)
        ax.set_xticks(range(len(order)), order, rotation=45, ha="right")
        ax.set_title(f"{pop}: Hotspot modules ({len(Z)})", fontsize=8.5, loc="left")
        fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03, label="mean module score, z across subpopulations")
    fig.suptitle("Boxes: modules used in the text, with the AUROC of the module score for the boxed subpopulation (one versus rest)", fontsize=7.5, x=0.02, ha="left")
    save_figure(fig, FIG / "F36_hotspot_modules")
    print("done", flush=True)


if __name__ == "__main__":
    main()
