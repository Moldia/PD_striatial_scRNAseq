"""Fig. 2D (astrocytes) and Fig. 3D (microglia): subpopulation composition in the Xenium striatal grey matter, PD vs
control, putamen (left) and caudate (right).

The original panels (submission) were bar plots whose error bars were not defined and whose code was not kept (not in
the local Xenium notebooks, the 2026-10-13 snapshot or github.com/Moldia/PD_striatal_xenium, checked 2026-11-27).
Rebuilt from the annotated Xenium object so that every element is defined:
  - unit = Xenium sample (one section per donor x region; 12 PD and 12 control donors per region)
  - cells of the cell type in the domain 'Striatal grey matter'; fraction of each subpopulation within the cell type
  - box plots (the journal does not accept bar graphs for statistics): centre line = median, box = 25th-75th
    percentiles, whiskers = the most extreme samples within 1.5 x IQR of the box; dots = all individual samples
  - test: Mann-Whitney U (two-sided) on the CLR-transformed fractions (pseudocount 0.5 cell), PD vs control within each
    region, BH within cell type x region (as the snRNA-seq composition analysis, step 08)
Outputs figures/64_fig2d_3d/F71_fig2d_astro_gm_composition, F71_fig3d_micro_gm_composition (.pdf/.png);
results/64_fig2d_3d/{fractions_per_sample,summary_tests}.csv (donor codes only).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy.stats import mannwhitneyu
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, DATA, anon, bh
from style import apply_style, save_figure, CONDITION_COLORS
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

XEN_H5AD = DATA / "adata_annotated_modules_domains_with_straital_compartment.h5ad"
OUT = RESULTS / "64_fig2d_3d"; FIG = FIGURES / "64_fig2d_3d"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
SUBS = {"Astrocytes": ["A0", "AR1", "AR2", "WMA", "ARP", "SVZCs"], "Microglia": ["MH", "MH-HSP", "M1", "DAM"]}
LABEL = {"WMA": "WMAs", "ARP": "ARPs"}
REGIONS = [("P", "Putamen"), ("C", "Caudate")]
COND = [("control", "Control"), ("PD", "PD")]
MM = 1 / 25.4
apply_style(**{"font__size": 6, "axes__linewidth": 0.5, "xtick__major__width": 0.5, "ytick__major__width": 0.5,
               "xtick__major__size": 2, "ytick__major__size": 2})


def rc(g):
    if isinstance(g, h5py.Group):
        return pd.Categorical.from_codes(g["codes"][:], g["categories"].asstr()[:])
    return g.asstr()[:] if h5py.check_string_dtype(g.dtype) else g[:]


def load():
    with h5py.File(XEN_H5AD, "r") as h:
        o = pd.DataFrame({k: rc(h["obs"][k]) for k in ["replicate", "sample", "region", "Disease", "level_2", "level_3",
                                                       "domain_annotated"]})
    return o[o.domain_annotated.astype(str) == "Striatal grey matter"]


def fractions(o, ct):
    s = o[o.level_2.astype(str) == ct]
    n = pd.crosstab(s.replicate.astype(str), s.level_3.astype(str)).reindex(columns=SUBS[ct], fill_value=0)
    meta = s.groupby("replicate", observed=True)[["sample", "region", "Disease"]].first()
    meta.index = meta.index.astype(str)
    f = n.div(n.sum(1), axis=0)
    clr = np.log(n + 0.5); clr = clr.sub(clr.mean(1), axis=0)
    long = (f.stack().rename("fraction").to_frame().join(clr.stack().rename("clr")).join(n.stack().rename("n_cells"))
            .reset_index().rename(columns={"level_3": "subpopulation"}))
    long = long.join(meta, on="replicate").join(n.sum(1).rename("n_celltype"), on="replicate")
    long["donor"] = long["sample"].astype(str).map(anon)
    long["condition"] = long.Disease.astype(str).map(dict(COND))
    return long.drop(columns=["sample", "Disease", "replicate"])


def tests(L, ct):
    rows = []
    for reg, _ in REGIONS:
        for sp in SUBS[ct]:
            d = L[(L.region == reg) & (L.subpopulation == sp)]
            a, b = d[d.condition == "PD"], d[d.condition == "Control"]
            p = mannwhitneyu(a.clr, b.clr, alternative="two-sided").pvalue
            rows.append(dict(cell_type=ct, region=reg, subpopulation=sp, n_PD=len(a), n_control=len(b),
                             median_PD=a.fraction.median(), q1_PD=a.fraction.quantile(.25), q3_PD=a.fraction.quantile(.75),
                             median_control=b.fraction.median(), q1_control=b.fraction.quantile(.25),
                             q3_control=b.fraction.quantile(.75), mean_PD=a.fraction.mean(), mean_control=b.fraction.mean(),
                             mwu_p=p))
    T = pd.DataFrame(rows)
    T["q_bh"] = np.nan
    for reg, _ in REGIONS:
        m = T.region == reg
        T.loc[m, "q_bh"] = bh(T.loc[m, "mwu_p"].values)
    return T


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def box(ax, v, x, width, color, rng):
    """Box plot of one group: median, IQR box, 1.5 x IQR whiskers, no outlier markers (every sample is drawn as a dot)."""
    ax.boxplot([v], positions=[x], widths=width, whis=1.5, showfliers=False, patch_artist=True, manage_ticks=False,
               boxprops=dict(facecolor=color, edgecolor="0.2", linewidth=0.5),
               medianprops=dict(color="0.1", linewidth=0.8), whiskerprops=dict(color="0.2", linewidth=0.5),
               capprops=dict(color="0.2", linewidth=0.5), zorder=2)
    ax.scatter(x + rng.uniform(-width * 0.3, width * 0.3, len(v)), v, s=2.2, color="0.15", linewidths=0, zorder=3)


def figure(L, T, ct, stem, width):
    subs = SUBS[ct]
    fig, axes = plt.subplots(1, 2, figsize=(width * MM, 46 * MM), sharey=True)
    rng = np.random.default_rng(0)
    w = 0.38
    ymax = 100 * L.fraction.max() * 1.08
    for ax, (reg, rname) in zip(axes, REGIONS):
        for k, (_, cl) in enumerate(COND):
            for i, sp in enumerate(subs):
                v = 100 * L[(L.region == reg) & (L.subpopulation == sp) & (L.condition == cl)].fraction.values
                x = i + (k - 0.5) * w
                box(ax, v, x, w * 0.8, CONDITION_COLORS[cl], rng)
        for i, sp in enumerate(subs):
            q = T[(T.region == reg) & (T.subpopulation == sp)].q_bh.iloc[0]
            if stars(q):
                ax.text(i, ymax * 0.93, stars(q), ha="center", va="bottom", fontsize=7)
        ax.set_xticks(range(len(subs)), [LABEL.get(s, s) for s in subs], rotation=45, ha="right")
        ax.set_xlim(-0.6, len(subs) - 0.4); ax.set_ylim(0, ymax)
        ax.set_title(rname, fontsize=6.5, pad=2)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(f"% of {ct.lower()} (striatal grey matter)")
    axes[1].legend(handles=[Patch(facecolor=CONDITION_COLORS[cl], edgecolor="0.2", linewidth=0.4, label=cl)
                            for _, cl in COND], frameon=False, loc="upper right", handlelength=0.8, handletextpad=0.4, borderaxespad=0)
    fig.subplots_adjust(left=0.13, right=0.99, bottom=0.24, top=0.9, wspace=0.08)
    save_figure(fig, FIG / stem, bbox_inches=None)
    plt.close(fig)


def main():
    o = load()
    allF, allT = [], []
    for ct, stem, width in [("Astrocytes", "F71_fig2d_astro_gm_composition", 88),
                            ("Microglia", "F71_fig3d_micro_gm_composition", 70)]:
        L = fractions(o, ct)
        T = tests(L, ct)
        figure(L, T, ct, stem, width)
        allF.append(L.assign(cell_type=ct)); allT.append(T)
        print(T.round(4).to_string(), flush=True)
        print(ct, "cells per sample (median, min):", L.drop_duplicates(["donor", "region"]).n_celltype.median(),
              L.drop_duplicates(["donor", "region"]).n_celltype.min(), flush=True)
    pd.concat(allF).to_csv(OUT / "fractions_per_sample.csv", index=False)
    pd.concat(allT).to_csv(OUT / "summary_tests.csv", index=False)


if __name__ == "__main__":
    main()
