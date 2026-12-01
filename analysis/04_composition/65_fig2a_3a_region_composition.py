"""Fig. 2A (right) and Fig. 3A: astrocyte / microglia subpopulation composition by region in the snRNA-seq data.

The original panel was a bar plot of the pooled subtype proportions per region (all nuclei of a region pooled, no
per-sample information). the journal does not accept bar graphs for statistics, so it is redrawn as box plots of
the per-sample fractions:
  - unit = snRNA-seq sample (donor x region); samples with >= 20 nuclei of the cell type (as step 08)
  - fraction of each subpopulation within the cell type
  - horizontal box plots (one row per subpopulation): centre line = median, box = 25th-75th percentiles, whiskers = the most extreme samples within 1.5 x IQR of the
    box; dots = all individual samples
  - test: Wilcoxon signed-rank (two-sided) on the CLR-transformed fractions (pseudocount 0.5 nucleus), putamen vs caudate,
    paired by donor (donors with both regions), BH within cell type
Outputs figures/65_fig2a_3a_region/F72_fig2a_astro_region_composition, F72_fig3a_micro_region_composition (.pdf/.png);
results/65_fig2a_3a_region/{fractions_per_sample,summary_tests}.csv (donor codes only).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, GLIA_OBS, anon, bh
from style import apply_style, save_figure
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

OUT = RESULTS / "65_fig2a_3a_region"; FIG = FIGURES / "65_fig2a_3a_region"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
SUBS = {"Astrocytes": ["A0", "AR1", "AR2", "WMAs", "ARPs", "SVZCs"], "Microglia": ["MH", "MH_HSP", "M1", "DAM"]}
LABEL = {"MH_HSP": "MH-HSP"}
REGIONS = ["Putamen", "Caudate"]
REGION_COLORS = {"Caudate": "#8fb3d9", "Putamen": "#2f5f8f"}   # as Fig. 1 (steps 48-50)
MIN_NUCLEI = 20
MM = 1 / 25.4
apply_style(**{"font__size": 6, "axes__linewidth": 0.5, "xtick__major__width": 0.5, "ytick__major__width": 0.5,
               "xtick__major__size": 2, "ytick__major__size": 2})


def fractions(g, ct):
    s = g[g.population == ct]
    n = pd.crosstab([s.Subject, s.Region], s.subpopulations).reindex(columns=SUBS[ct], fill_value=0)
    n = n[n.sum(1) >= MIN_NUCLEI]
    f = n.div(n.sum(1), axis=0)
    clr = np.log(n + 0.5); clr = clr.sub(clr.mean(1), axis=0)
    L = (f.stack().rename("fraction").to_frame().join(clr.stack().rename("clr")).join(n.stack().rename("n_nuclei"))
         .join(n.sum(1).rename("n_celltype")).reset_index())
    L["donor"] = L.Subject.astype(str).map(anon)
    cond = s.groupby("Subject").Condition.first()
    L["condition"] = L.Subject.map(cond)
    return L.drop(columns="Subject").rename(columns={"Region": "region", "subpopulations": "subpopulation"})


def tests(L, ct):
    rows = []
    for sp in SUBS[ct]:
        w = L[L.subpopulation == sp].pivot(index="donor", columns="region", values="clr").dropna()
        fr = L[L.subpopulation == sp]
        p = wilcoxon(w.Putamen, w.Caudate, alternative="two-sided").pvalue
        r = dict(cell_type=ct, subpopulation=LABEL.get(sp, sp), n_paired_donors=len(w))
        for reg in REGIONS:
            v = fr[fr.region == reg].fraction
            r.update({f"n_{reg}": len(v), f"median_{reg}": v.median(), f"q1_{reg}": v.quantile(.25),
                      f"q3_{reg}": v.quantile(.75)})
        r["wilcoxon_p"] = p
        rows.append(r)
    T = pd.DataFrame(rows)
    T["q_bh"] = bh(T.wilcoxon_p.values)
    return T


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def figure(L, T, ct, stem, width):
    """Horizontal box plots: one row per subpopulation (first at the top), putamen above caudate."""
    subs = SUBS[ct]
    height = 14 + 7 * len(subs)
    fig, ax = plt.subplots(figsize=(width * MM, height * MM))
    rng = np.random.default_rng(0)
    w = 0.38
    xmax = 100 * L.fraction.max() * 1.1
    for k, reg in enumerate(REGIONS):
        for i, sp in enumerate(subs):
            v = 100 * L[(L.region == reg) & (L.subpopulation == sp)].fraction.values
            y = i + (k - 0.5) * w
            ax.boxplot([v], positions=[y], widths=w * 0.8, whis=1.5, showfliers=False, patch_artist=True, vert=False,
                       manage_ticks=False, boxprops=dict(facecolor=REGION_COLORS[reg], edgecolor="0.2", linewidth=0.5),
                       medianprops=dict(color="0.1" if reg == "Caudate" else "white", linewidth=0.8),
                       whiskerprops=dict(color="0.2", linewidth=0.5), capprops=dict(color="0.2", linewidth=0.5),
                       zorder=2)
            ax.scatter(v, y + rng.uniform(-w * 0.24, w * 0.24, len(v)), s=1.6, color="0.15", linewidths=0, zorder=3)
    for i, sp in enumerate(subs):
        q = T[T.subpopulation == LABEL.get(sp, sp)].q_bh.iloc[0]
        if stars(q):
            ax.text(xmax * 0.97, i, stars(q), ha="right", va="center", fontsize=7)
    ax.set_yticks(range(len(subs)), [LABEL.get(s, s) for s in subs])
    ax.set_ylim(len(subs) - 0.4, -0.6); ax.set_xlim(0, xmax)
    ax.set_xlabel(f"% of {ct.lower()} per sample")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(facecolor=REGION_COLORS[r], edgecolor="0.2", linewidth=0.4, label=r) for r in REGIONS],
              frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handlelength=0.8,
              handletextpad=0.4, columnspacing=1.0, borderaxespad=0.2)
    fig.subplots_adjust(left=0.2, right=0.97, bottom=9 / height, top=1 - 6 / height)
    save_figure(fig, FIG / stem, bbox_inches=None)
    plt.close(fig)


def main():
    g = pd.read_csv(GLIA_OBS, usecols=["Condition", "Region", "Subject", "subpopulations", "population"])
    allF, allT = [], []
    for ct, stem, width in [("Astrocytes", "F72_fig2a_astro_region_composition", 55),
                            ("Microglia", "F72_fig3a_micro_region_composition", 55)]:
        L = fractions(g, ct)
        T = tests(L, ct)
        figure(L, T, ct, stem, width)
        L["subpopulation"] = L.subpopulation.map(lambda s: LABEL.get(s, s))
        allF.append(L.assign(cell_type=ct)); allT.append(T)
        print(T.round(4).to_string(), flush=True)
        u = L.drop_duplicates(["donor", "region"])
        print(ct, "samples per region:", u.region.value_counts().to_dict(), "nuclei/sample median, min:",
              u.n_celltype.median(), u.n_celltype.min(), flush=True)
    pd.concat(allF).to_csv(OUT / "fractions_per_sample.csv", index=False)
    pd.concat(allT).to_csv(OUT / "summary_tests.csv", index=False)


if __name__ == "__main__":
    main()
