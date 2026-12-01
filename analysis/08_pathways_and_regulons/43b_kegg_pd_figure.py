"""Figure for the KEGG "Parkinson disease" comment (script 43 outputs).
F46  A  composition of the 249-gene KEGG set by functional block, with the median % of astrocytes / microglia expressing
        the genes of each block
     B  full KEGG PD score of every astrocyte and microglia subpopulation: mean score per PD donor x region sample
        (>= 10 nuclei of the subpopulation), box = median and IQR
     C  where the scores come from: for every subpopulation and block (and the full set without OXPHOS or without the
        dopamine synapse block), median over PD samples of the subpopulation score minus the mean score of all nuclei of
        its cell type in the same sample; *: AR1 / DAM / MH-HSP / AR2 / M1 donor-level paired Wilcoxon p < 0.05 (script 43)
     D  % of astrocytes and microglia expressing the dopamine-neuron and familial PD genes of the set
Outputs figures/43_kegg_pd/F46_kegg_pd.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, INK, MUTED, CMAP_DIV, POPULATION_COLORS, SUBTYPE_COLORS
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
IN = RESULTS / "43_kegg_pd"; FIG = FIGURES / "43_kegg_pd"
STATES = ["AR1", "AR2", "DAM", "MH_HSP", "M1"]
PC = {k: POPULATION_COLORS[k] for k in ("Astrocytes", "Microglia")}
POPS = ["Astrocytes", "Microglia"]


def lab(x):
    return x.replace("_", "-")


def subpop_tables():
    """Sample-level subpopulation scores (PD samples) and their difference from the cell-type mean of the same sample."""
    S = pd.read_csv(IN / "subpopulation_sample_scores.csv")
    S = S[S.Condition == "PD"].copy()
    w = S.assign(wm=S["mean"] * S["size"]).groupby(["population", "set", "unit"])[["wm", "size"]].sum()
    S = S.join((w.wm / w["size"]).rename("pop_mean"), on=["population", "set", "unit"])
    S["diff"] = S["mean"] - S["pop_mean"]
    return S


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    B = pd.read_csv(IN / "kegg_pd_blocks.csv"); G = pd.read_csv(IN / "gene_detection.csv")
    C = pd.read_csv(IN / "cell_level_d.csv"); D = pd.read_csv(IN / "donor_level_paired.csv")
    n = B.block.value_counts()
    order = n.index.tolist()
    S = subpop_tables()
    full = S[S.set == "KEGG PD (all)"]
    order_sp = {pop: full[full.population == pop].groupby("subpopulations")["mean"].median().sort_values(ascending=False).index.tolist()
                for pop in POPS}
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.15, 0.75], height_ratios=[1, 1.15], wspace=0.7, hspace=0.5)
    ax = fig.add_subplot(gs[0, 0]); y = np.arange(len(order))[::-1]
    ax.barh(y, n[order].values, color="#d9d9d9", edgecolor=MUTED, lw=0.4)
    for yi, b in zip(y, order):
        ax.text(n[b] + 2, yi, str(n[b]), va="center", fontsize=5.5, color=MUTED)
    ax.set_yticks(y); ax.set_yticklabels(order, fontsize=6); ax.set_xlabel("Genes in KEGG hsa05012 (n = 249)")
    ax2 = ax.twiny()
    med = G.groupby(["block", "population"]).pct_expressing.median().unstack()
    for pop, off in [("Astrocytes", 0.15), ("Microglia", -0.15)]:
        ax2.scatter(med.loc[order, pop], y + off, s=14, color=PC[pop], edgecolor=INK, lw=0.3, zorder=3, label=pop)
    ax2.set_xlim(0, 100); ax2.set_xlabel("Median % of nuclei expressing", fontsize=6, color=MUTED)
    ax2.tick_params(axis="x", labelsize=5.5, colors=MUTED)
    ax2.legend(frameon=False, fontsize=5.5, loc="lower right", handletextpad=0.1)

    # B: full score per subpopulation
    ax = fig.add_subplot(gs[0, 1:]); x0 = 0; ticks, labs = [], []
    rng = np.random.default_rng(0)
    for pop in POPS:
        for sp in order_sp[pop]:
            v = full[(full.population == pop) & (full.subpopulations == sp)]["mean"].values
            c = SUBTYPE_COLORS.get(sp, PC[pop])
            ax.boxplot(v, positions=[x0], widths=0.6, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor=c, edgecolor=INK, lw=0.5), medianprops=dict(color=INK, lw=0.8),
                       whiskerprops=dict(color=INK, lw=0.5), capprops=dict(color=INK, lw=0.5))
            ax.scatter(x0 + rng.uniform(-0.18, 0.18, len(v)), v, s=3, color=INK, alpha=0.5, lw=0, zorder=3)
            ticks.append(x0); labs.append(f"{lab(sp)}\n({len(v)})"); x0 += 1
        ax.text(x0 - len(order_sp[pop]) / 2 - 0.5, 1.02, pop, transform=ax.get_xaxis_transform(), ha="center", fontsize=6.5)
        x0 += 0.8
    ax.axhline(0, color=MUTED, lw=0.5, ls="--")
    ax.set_xticks(ticks); ax.set_xticklabels(labs, fontsize=5.5, rotation=90)
    ax.set_ylabel("KEGG PD score (mean per PD sample)")

    # C: block contributions per subpopulation
    ax = fig.add_subplot(gs[1, 0:2])
    rows = ["KEGG PD (all)", "KEGG PD without Oxidative phosphorylation", "KEGG PD without Dopamine synapse / neuron"] + order
    rlab = ["Full set", "Without OXPHOS", "Without dopamine synapse"] + order
    cols = [(pop, sp) for pop in POPS for sp in order_sp[pop]]
    M = np.array([[S[(S.set == r) & (S.population == p) & (S.subpopulations == sp)]["diff"].median() for p, sp in cols] for r in rows])
    P = D.set_index(["set", "state"])
    lim = np.nanmax(np.abs(M))
    im = ax.imshow(M, cmap=CMAP_DIV, vmin=-lim, vmax=lim, aspect="auto")
    for i, r in enumerate(rows):
        for j, (p, sp) in enumerate(cols):
            v = M[i, j]
            star = "*" if (r, sp) in P.index and P.loc[(r, sp), "p_wilcoxon"] < 0.05 and np.sign(P.loc[(r, sp), "median_diff"]) == np.sign(v) else ""
            ax.text(j, i, f"{100 * v:.1f}{star}", ha="center", va="center", fontsize=4.8, color="white" if abs(v) > 0.6 * lim else INK)
    ax.axhline(2.5, color=INK, lw=0.6); ax.axvline(len(order_sp["Astrocytes"]) - 0.5, color=INK, lw=0.6)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([lab(sp) for _, sp in cols], fontsize=6, rotation=40, ha="right")
    for t, (_, sp) in zip(ax.get_xticklabels(), cols):
        if sp in ("AR1", "DAM"):
            t.set_fontweight("bold")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(rlab, fontsize=6)
    ax.spines[:].set_visible(False); ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label("Score vs all nuclei of the cell type\n(median over PD samples, ×100 in cells)", fontsize=5.5); cb.ax.tick_params(labelsize=5)

    ax = fig.add_subplot(gs[1, 2])
    genes = (B[B.block == "Dopamine synapse / neuron"].gene.tolist() + B[B.block == "Familial PD genes"].gene.tolist())
    E = G.pivot_table(index="gene", columns="population", values="pct_expressing").reindex(genes).dropna(how="all")
    y = np.arange(len(E))[::-1]
    for pop, off in [("Astrocytes", 0.18), ("Microglia", -0.18)]:
        ax.barh(y + off, E[pop].values, height=0.36, color=PC[pop], edgecolor=INK, lw=0.2, label=pop)
    nd = (B.block == "Dopamine synapse / neuron").sum()
    ax.axhline(len(E) - nd - 0.5, color=MUTED, lw=0.5, ls="--")
    ax.text(101, len(E) - 1, "Dopamine\nsynapse", fontsize=5.5, color=MUTED, va="top", ha="right")
    ax.text(101, len(E) - nd - 1, "Familial PD", fontsize=5.5, color=MUTED, va="top", ha="right")
    ax.set_yticks(y); ax.set_yticklabels(E.index, fontsize=5.2, style="italic"); ax.set_xlim(0, 101)
    ax.set_xlabel("% of nuclei expressing")
    save_figure(fig, FIG / "F46_kegg_pd")


if __name__ == "__main__":
    main()
