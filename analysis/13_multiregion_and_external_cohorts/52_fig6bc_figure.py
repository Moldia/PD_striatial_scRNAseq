"""Fig. 6B (subtype composition across LBD Braak stage) and Fig. 6C (multi-region atlas schematic).

6B redraws old Fig. 5A with LBD Braak (step 19 method): per donor x region CLR of subtype counts within each population
(units with >= 20 nuclei, pseudocount 0.5), averaged over the two regions per donor, mean +/- s.e.m. per LBD Braak stage
(stages with >= 2 donors). Spearman of donor CLR vs stage and BH are read from step 19 (region 'Both' = regions
averaged per donor, BH across all subtypes of every population).
6C: this study (caudate, putamen) and the five regions of the Fullard et al. 2024 multi-region atlas, with donor and
donor x region unit counts from results/16_module_consistency (the units the modules were tested on).
Outputs results/52_fig6bc/*.csv, figures/52_fig6bc/F55_fig6b_braak_clr.pdf|png, F56_fig6c_multiregion_schematic.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, load_cell_obs, load_metadata
from style import apply_style, save_figure, SUBTYPE_COLORS, REGION_COLORS_FULLARD, INK, MUTED, GRID

OUT = RESULTS / "52_fig6bc"
FIG = FIGURES / "52_fig6bc"
MM = 1 / 25.4
FS = 6
PSEUDO, MIN_NUCLEI, MIN_DONORS, SOLID_DONORS = 0.5, 20, 2, 5
PANELS = [("Astrocytes", ["A0", "AR1", "AR2"]),
          ("Microglia", ["MH", "MH_HSP", "M1", "DAM"]),
          ("Oligodendrocytes", ["MOL-A", "MOL-F", "PDAO-1", "PDAO-2"]),
          ("OPCs", ["OPCs-A", "PDAOPCs"])]
STRIATUM_COLORS = {"Caudate": "#8fb3d9", "Putamen": "#2f5f8f"}
FULLARD_ORDER = ["dorsal motor nucleus of vagus nerve", "medial globus pallidus", "primary motor cortex",
                 "prefrontal cortex", "primary visual cortex"]
FULLARD_LONG = {"dorsal motor nucleus of vagus nerve": "dorsal motor n. vagus", "medial globus pallidus": "globus pallidus",
                "primary motor cortex": "motor cortex", "prefrontal cortex": "prefrontal cortex",
                "primary visual cortex": "visual cortex"}
FULLARD_SHORT = {"dorsal motor nucleus of vagus nerve": "DMNX", "medial globus pallidus": "GPi",
                 "primary motor cortex": "M1", "prefrontal cortex": "PFC", "primary visual cortex": "V1"}


def dark(col, f=0.72):
    """Darker shade of a subtype colour, so that light colours stay readable as text."""
    from matplotlib.colors import to_rgb
    return tuple(c * f for c in to_rgb(col))


def label(s):
    return s.replace("_", "-")


def donor_clr(obs, meta):
    """Donor-level CLR (mean of the donor's regions) per population, with LBD Braak stage."""
    out = {}
    for pop, _ in PANELS:
        g = obs[obs.population == pop]
        cnt = pd.crosstab(g["unit"], g["subpopulations"])
        cnt = cnt[cnt.sum(axis=1) >= MIN_NUCLEI]
        lg = np.log(cnt + PSEUDO)
        z = lg.sub(lg.mean(axis=1), axis=0)
        z["Subject"] = g.drop_duplicates("unit").set_index("unit").loc[z.index, "Subject"].values
        d = z.groupby("Subject").mean()
        d["stage"] = d.index.map(meta["lbd_braak"])
        d["condition"] = d.index.map(meta["condition"])
        out[pop] = d.dropna(subset=["stage"])
    return out


def stats_table(D):
    """Donor-level Spearman of step 19 (both regions averaged per donor; BH across all subtypes of every population)."""
    R = pd.read_csv(RESULTS / "19_braak" / "composition_vs_stage_spearman.csv")
    R = R[(R.stage_column == "lbd_braak") & (R.region == "Both")]
    T = R.rename(columns={"q_bh_within_column_region": "q_bh"})[["population", "subpopulation", "n_donors", "rho", "p", "q_bh"]]
    return T[T.population.isin(D)].reset_index(drop=True)


def fig6b(D, T):
    fig, axes = plt.subplots(1, 4, figsize=(121 * MM, 44 * MM))
    for ax, (pop, subs) in zip(axes, PANELS):
        d = D[pop]
        n = d["stage"].value_counts()
        stages = sorted(n[n >= MIN_DONORS].index)
        x = np.arange(len(stages))
        ends = []
        for sub in subs:
            g = d[d.stage.isin(stages)].groupby("stage")[sub]
            m, se = g.mean().reindex(stages).values, g.sem().reindex(stages).values
            col = SUBTYPE_COLORS[sub]
            # stages with few donors (< SOLID_DONORS) drawn dashed with open markers
            solid = np.array([n[s] >= SOLID_DONORS for s in stages])
            k = int(solid.sum())
            ax.fill_between(x[:k], (m - se)[:k], (m + se)[:k], color=col, alpha=0.22, lw=0)
            ax.plot(x[:k], m[:k], color=col, lw=1.1, marker="o", ms=2.4, mec="white", mew=0.3)
            if k < len(x):
                ax.plot(x[k - 1:], m[k - 1:], color=col, lw=0.8, ls=(0, (2, 1.2)))
                ax.plot(x[k:], m[k:], ls="none", marker="o", ms=2.4, mfc="white", mec=col, mew=0.7)
            q = T.set_index(["population", "subpopulation"]).loc[(pop, sub), "q_bh"]
            ends.append([m[-1], label(sub) + ("*" if q < 0.05 else ""), dark(col)])
        # end labels, nudged apart so they do not overlap
        ends.sort(key=lambda e: e[0])
        lo, hi = ax.get_ylim()
        gap = (hi - lo) * 0.085
        for i in range(1, len(ends)):
            ends[i][0] = max(ends[i][0], ends[i - 1][0] + gap)
        for y, t, col in ends:
            ax.text(x[-1] + 0.18, y, t, fontsize=FS - 0.5, color=col, va="center", ha="left", fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels([f"{int(s)}\n{int(n[s])}" for s in stages], fontsize=FS - 0.5)
        ax.set_xlim(-0.25, x[-1] + 1.6)
        ax.tick_params(labelsize=FS - 0.5, length=2, pad=1)
        ax.set_title(pop, fontsize=FS, color=INK, pad=2)
        ax.set_xlabel("LBD Braak stage", fontsize=FS, labelpad=1)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_linewidth(0.5)
    axes[0].set_ylabel("subtype share (CLR)", fontsize=FS, labelpad=1)
    axes[0].text(-0.04, -0.155, "donors", transform=axes[0].transAxes, fontsize=FS - 0.5, color=MUTED, ha="right",
                 va="center")
    fig.subplots_adjust(left=0.065, right=0.95, bottom=0.27, top=0.9, wspace=0.5)
    return fig


def fig6c(obs, meta):
    u = pd.read_csv(RESULTS / "16_module_consistency" / "fullard2024_multiregion__unit_scores.csv")
    u = u[u.celltype == "Astrocytes"].drop_duplicates("unit")
    u["donor"] = u["unit"].str.split("|").str[0]
    fu = u.groupby(["region", "condition"]).unit.nunique().unstack().reindex(FULLARD_ORDER)
    fd = u.groupby("condition").donor.nunique()
    su = obs.drop_duplicates("unit")
    sd = su.drop_duplicates("Subject").Subject.map(meta["condition"]).value_counts()
    fig = plt.figure(figsize=(50 * MM, 38 * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 50); ax.set_ylim(0, 38); ax.axis("off")

    def box(x, y, w, h, title, sub):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc="white", ec=GRID, lw=0.6))
        ax.text(x + 1.2, y + h - 1.6, title, fontsize=FS, color=INK, fontweight="bold", va="top")
        ax.text(x + 1.2, y + h - 4.4, sub, fontsize=FS - 1.5, color=MUTED, va="top")

    # this study
    box(0.5, 0.5, 16, 37, "This study", f"striatum\nsnRNA-seq\n{sd.get('PD', 0)} PD, {sd.get('Control', 0)} ctrl")
    for i, r in enumerate(["Caudate", "Putamen"]):
        y = 23.6 - i * 3.0
        ax.scatter(2.4, y, s=14, color=STRIATUM_COLORS[r], lw=0)
        ax.text(3.8, y, r.lower(), fontsize=FS - 1, color=INK, va="center")
    ax.plot([2, 15], [14.5, 14.5], color=GRID, lw=0.5)
    ax.text(8.5, 13.0, "UPR and\nReactive modules\n(astrocytes,\nmicroglia)", fontsize=FS - 1.5, color=INK,
            ha="center", va="top")
    ax.annotate("", xy=(20.3, 19.0), xytext=(16.7, 19.0),
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6, mutation_scale=5))
    # Fullard et al. 2024
    box(20.5, 0.5, 29, 37, "Fullard et al. 2024",
        f"multi-region atlas, snRNA-seq\n{fd.get('PD', 0)} PD, {fd.get('Control', 0)} ctrl donors")
    ax.text(43.5, 27.4, "units\nPD / ctrl", fontsize=FS - 1.5, color=MUTED, ha="center", va="center")
    for i, r in enumerate(FULLARD_ORDER):
        y = 23.0 - i * 4.6
        ax.scatter(22.6, y, s=16, color=REGION_COLORS_FULLARD[r], lw=0)
        ax.text(24.0, y + 0.8, FULLARD_SHORT[r], fontsize=FS - 0.5, color=INK, va="center", fontweight="bold")
        ax.text(24.0, y - 1.2, FULLARD_LONG[r], fontsize=FS - 2.2, color=MUTED, va="center")
        ax.text(43.5, y, f"{int(fu.loc[r, 'PD'])} / {int(fu.loc[r, 'Control'])}", fontsize=FS - 1, color=INK,
                ha="center", va="center")
    counts = pd.DataFrame({"PD_units": fu["PD"], "Control_units": fu["Control"]})
    counts.loc["donors"] = [fd.get("PD", 0), fd.get("Control", 0)]
    counts.loc["this_study_donors"] = [sd.get("PD", 0), sd.get("Control", 0)]
    counts.to_csv(OUT / "fig6c_counts.csv")
    return fig


def main():
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
    obs = load_cell_obs()
    meta = load_metadata()
    D = donor_clr(obs, meta)
    T = stats_table(D)
    T.to_csv(OUT / "fig6b_donor_spearman.csv", index=False)
    pd.concat([d.assign(population=p) for p, d in D.items()]).to_csv(OUT / "fig6b_donor_clr.csv")
    stage0 = D["Astrocytes"]
    print("stage-0 donors by condition:", stage0[stage0.stage == 0].condition.value_counts().to_dict(), flush=True)
    print(T[T.subpopulation.isin(sum([s for _, s in PANELS], []))].round(3).to_string(), flush=True)
    save_figure(fig6b(D, T), FIG / "F55_fig6b_braak_clr", bbox_inches=None)
    save_figure(fig6c(obs, meta), FIG / "F56_fig6c_multiregion_schematic", bbox_inches=None)
    print("done", flush=True)


if __name__ == "__main__":
    main()
