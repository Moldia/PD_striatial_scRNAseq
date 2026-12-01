"""Fig. 4B (Xenium spatial donor groups by PD status and sex), 4E (snRNA-seq consensus classification) and 4F (snRNA-seq
subtype composition per donor x region sample, by consensus group).

4B: the 40 Xenium replicates (20 donors x caudate/putamen) of results/27_spatial_multipanel/replicates.csv
    (leiden 0/1/2/3 = Homeostatic 1/Reactive/Homeostatic 2/UPR-high), stacked by condition and by sex; numbers on the bars
    are replicates, donors in brackets. Condition tests are read from step 45 (Fisher on replicates, donor-level
    permutation, GEE with donor clusters). Sex: the same Fisher test and donor-level permutation (20,000) run here.
4E: donor x region units of step 03 with >= 30 astrocytes; AR1 and AR2 fraction of astrocytes (square-root axes), colour =
    final consensus group, filled = all voting schemes agree, open = at least one scheme disagrees.
4F: astrocyte, microglia, oligodendrocyte and OPC subtype fractions per unit (classified units only), ordered by group and then by the AR1
    (UPR) or AR2 (Reactive/Homeostatic) fraction; sample codes (donor code + C/P) under the bars at LABEL_FS pt (about
    1 mm per bar; Sergio, 2026-10-31: include names), also in results/53_fig4bef/fig4f_unit_order.csv.
Outputs figures/53_fig4bef/F57_fig4b_spatial_groups, F58_fig4e_consensus, F59_fig4f_composition (PDF + PNG),
results/53_fig4bef/*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, load_cell_obs, load_metadata, anon_unit
from style import (apply_style, save_figure, GROUP_COLORS, CONDITION_COLORS, SPATIAL_GROUP_COLORS, SUBTYPE_COLORS,
                   INK, MUTED, GRID)

OUT = RESULTS / "53_fig4bef"
FIG = FIGURES / "53_fig4bef"
MM = 1 / 25.4
FS = 6
SPATIAL = ["Homeostatic 1", "Homeostatic 2", "Reactive", "UPR-high"]
SPATIAL_SHORT = {"Homeostatic 1": "Hom. 1", "Homeostatic 2": "Hom. 2", "Reactive": "Reactive", "UPR-high": "UPR-high"}
SPATIAL_COLOR = {"Homeostatic 1": SPATIAL_GROUP_COLORS["Homeostatic (leiden 1)"], "Reactive": SPATIAL_GROUP_COLORS["Reactive"],
                 "Homeostatic 2": SPATIAL_GROUP_COLORS["Homeostatic (leiden 2)"], "UPR-high": SPATIAL_GROUP_COLORS["UPR-high"]}
SEX_COLORS = {"F": "#c9b8d8", "M": "#6c5a86"}
# consensus groups: step-03 label "Other" is shown as "Homeostatic"
GROUPS = ["UPR", "Reactive", "Other", "Borderline"]
GROUP_LABEL = {"UPR": "UPR", "Reactive": "Reactive", "Other": "Homeostatic", "Borderline": "Borderline"}
GC = {"UPR": GROUP_COLORS["UPR"], "Reactive": GROUP_COLORS["Reactive"], "Other": GROUP_COLORS["Other"],
      "Borderline": GROUP_COLORS["Borderline"]}
SUBTYPES = {"Astrocytes": ["A0", "AR1", "AR2", "WMAs", "ARPs", "SVZCs"], "Microglia": ["MH", "MH_HSP", "M1", "DAM"],
            "Oligodendrocytes": ["MOL-A", "MOL-B", "MOL-F", "MOL-G", "PDAO-1", "PDAO-2", "PDAO-3", "immOL-A", "immOL-B",
                                 "immOL-C"],
            "OPCs": ["OPCs-A", "OPCs-C", "OPCs-D", "PDAOPCs", "COPs"]}
POP_LABEL = {"Astrocytes": "Astro.", "Microglia": "Micro.", "Oligodendrocytes": "Oligo.", "OPCs": "OPCs"}
N_PERM = 20000
LABEL_FS = 2.8   # sample codes under the 4F bars


def text_color(col):
    """Dark text on light fills, white text on dark fills."""
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(col)
    return INK if 0.299 * r + 0.587 * g + 0.114 * b > 0.55 else "white"


def light(col, f=0.55):
    """Lighter shade (mixed with white)."""
    from matplotlib.colors import to_rgb
    return tuple(1 - (1 - c) * f for c in to_rgb(col))


def style_ax(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.5)
    ax.tick_params(labelsize=FS - 0.5, length=2, width=0.5, pad=1)


# ---- 4B ---------------------------------------------------------------------------------------------------------------
def sex_test(r):
    """PD-associated (Reactive or UPR-high) vs Homeostatic by sex: Fisher on replicates, donor-level permutation of sex."""
    r = r.assign(assoc=r.spatial_group.isin(["Reactive", "UPR-high"]))
    tab = pd.crosstab(r.sex == "F", r.assoc).reindex(index=[True, False], columns=[True, False], fill_value=0)
    odds, p = stats.fisher_exact(tab.values)
    donors = r.drop_duplicates("sample").set_index("sample")["sex"]
    rng = np.random.default_rng(0)

    def stat(sex_by_donor):
        s = r["sample"].map(sex_by_donor)
        return abs(r.loc[s == "F", "assoc"].mean() - r.loc[s == "M", "assoc"].mean())

    obs = stat(donors)
    perm = np.array([stat(pd.Series(rng.permutation(donors.values), index=donors.index)) for _ in range(N_PERM)])
    p_perm = (1 + (perm >= obs - 1e-12).sum()) / (N_PERM + 1)
    return dict(test="PD-associated vs Homeostatic, female vs male", OR=odds, p_fisher=p, p_donor_perm=p_perm,
                F_assoc=int(tab.loc[True, True]), F_total=int(tab.loc[True].sum()),
                M_assoc=int(tab.loc[False, True]), M_total=int(tab.loc[False].sum()))


def fig4b(r, T, S):
    fig, axes = plt.subplots(1, 2, figsize=(44 * MM, 48 * MM), sharey=True)
    for ax, (col, levels, colors, title) in zip(axes, [
            ("condition", ["Control", "PD"], CONDITION_COLORS, "PD status"),
            ("sex", ["F", "M"], SEX_COLORS, "Sex")]):
        x = np.arange(len(SPATIAL))
        bottom = np.zeros(len(SPATIAL))
        for lev in levels:
            sub = r[r[col] == lev]
            n = sub.spatial_group.value_counts().reindex(SPATIAL, fill_value=0).values
            d = sub.groupby("spatial_group")["sample"].nunique().reindex(SPATIAL, fill_value=0).values
            ax.bar(x, n, bottom=bottom, color=colors[lev], width=0.72, lw=0)
            for i in range(len(SPATIAL)):
                if n[i]:
                    ax.text(x[i], bottom[i] + n[i] / 2, f"{n[i]}\n({d[i]})", fontsize=FS - 1.5, ha="center",
                            va="center", color=text_color(colors[lev]), linespacing=0.85)
            bottom += n
        ax.set_xticks(x)
        for i, g in enumerate(SPATIAL):   # group colour key under each bar
            ax.add_patch(plt.Rectangle((i - 0.36, -1.3), 0.72, 0.8, color=SPATIAL_COLOR[g], clip_on=False, lw=0))
        ax.set_ylim(0, 13.5)
        ax.set_yticks([0, 5, 10])
        style_ax(ax)
        ax.set_xticklabels([SPATIAL_SHORT[g] for g in SPATIAL], fontsize=FS - 0.5)
        ax.tick_params(axis="x", labelrotation=55, pad=5, length=0)
        for t in ax.get_xticklabels():
            t.set_ha("right"); t.set_rotation_mode("anchor")
        ax.set_title(title, fontsize=FS, color=INK, pad=11)
        ax.legend(handles=[Patch(color=colors[l], label={"F": "female", "M": "male"}.get(l, l)) for l in levels],
                  fontsize=FS - 1, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.98), ncol=2,
                  handlelength=0.7, handletextpad=0.25, columnspacing=0.6, borderaxespad=0)
    axes[0].set_ylabel("Xenium samples (donors)", fontsize=FS, labelpad=1)
    t = T.set_index("test")
    g = t.loc["PD-associated (UPR-high or Reactive) vs rest (Fisher)"]
    fig.text(0.02, 0.012,
             f"Reactive or UPR-high vs Hom.: PD OR {g['stat']:.1f},\ndonor-level p = {g['p_donor_perm']:.2f}; "
             f"female OR {S['OR']:.1f}, p = {S['p_donor_perm']:.2f}",
             fontsize=FS - 1.5, color=MUTED, ha="left", va="bottom")
    fig.subplots_adjust(left=0.15, right=0.99, bottom=0.33, top=0.84, wspace=0.12)
    return fig


# ---- 4E ---------------------------------------------------------------------------------------------------------------
def fig4e(U):
    u = U[U.final_group.isin(GROUPS)]
    fig, ax = plt.subplots(figsize=(62 * MM, 56 * MM))
    f = np.sqrt
    votes = (u.agreement * u.n_votes).round().astype(int)
    for g in ["Other", "Borderline", "Reactive", "UPR"]:
        for k in (7, 6, 5, 4, 3):
            s_ = u[(u.final_group == g) & (votes == k)]
            if not len(s_):
                continue
            if k == 7:
                kw = dict(color=GC[g], edgecolor="white", lw=0.3)
            elif k == 6:
                kw = dict(facecolor=light(GC[g]), edgecolor=GC[g], lw=0.6)
            else:
                kw = dict(facecolor="white", edgecolor=GC[g], lw=0.8)
            ax.scatter(f(s_.f_AR1), f(s_.f_AR2), s=11, zorder=3, **kw)
    ticks = [0, 0.05, 0.1, 0.25, 0.5, 0.75]
    for setter in (ax.set_xticks, ax.set_yticks):
        setter(f(ticks))
    ax.set_xticklabels([f"{t:g}" for t in ticks]); ax.set_yticklabels([f"{t:g}" for t in ticks])
    ax.axvline(f(0.10), color=GRID, lw=0.6, ls="--", zorder=1)
    ax.axhline(f(0.10), color=GRID, lw=0.6, ls="--", zorder=1)
    ax.set_xlabel("AR1 fraction of astrocytes", fontsize=FS, labelpad=1)
    ax.set_ylabel("AR2 fraction of astrocytes", fontsize=FS, labelpad=1)
    style_ax(ax)
    n = u.final_group.value_counts()
    h = [Line2D([], [], ls="none", marker="o", ms=3.4, color=GC[g], mec="white", mew=0.3,
                label=f"{GROUP_LABEL[g]} ({n.get(g, 0)})") for g in GROUPS]
    h += [Line2D([], [], ls="none", marker="o", ms=3.4, color=MUTED, mec="white", mew=0.3, label="7/7 schemes agree"),
          Line2D([], [], ls="none", marker="o", ms=3.4, mfc=light(MUTED), mec=MUTED, mew=0.6, label="6/7"),
          Line2D([], [], ls="none", marker="o", ms=3.4, mfc="white", mec=MUTED, mew=0.8, label="≤ 5/7")]
    ax.legend(handles=h, fontsize=FS - 1, frameon=False, loc="upper right", handletextpad=0.2, borderaxespad=0.1,
              labelspacing=0.25)
    n_un = int((U.final_group == "Unclassified").sum())
    ax.set_title(f"snRNA-seq, {len(u)} donor × region samples\n({n_un} with < 30 astrocytes not shown)",
                 fontsize=FS - 1, color=INK, pad=2, linespacing=1.0)
    fig.subplots_adjust(left=0.15, right=0.98, bottom=0.14, top=0.88)
    return fig


# ---- 4F ---------------------------------------------------------------------------------------------------------------
def fig4f(U, obs):
    u = U[U.final_group.isin(GROUPS)].copy()
    comp = {}
    for pop, subs in SUBTYPES.items():
        g = obs[(obs.population == pop) & obs.unit.isin(u.index)]
        c = pd.crosstab(g.unit, g.subpopulations).reindex(index=u.index, columns=subs, fill_value=0)
        comp[pop] = c.div(c.sum(axis=1).replace(0, np.nan), axis=0)
    key = np.where(u.final_group == "UPR", u.f_AR1, u.f_AR2)
    u["order_key"] = key
    u["group_rank"] = u.final_group.map({g: i for i, g in enumerate(GROUPS)})
    u = u.sort_values(["group_rank", "order_key"], ascending=[True, False])
    pd.DataFrame({"position": np.arange(1, len(u) + 1), "unit": [anon_unit(x) for x in u.index],
                  "group": u.final_group.map(GROUP_LABEL).values, "condition": u.Condition.values}).to_csv(
        OUT / "fig4f_unit_order.csv", index=False)

    fig = plt.figure(figsize=(119 * MM, 64 * MM))
    gs = fig.add_gridspec(2 + len(SUBTYPES), 2, height_ratios=[0.12, 0.09] + [1] * len(SUBTYPES),
                          width_ratios=[1, 0.21], hspace=0.2, wspace=0.02,
                          left=0.065, right=0.995, top=0.92, bottom=0.065)
    x = np.arange(len(u))
    axg = fig.add_subplot(gs[0, 0]); axc = fig.add_subplot(gs[1, 0])
    axg.bar(x, 1, width=1, color=u.final_group.map(GC).values, lw=0)
    axc.bar(x, 1, width=1, color=u.Condition.map(CONDITION_COLORS).values, lw=0)
    for a, lab in [(axg, "group"), (axc, "PD")]:
        a.set_xlim(-0.5, len(u) - 0.5); a.set_ylim(0, 1); a.axis("off")
        a.text(-1.2, 0.5, lab, fontsize=FS - 1, ha="right", va="center", color=INK)
    # group names above the strip
    for g in GROUPS:
        idx = np.where(u.final_group.values == g)[0]
        if len(idx):
            axg.text(idx.mean(), 1.5, f"{GROUP_LABEL[g]} ({len(idx)})", fontsize=FS - 0.5, ha="center",
                     va="bottom", color=INK, clip_on=False)
    for row, pop in enumerate(SUBTYPES):
        ax = fig.add_subplot(gs[2 + row, 0])
        c = comp[pop].loc[u.index].fillna(0).values
        bottom = np.zeros(len(u))
        for j, sname in enumerate(SUBTYPES[pop]):
            ax.bar(x, c[:, j], bottom=bottom, width=1, color=SUBTYPE_COLORS[sname], lw=0)
            bottom += c[:, j]
        bounds = np.cumsum([(u.final_group == g).sum() for g in GROUPS])[:-1]
        for b in bounds:
            ax.axvline(b - 0.5, color="white", lw=0.8)
        ax.set_xlim(-0.5, len(u) - 0.5); ax.set_ylim(0, 1)
        ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "", "1"]); ax.set_xticks([])
        ax.set_ylabel(POP_LABEL[pop], fontsize=FS, labelpad=1)
        style_ax(ax); ax.spines["bottom"].set_visible(False)
        if row == len(SUBTYPES) - 1:
            codes = [anon_unit(x).replace("_Caudate", "C").replace("_Putamen", "P") for x in u.index]
            ax.set_xticks(x)
            ax.set_xticklabels(codes, rotation=90, fontsize=LABEL_FS, color=INK)
            ax.tick_params(axis="x", length=0, pad=0.8)
        lax = fig.add_subplot(gs[2 + row, 1]); lax.axis("off")
        hs = [Patch(color=SUBTYPE_COLORS[s], label=s.replace("_", "-")) for s in SUBTYPES[pop]]
        lax.legend(handles=hs, fontsize=FS - 1, frameon=False, loc="center left", handlelength=0.7, handletextpad=0.25,
                   labelspacing=0.05, borderaxespad=0, ncol=2 if len(hs) > 4 else 1, columnspacing=0.5)
    for b in np.cumsum([(u.final_group == g).sum() for g in GROUPS])[:-1]:
        axg.axvline(b - 0.5, color="white", lw=0.8); axc.axvline(b - 0.5, color="white", lw=0.8)
    return fig


def main():
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
    meta = load_metadata(cohort_only=False)
    r = pd.read_csv(RESULTS / "27_spatial_multipanel" / "replicates.csv")
    r["sample"] = r["sample"].astype(str)
    r["sex"] = r["sample"].map(meta["sex"])
    T = pd.read_csv(RESULTS / "45_spatial_enrichment" / "tests.csv")
    S = sex_test(r)
    pd.DataFrame([S]).to_csv(OUT / "fig4b_sex_test.csv", index=False)
    print(S, flush=True)
    save_figure(fig4b(r, T, S), FIG / "F57_fig4b_spatial_groups", bbox_inches=None)

    U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    save_figure(fig4e(U), FIG / "F58_fig4e_consensus", bbox_inches=None)
    obs = load_cell_obs()
    save_figure(fig4f(U, obs), FIG / "F59_fig4f_composition", bbox_inches=None)
    print("done", flush=True)


if __name__ == "__main__":
    main()
