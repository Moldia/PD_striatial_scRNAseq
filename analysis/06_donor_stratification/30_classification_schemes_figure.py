"""Response Figure 14 (R1.13), new panels: PD enrichment of each programme separately and a schematic of the
classification schemes. Reads only step-03 tables (no recomputation).

F33_pd_enrichment_by_group   odds ratio PD vs control of UPR vs Other and of Reactive vs Other (each group tested on
                             its own; units of the other programme and Mixed units left out), per scheme and per
                             sensitivity subset, as F03 but split by programme.
F34_classification_schemes   one mini-panel per scheme drawn on the real donor x region units: the quantity used,
                             the threshold(s) and the rule; last panel = how the consensus is formed.
Outputs: figures/30_classification/F33_*, F34_* (PDF + PNG), results/03_classification/pd_enrichment_by_group.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, GROUP_COLORS as GC, CONDITION_COLORS as CC, INK, MUTED, GRID, heatmap

apply_style(font__size=7, axes__titlesize=7, axes__labelsize=7, xtick__labelsize=6, ytick__labelsize=6)
FIG = FIGURES / "30_classification"
IN = RESULTS / "03_classification"
U = pd.read_csv(IN / "unit_classification_all_schemes.csv", index_col=0)
T = pd.read_csv(IN / "thresholds_used.csv", index_col=0)["value"]
T0, MIN_ASTRO = 0.10, 30
SCHEMES = ["S0_original", "S1_grid_modal", "S2_order_free", "S3a_ctrl90", "S3b_gmm", "S4_binomial",
           "S5_scores_astro", "S5b_scores_astro_m22", "S5c_scores_micro", "S6_multicellular", "S8_bootstrap",
           "final_group"]
FLAGS = {"− incidental-LBD controls": "flag_incidental_lbd_control", "− DBS/pallidotomy": "flag_dbs_or_pallidotomy",
         "− infection/sepsis": "flag_infection_sepsis", "− age <60": "flag_age_lt60"}


def or_ci(a, b, c, d):
    """odds ratio with Woolf 95% CI (Haldane +0.5), as in 10_report_figures.py."""
    a, b, c, d = [x + 0.5 for x in (a, b, c, d)]
    lor = np.log(a * d / (b * c)); se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return np.exp(lor), np.exp(lor - 1.96 * se), np.exp(lor + 1.96 * se)


# F33 PD enrichment per programme --------------------------------------------------------------------------------
def enrichment_table():
    subsets = [(s.replace("_", " "), U, s, "scheme") for s in SCHEMES]
    subsets += [(lab, U[~U[f].astype(bool)], "final_group", "sensitivity") for lab, f in FLAGS.items()]
    subsets += [("− any flag", U[~U[list(FLAGS.values())].astype(bool).any(axis=1)], "final_group", "sensitivity"),
                ("Putamen only", U[U.Region == "Putamen"], "final_group", "sensitivity"),
                ("Caudate only", U[U.Region == "Caudate"], "final_group", "sensitivity")]
    one = U[U.final_group.isin(["UPR", "Reactive", "Other"])].sort_values("n_Astrocytes", ascending=False) \
        .drop_duplicates("Subject")
    subsets.append(("one unit per donor", one, "final_group", "sensitivity"))
    rows = []
    for label, d, col, kind in subsets:
        for g in ["UPR", "Reactive"]:
            x = d[d[col].isin([g, "Other"])]
            pos = x[col] == g
            a = int((pos & (x.Condition == "PD")).sum()); b = int((pos & (x.Condition == "Control")).sum())
            c = int((~pos & (x.Condition == "PD")).sum()); e = int((~pos & (x.Condition == "Control")).sum())
            o, lo, hi = or_ci(a, b, c, e)
            rows.append(dict(label=label, kind=kind, group=g, OR=o, lo=lo, hi=hi,
                             p=stats.fisher_exact([[a, b], [c, e]])[1], n_group_PD=a, n_group_Ctrl=b,
                             n_other_PD=c, n_other_Ctrl=e))
    r = pd.DataFrame(rows)
    r.to_csv(IN / "pd_enrichment_by_group.csv", index=False)
    return r


def fig_enrichment(r):
    labels = list(dict.fromkeys(r.label))
    n_sch = len(SCHEMES)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.6), sharey=True, gridspec_kw=dict(wspace=0.55))
    y = np.arange(len(labels))[::-1]
    for ax, g in zip(axs, ["UPR", "Reactive"]):
        d = r[r.group == g].set_index("label").loc[labels]
        for yi, (lab, row) in zip(y, d.iterrows()):
            final = lab == "final group"
            c = GC[g] if final or row.kind == "scheme" else "#7a7a7a"
            ax.plot([row.lo, row.hi], [yi, yi], color=c, lw=1.1)
            ax.scatter(row.OR, yi, s=26 if final else 14, color=c, zorder=3, marker="D" if final else "o",
                       edgecolor=INK if final else "none", linewidth=0.5)
            ax.text(1.02, yi, f"{row.OR:.1f}  p={row.p:.3f}  {row.n_group_PD}/{row.n_group_Ctrl}",
                    transform=ax.get_yaxis_transform(), va="center", fontsize=5.5, color=MUTED)
        ax.axvline(1, color=MUTED, lw=0.7, ls="--")
        ax.set_xscale("log"); ax.set_xlim(0.2, 120)
        ax.set_xticks([0.5, 1, 2, 5, 10, 50]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "50"]); ax.minorticks_off()
        ax.axhline(y[n_sch - 1] - 0.5, color=GRID, lw=1)
        ax.set_xlabel(f"odds ratio, {g} vs Other in PD vs control (95% CI)")
        ax.set_title(f"{g} units vs Other units", color=GC[g], fontweight="bold", loc="left")
    axs[0].set_yticks(y, labels)
    fig.text(0.5, -0.06, "Each programme tested on its own (units of the other programme and Mixed units left out). "
             "Numbers: odds ratio, Fisher p, programme units in PD/control.\nUpper block: classification schemes; "
             "lower block: final group after excluding flagged donors, per region and one unit per donor.",
             ha="center", va="top", fontsize=5.5, color=MUTED)
    save_figure(fig, FIG / "F33_pd_enrichment_by_group", dpi=200)
    plt.close(fig)


# F34 schematic of the schemes ------------------------------------------------------------------------------------
SQ = dict(functions=(lambda v: np.sqrt(np.clip(v, 0, None)), np.square))


def plane(ax, col, t1, t2, title, rule, mixed=True, ctrl_fill=False, shade=None):
    d = U[U.n_Astrocytes >= MIN_ASTRO]
    if shade:
        ax.add_patch(plt.Rectangle((shade[0], shade[0]), shade[1] - shade[0], shade[1] - shade[0], color=GRID, lw=0,
                                   zorder=0))
        ax.text(0.17, 0.17, "range of\nthresholds", ha="center", va="center", fontsize=5, color=MUTED, zorder=1)
    for lab, x in d.groupby(col):
        if ctrl_fill:
            for cond, xx in x.groupby("Condition"):
                ax.scatter(xx.f_AR1, xx.f_AR2, s=7, lw=0.5, zorder=2,
                           facecolor=GC.get(lab, "#ccc") if cond == "Control" else "none",
                           edgecolor=GC.get(lab, "#ccc") if cond == "PD" else INK)
        else:
            ax.scatter(x.f_AR1, x.f_AR2, s=7, color=GC.get(lab, "#ccc"), lw=0, zorder=2)
    if t1 is not None:
        ax.axvline(t1, color=INK, lw=0.6, ls="--"); ax.axhline(t2, color=INK, lw=0.6, ls="--")
    ax.set_xscale("function", **SQ); ax.set_yscale("function", **SQ)
    ax.set_xlim(0, 0.9); ax.set_ylim(0, 0.9)
    ax.set_xticks([0, 0.1, 0.3, 0.6]); ax.set_yticks([0, 0.1, 0.3, 0.6])
    ax.set_xlabel("AR1 fraction of astrocytes"); ax.set_ylabel("AR2 fraction")
    if mixed and t1 is not None:
        ax.text(0.8, 0.8, "Mixed", ha="right", va="top", fontsize=5.5, color=GC["Mixed"])
    head(ax, title, rule)


def head(ax, title, rule):
    ax.set_title(title, loc="left", fontweight="bold", pad=17)
    ax.text(0, 1.03, rule, transform=ax.transAxes, fontsize=5.3, color=MUTED, va="bottom", ha="left", linespacing=1.1)


def scores(ax, xcol, ycol, name, title, rule, xl, yl, ok_col, nmin):
    d = U[U[ok_col] >= nmin]
    for lab, x in d.groupby(name):
        ax.scatter(x[xcol], x[ycol], s=7, color=GC.get(lab, "#ccc"), lw=0)
    ax.axvline(T[f"{name}_upr"], color=INK, lw=0.6, ls="--"); ax.axhline(T[f"{name}_reactive"], color=INK, lw=0.6, ls="--")
    ax.set_xlabel(xl); ax.set_ylabel(yl)
    head(ax, title, rule)


def fig_schemes():
    fig, axs = plt.subplots(3, 4, figsize=(7.4, 6.6), gridspec_kw=dict(hspace=0.95, wspace=0.75))
    a = axs.ravel()
    plane(a[0], "S0_original", T0, T0, "S0  original rule",
          "AR1 > 10% → UPR (tested first),\nelse AR2 > 10% → Reactive", mixed=False)
    plane(a[1], "S1_grid_modal", None, None, "S1  threshold grid",
          "S2 rule for every pair of thresholds\n0.05–0.30 (26 × 26); modal label", shade=(0.05, 0.30))
    plane(a[2], "S2_order_free", T0, T0, "S2  order-free",
          "both fractions tested at 10%;\nboth above → Mixed")
    plane(a[3], "S3a_ctrl90", T["S3a_AR1"], T["S3a_AR2"], "S3a  control-referenced",
          f"thresholds = 90th percentile of control\nunits (AR1 {T['S3a_AR1']:.2f}, AR2 {T['S3a_AR2']:.2f}); filled = control",
          ctrl_fill=True)
    # S3b: GMM on log fractions
    ax = a[4]
    d = U[U.n_Astrocytes >= MIN_ASTRO]
    bins = np.linspace(np.log10(0.005), 0, 28)
    for f, g, t in [("f_AR1", "UPR", T["S3b_AR1"]), ("f_AR2", "Reactive", T["S3b_AR2"])]:
        ax.hist(np.log10(d[f] + 0.005), bins=bins, histtype="step", color=GC[g], lw=1, label=f[2:])
        ax.axvline(np.log10(t + 0.005), color=GC[g], lw=0.7, ls="--")
    ax.set_xticks(np.log10(np.array([0, 0.01, 0.1, 0.5]) + 0.005), ["0", "0.01", "0.1", "0.5"])
    ax.set_xlabel("fraction of astrocytes (log)"); ax.set_ylabel("units"); ax.legend(fontsize=5, loc="upper right")
    head(ax, "S3b  data-driven", f"Gaussian mixture on log fractions; top-\ncomponent boundary (AR1 {T['S3b_AR1']:.2f}, AR2 {T['S3b_AR2']:.2f})")
    # S4: binomial test, count-aware
    ax = a[5]
    for lab, x in d.groupby("S4_binomial"):
        ax.scatter(x.n_Astrocytes, x.f_AR1, s=7, color=GC.get(lab, "#ccc"), lw=0)
    n = np.unique(np.geomspace(MIN_ASTRO, d.n_Astrocytes.max(), 200).astype(int))
    ax.plot(n, (stats.binom.ppf(0.999, n, 0.05) + 1) / n, color=INK, lw=0.6, ls="--")
    ax.axhline(0.05, color=MUTED, lw=0.5, ls=":")
    ax.set_xscale("log"); ax.set_yscale("function", **SQ); ax.set_ylim(0, 0.9); ax.set_yticks([0, 0.05, 0.2, 0.5])
    ax.set_xticks([100, 1000]); ax.set_xticklabels(["100", "1000"]); ax.minorticks_off()   # plain labels: no 4.2-pt exponents
    ax.set_xlabel("astrocytes in unit"); ax.set_ylabel("AR1 fraction")
    head(ax, "S4  count-aware", "AR1 / AR2 counts tested vs 5% background\n(binomial, BH q < 0.05; dashed ≈ boundary)")
    scores(a[6], "S5_scores_astro_mean_upr", "S5_scores_astro_mean_reactive", "S5_scores_astro", "S5  astrocyte scores",
           "unit mean module score (m1 UPR,\nm3 Reactive); GMM threshold", "UPR score (m1)", "Reactive score (m3)",
           "n_Astrocytes", MIN_ASTRO)
    scores(a[7], "S5b_scores_astro_m22_mean_upr", "S5b_scores_astro_m22_mean_reactive", "S5b_scores_astro_m22",
           "S5b  alternative module", "as S5 with Reactive module m22", "UPR score (m1)", "Reactive score (m22)",
           "n_Astrocytes", MIN_ASTRO)
    scores(a[8], "S5c_scores_micro_mean_upr", "S5c_scores_micro_mean_reactive", "S5c_scores_micro",
           "S5c  microglia scores", "as S5 in microglia\n(m9 UPR, m5 Reactive)", "UPR score (m9)", "Reactive score (m5)",
           "n_Microglia", 30)
    # S6: astro vs microglia agreement
    ax = a[9]
    lv = ["UPR", "Reactive", "Mixed", "Other"]
    both = U[~U.S5_scores_astro.isin(["Unclassified"]) & ~U.S5c_scores_micro.isin(["Unclassified"])]
    ct = pd.crosstab(both.S5_scores_astro, both.S5c_scores_micro).reindex(index=lv, columns=lv).fillna(0)
    heatmap(ax, ct.values, cmap="Greys", vmin=0, vmax=ct.values.max() * 1.6)
    for i in range(4):
        for j in range(4):
            ax.text(j, i, int(ct.values[i, j]), ha="center", va="center", fontsize=5.5,
                    color="white" if ct.values[i, j] > ct.values.max() * 0.8 else INK, fontweight="bold" if i == j else None)
    ax.set_xticks(range(4), lv, rotation=45, ha="right"); ax.set_yticks(range(4), lv)
    ax.set_xlabel("microglia call (S5c)"); ax.set_ylabel("astrocyte call (S5)", labelpad=1)
    head(ax, "S6  multicellular", "astrocyte and microglia calls must\nagree (diagonal); otherwise Uncertain")
    # S8: bootstrap of cells in one example unit near the threshold
    ax = a[10]
    rng = np.random.default_rng(0)
    ok = U[(U.n_Astrocytes >= 100)]
    ex = (ok.f_AR1 - 0.13).abs().idxmin()
    n_a, f1 = int(ok.loc[ex, "n_Astrocytes"]), ok.loc[ex, "f_AR1"]
    boot = rng.binomial(n_a, f1, 2000) / n_a
    ax.hist(boot, bins=30, color=GC["UPR"], alpha=0.8)
    ax.axvline(T0, color=INK, lw=0.6, ls="--")
    ax.set_xlabel("AR1 fraction, resampled cells"); ax.set_ylabel("bootstrap draws")
    ax.text(0.02, 0.97, f"one unit,\n{n_a} astrocytes\nP(UPR) = {(boot > T0).mean():.2f}", transform=ax.transAxes,
            ha="left", va="top", fontsize=5.3, color=MUTED)
    head(ax, "S8  bootstrap", "resample cells 1,000×, apply S2;\ncall kept if ≥ 70% of draws agree")
    # consensus
    ax = a[11]; ax.set_axis_off(); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    head(ax, "Final group = consensus", "majority of 7 votes (Uncertain and\nUnclassified votes ignored)")
    votes = ["S2", "S3a", "S3b", "S4", "S5", "S5b", "S8"]
    ys = np.linspace(0.95, 0.35, len(votes))
    for v, yk in zip(votes, ys):
        ax.add_patch(FancyBboxPatch((0.0, yk - 0.035), 0.17, 0.07, boxstyle="round,pad=0.005", fc="white", ec=MUTED,
                                    lw=0.5))
        ax.text(0.085, yk, v, ha="center", va="center", fontsize=5.5)
        ax.plot([0.175, 0.32], [yk, 0.65], color=MUTED, lw=0.4)
    counts = U.final_group.value_counts()
    out = [("≥ 2/3 agree", f"UPR {counts.get('UPR', 0)}, Reactive {counts.get('Reactive', 0)},\nOther {counts.get('Other', 0)}", 0.88),
           ("< 2/3 agree", f"Borderline {counts.get('Borderline', 0)}", 0.6),
           (f"< {MIN_ASTRO} astrocytes", f"Unclassified {counts.get('Unclassified', 0)}", 0.38)]
    for cond, res, yk in out:
        ax.annotate("", xy=(0.4, yk - 0.02), xytext=(0.32, 0.65), arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.5))
        ax.text(0.42, yk, cond, fontsize=5.5, fontweight="bold", va="center")
        ax.text(0.42, yk - 0.075, res, fontsize=5.3, color=MUTED, va="top")
    ax.text(0.0, 0.12, "S0, S1, S5c, S6: shown for comparison,\nnot votes", fontsize=5.2, color=MUTED, va="top")
    handles = [plt.Line2D([], [], marker="o", ls="", ms=3.5, color=GC[k], label=k)
               for k in ["UPR", "Reactive", "Mixed", "Other", "Unclassified"]]
    handles.append(plt.Line2D([], [], marker="o", ls="", ms=3.5, color="#bdbdbd", label="Uncertain"))
    fig.legend(handles=handles, ncol=6, loc="lower center", bbox_to_anchor=(0.5, -0.02), fontsize=6, frameon=False)
    fig.text(0.5, -0.045, "Points = donor × region units (≥ 30 astrocytes; ≥ 30 microglia for S5c), coloured by the "
             "label each scheme assigns; square-root axes for fractions.", ha="center", va="top", fontsize=5.5, color=MUTED)
    save_figure(fig, FIG / "F34_classification_schemes", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    r = enrichment_table()
    print(r[r.kind == "scheme"].round(3).to_string(), flush=True)
    print(r[r.kind == "sensitivity"].round(3).to_string(), flush=True)
    fig_enrichment(r)
    fig_schemes()
