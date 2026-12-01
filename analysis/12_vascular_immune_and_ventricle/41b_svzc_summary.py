"""R2 minor 2 — SVZCs: composition, program scores and DE within caudate SVZCs (inputs 41a, DE 41_svzc_de_array).

Per donor x region sample (caudate; >= MIN_CELLS SVZCs for score tests):
  * SVZC fraction of astrocytes: PD vs control and by donor group (Mann-Whitney U vs Other; Kruskal-Wallis);
  * mean UPR and Reactive module scores of SVZCs (score_upr, score_reactive; script 02) and of A0 astrocytes of the
    same samples, by donor group;
  * DE within SVZCs (MAST with donor x region random effect = primary; MAST fixed and edgeR pseudobulk as checks),
    DEG = padj < 0.05 and |log2FC| > 0.25 (as 05c); overlap and log2FC agreement with the caudate astrocyte DEGs of the
    same comparison (05b).
  * classification with SVZCs included vs excluded from the astrocyte denominator (S0 rule, 10%).
Outputs results/41_svzc/*.csv, figures/41_svzc/F44_svzc.pdf|png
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
from common import RESULTS, FIGURES
from style import apply_style, save_figure, GROUP_COLORS, CONDITION_COLORS, INK, MUTED, GRID

OUT = RESULTS / "41_svzc"; FIG = FIGURES / "41_svzc"; FIG.mkdir(parents=True, exist_ok=True)
DE = OUT / "de"; ASTRO_DE = RESULTS / "05_de" / "out"
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
MIN_CELLS = 10; LFC = 0.25
COMPS = ["PD_vs_Control", "UPR_vs_Other", "Reactive_vs_Other"]
METHODS = ["MAST_RE", "MAST_fixed", "edgeR_pseudobulk"]
GROUPS = ["Other", "Reactive", "UPR"]; GLAB = dict(Other="O", Reactive="R", UPR="U")


def mwu(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan


def composition():
    d = pd.read_csv(OUT / "svzc_per_sample.csv", index_col=0)
    c = d[d.Region == "Caudate"]
    rows = [dict(test="PD vs Control", n1=(c.Condition == "PD").sum(), n2=(c.Condition == "Control").sum(),
                 med1=c[c.Condition == "PD"].svzc_frac_astro.median(), med2=c[c.Condition == "Control"].svzc_frac_astro.median(),
                 p=mwu(c[c.Condition == "PD"].svzc_frac_astro, c[c.Condition == "Control"].svzc_frac_astro))]
    for g in ["UPR", "Reactive"]:
        rows.append(dict(test=f"{g} vs Other", n1=(c.final_group == g).sum(), n2=(c.final_group == "Other").sum(),
                         med1=c[c.final_group == g].svzc_frac_astro.median(), med2=c[c.final_group == "Other"].svzc_frac_astro.median(),
                         p=mwu(c[c.final_group == g].svzc_frac_astro, c[c.final_group == "Other"].svzc_frac_astro)))
    rows.append(dict(test="Kruskal-Wallis O/R/U", p=stats.kruskal(*[c[c.final_group == g].svzc_frac_astro for g in GROUPS]).pvalue))
    pd.DataFrame(rows).to_csv(OUT / "svzc_composition_tests.csv", index=False)
    ok = d.n_astro >= 30
    cls = pd.crosstab(d[ok].rule_svzc_included, d[ok].rule_svzc_excluded)
    cls.to_csv(OUT / "classification_svzc_included_vs_excluded.csv")
    d[ok & (d.rule_svzc_included != d.rule_svzc_excluded)].to_csv(OUT / "classification_changed_units.csv")
    return c


def scores():
    sc = pd.read_csv(OUT / "svzc_cell_module_scores.csv.gz", index_col=0)
    sc = sc[sc.Region == "Caudate"]
    U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    g = sc.groupby("unit").agg(n=("score_upr", "size"), UPR=("score_upr", "mean"), Reactive=("score_reactive", "mean"))
    g = g[g.n >= MIN_CELLS].join(U[["Condition", "final_group"]])
    g.to_csv(OUT / "svzc_scores_per_sample.csv")
    rows = []
    for v in ["UPR", "Reactive"]:
        for t in ["UPR", "Reactive"]:
            rows.append(dict(score=v, test=f"{t} vs Other", n1=(g.final_group == t).sum(), n2=(g.final_group == "Other").sum(),
                             med1=g[g.final_group == t][v].median(), med2=g[g.final_group == "Other"][v].median(),
                             p=mwu(g[g.final_group == t][v], g[g.final_group == "Other"][v])))
        rows.append(dict(score=v, test="PD vs Control", n1=(g.Condition == "PD").sum(), n2=(g.Condition == "Control").sum(),
                         med1=g[g.Condition == "PD"][v].median(), med2=g[g.Condition == "Control"][v].median(),
                         p=mwu(g[g.Condition == "PD"][v], g[g.Condition == "Control"][v])))
    pd.DataFrame(rows).to_csv(OUT / "svzc_score_tests.csv", index=False)
    return g


def de():
    counts, overlap, tabs = [], [], {}
    for comp in COMPS:
        for m in METHODS:
            f = DE / f"SVZCs_Caudate__{comp}__{m}.csv"
            if not f.exists():
                continue
            r = pd.read_csv(f)
            sig = r[(r.padj < 0.05) & (r.logFC.abs() > LFC)]
            counts.append(dict(comparison=comp, method=m, n_tested=len(r), n_DEG=len(sig),
                               n_up=(sig.logFC > 0).sum(), n_down=(sig.logFC < 0).sum()))
            tabs[(comp, m)] = r
            if m != "MAST_RE":
                continue
            sig.sort_values("p_hurdle").to_csv(OUT / f"svzc_degs_{comp}.csv", index=False)
            a = pd.read_csv(ASTRO_DE / f"Astrocytes_Caudate__{comp}__MAST_RE.csv")
            asig = a[(a.padj < 0.05) & (a.logFC.abs() > LFC)]
            j = r.merge(a, on="primerid", suffixes=("_svzc", "_astro"))
            both = sig.primerid[sig.primerid.isin(asig.primerid)]
            js = j[j.primerid.isin(sig.primerid)]
            overlap.append(dict(comparison=comp, n_svzc=len(sig), n_astro=len(asig), n_shared=len(both),
                                sign_agree_shared=(np.sign(js[js.primerid.isin(both)].logFC_svzc) ==
                                                   np.sign(js[js.primerid.isin(both)].logFC_astro)).mean() if len(both) else np.nan,
                                rho_logFC_all=stats.spearmanr(j.logFC_svzc, j.logFC_astro, nan_policy="omit")[0],
                                top_up=", ".join(sig[sig.logFC > 0].sort_values("p_hurdle").primerid.head(12)),
                                top_down=", ".join(sig[sig.logFC < 0].sort_values("p_hurdle").primerid.head(8))))
    pd.DataFrame(counts).to_csv(OUT / "svzc_deg_counts.csv", index=False)
    pd.DataFrame(overlap).to_csv(OUT / "svzc_vs_astrocyte_degs.csv", index=False)
    return pd.DataFrame(counts), tabs


def strip(ax, df, col, by, order, colors, labels, ylabel):
    for i, k in enumerate(order):
        v = df[df[by] == k][col].dropna().values
        ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, medianprops=dict(color=INK, lw=1),
                   boxprops=dict(color=MUTED, lw=0.6), whiskerprops=dict(color=MUTED, lw=0.6), capprops=dict(color=MUTED, lw=0.6))
        x = i + np.random.default_rng(i).uniform(-0.18, 0.18, len(v))
        ax.scatter(x, v, s=9, color=colors[k], edgecolor="white", lw=0.3, zorder=3)
    ax.set_xticks(range(len(order)), [f"{labels[k]}\n(n={(df[by] == k).sum()})" for k in order])
    ax.set_ylabel(ylabel)


def ptxt(p):
    return f"p = {p:.2g}" if p >= 0.001 else f"p = {p:.1e}"


def figure(c, g, counts, tabs):
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.05], hspace=0.85, wspace=0.85)
    ct = pd.read_csv(OUT / "svzc_composition_tests.csv").set_index("test")
    st = pd.read_csv(OUT / "svzc_score_tests.csv")
    ax = fig.add_subplot(gs[0, 0])
    strip(ax, c, "svzc_frac_astro", "Condition", ["Control", "PD"], CONDITION_COLORS, dict(Control="Control", PD="PD"),
          "SVZCs / astrocytes")
    ax.set_title("A  SVZC abundance", loc="left", fontsize=7, fontweight="bold", pad=16)
    ax.text(0.0, 1.02, ptxt(ct.loc["PD vs Control", "p"]), transform=ax.transAxes, ha="left", va="bottom", fontsize=6)
    cg = c[c.final_group.isin(GROUPS)]
    ax = fig.add_subplot(gs[0, 1])
    strip(ax, cg, "svzc_frac_astro", "final_group", GROUPS, GROUP_COLORS, GLAB, "SVZCs / astrocytes")
    ax.set_title("B  SVZC abundance", loc="left", fontsize=7, fontweight="bold", pad=16)
    ax.text(0.0, 1.02, f"R vs O {ptxt(ct.loc['Reactive vs Other', 'p'])}\nU vs O {ptxt(ct.loc['UPR vs Other', 'p'])}",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=6)
    gg = g[g.final_group.isin(GROUPS)]
    for j, (v, L) in enumerate([("UPR", "C"), ("Reactive", "D")]):
        ax = fig.add_subplot(gs[0, 2 + j])
        strip(ax, gg, v, "final_group", GROUPS, GROUP_COLORS, GLAB, f"{v} score in SVZCs")
        p_u = st[(st.score == v) & (st.test == "UPR vs Other")].p.iloc[0]
        p_r = st[(st.score == v) & (st.test == "Reactive vs Other")].p.iloc[0]
        ax.set_title(f"{L}  {v} module", loc="left", fontsize=7, fontweight="bold", pad=16)
        ax.text(0.0, 1.02, f"U vs O {ptxt(p_u)}\nR vs O {ptxt(p_r)}", transform=ax.transAxes, ha="left", va="bottom", fontsize=6)
    # E: DEG counts, MAST (donor RE) and edgeR pseudobulk
    ax = fig.add_subplot(gs[1, 0:2])
    lab = dict(PD_vs_Control="PD vs control", UPR_vs_Other="UPR-high vs Other", Reactive_vs_Other="Reactive vs Other")
    meth = [("MAST_RE", "MAST (donor RE)"), ("edgeR_pseudobulk", "edgeR pseudobulk")]
    y = np.arange(len(COMPS))[::-1]
    for k, (m, ml) in enumerate(meth):
        cc = counts[counts.method == m].set_index("comparison").reindex(COMPS).fillna(0)
        yy = y + (0.18 if k == 0 else -0.18)
        ax.barh(yy, cc.n_up, height=0.32, color="#b2182b", alpha=1 if k == 0 else 0.55)
        ax.barh(yy, -cc.n_down, height=0.32, color="#2166ac", alpha=1 if k == 0 else 0.55)
        for yi, u, d in zip(yy, cc.n_up, cc.n_down):
            ax.text(u + 15, yi, f"{int(u)}", va="center", fontsize=5.5)
            ax.text(-d - 15, yi, f"{int(d)}", va="center", ha="right", fontsize=5.5)
    ax.axvline(0, color=INK, lw=0.6)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=INK, alpha=a, label=ml) for a, (_, ml) in zip([1, 0.55], meth)], frameon=False,
              fontsize=5.5, loc="lower right", title="upper / lower bar", title_fontsize=5.5)
    ax.set_yticks(y, [lab[k] for k in COMPS]); ax.set_xlabel("DEGs within caudate SVZCs (down | up)")
    lim = max(counts[counts.method.isin(["MAST_RE", "edgeR_pseudobulk"])][["n_up", "n_down"]].max()) * 1.25
    ax.set_xlim(-lim, lim)
    ax.set_title("E  Differential expression within SVZCs", loc="left", fontsize=7, fontweight="bold")
    # F: log2FC agreement with all caudate astrocytes, UPR-high vs Other
    ax = fig.add_subplot(gs[1, 2:4])
    r = tabs[("UPR_vs_Other", "MAST_RE")]
    a = pd.read_csv(ASTRO_DE / "Astrocytes_Caudate__UPR_vs_Other__MAST_RE.csv")
    j = r.merge(a, on="primerid", suffixes=("_s", "_a"))
    sig = (j.padj_s < 0.05) & (j.logFC_s.abs() > LFC)
    ax.scatter(j.logFC_a[~sig], j.logFC_s[~sig], s=2, color="#c8c8c8", lw=0, rasterized=True)
    ax.scatter(j.logFC_a[sig], j.logFC_s[sig], s=3, color=GROUP_COLORS["UPR"], lw=0, rasterized=True)
    for gname in ["HSPH1", "CRYAB", "BAG3"]:
        q = j[j.primerid == gname]
        if len(q):
            ax.annotate(gname, (q.logFC_a.iloc[0], q.logFC_s.iloc[0]), fontsize=5.5, xytext=(3, 0),
                        textcoords="offset points", va="center", style="italic")
    ax.axhline(0, color=GRID, lw=0.5); ax.axvline(0, color=GRID, lw=0.5)
    ov = pd.read_csv(OUT / "svzc_vs_astrocyte_degs.csv").set_index("comparison").loc["UPR_vs_Other"]
    ax.text(0.02, 0.98, f"Spearman ρ = {ov.rho_logFC_all:.2f}\n{int(ov.n_shared)} of {int(ov.n_svzc)} SVZC DEGs are\nastrocyte DEGs (same sign)",
            transform=ax.transAxes, va="top", fontsize=5.5)
    ax.set_xlabel("log2FC, all caudate astrocytes"); ax.set_ylabel("log2FC, caudate SVZCs")
    ax.set_title("F  UPR-high vs Other", loc="left", fontsize=7, fontweight="bold")
    save_figure(fig, FIG / "F44_svzc")


def main():
    c = composition(); g = scores(); counts, tabs = de()
    figure(c, g, counts, tabs)
    for f in ["svzc_composition_tests", "svzc_score_tests", "svzc_deg_counts", "svzc_vs_astrocyte_degs",
              "classification_svzc_included_vs_excluded"]:
        print(f"== {f}\n", pd.read_csv(OUT / f"{f}.csv").to_string())


if __name__ == "__main__":
    main()
