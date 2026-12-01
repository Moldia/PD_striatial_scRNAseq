"""Summary figures for the revision report (one per key result). Reads only result tables already produced by
scripts 01-09 (plus obs for composition bars). Saves PDF (editable text) + PNG to figures/10_report/.
Colours, font and editable-PDF settings come from style.py (manuscript palettes).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, DATA, load_cell_obs, load_metadata, SUBTYPE_COLORS
from style import apply_style, GROUP_COLORS, CONDITION_COLORS, CMAP_DIV, CMAP_SEQ, INK, MUTED, GRID, heatmap, heatmap_image

FIG = FIGURES / "10_report"
FIG.mkdir(parents=True, exist_ok=True)
GC = GROUP_COLORS
CC = CONDITION_COLORS
apply_style()
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8, "axes.titlesize": 9,
                     "axes.labelsize": 8, "axes.edgecolor": MUTED, "axes.linewidth": 0.6, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.labelcolor": INK, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "figure.dpi": 150})
U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
META = load_metadata()


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", dpi=170, bbox_inches="tight")
    plt.close(fig)
    print("saved", name)


def or_ci(a, b, c, d):
    """odds ratio with Woolf 95% CI (Haldane +0.5)."""
    a, b, c, d = [x + 0.5 for x in (a, b, c, d)]
    lor = np.log(a * d / (b * c)); se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return np.exp(lor), np.exp(lor - 1.96 * se), np.exp(lor + 1.96 * se)


# F1 age ------------------------------------------------------------------------------------------------------
def fig_age():
    m = META
    fig, ax = plt.subplots(figsize=(3.2, 3))
    for i, c in enumerate(["Control", "PD"]):
        v = m.loc[m.condition == c, "age"]
        ax.boxplot(v, positions=[i], widths=0.5, showfliers=False, medianprops=dict(color=INK, lw=1),
                   boxprops=dict(color=MUTED, lw=0.8), whiskerprops=dict(color=MUTED, lw=0.8), capprops=dict(color=MUTED, lw=0.8))
        x = i + np.random.default_rng(0).uniform(-0.15, 0.15, len(v))
        ax.scatter(x, v, s=16, c=CC[c], edgecolor="white", linewidth=0.6, zorder=3)
    ax.axhline(60, color=GRID, lw=1, ls="--", zorder=0); ax.text(1.45, 60.5, "60 y", color=MUTED, fontsize=7)
    ax.set_xticks([0, 1], [f"Control\n(n={int((m.condition=='Control').sum())})", f"PD\n(n={int((m.condition=='PD').sum())})"])
    ax.set_ylabel("Age at death (y; 90+ coded 90)")
    ax.set_title("Age: all donors p=0.20; controls ≥60 vs PD p=0.004\n(controls older)", fontsize=8)
    save(fig, "F01_age_by_condition")


# F2 astrocyte composition per unit ordered by final group ---------------------------------------------------
def fig_composition_bars():
    obs = load_cell_obs()
    a = obs[obs.population == "Astrocytes"]
    prop = pd.crosstab(a.unit, a.subpopulations, normalize="index")
    prop = prop.join(U[["final_group", "Condition"]])
    order_g = ["UPR", "Reactive", "Other", "Borderline"]
    prop = prop[prop.final_group.isin(order_g)]
    prop["g"] = prop.final_group.map({g: i for i, g in enumerate(order_g)})
    prop = prop.sort_values(["g", "Condition", "AR1", "AR2"], ascending=[True, True, False, False])
    subs = ["AR1", "AR2", "A0", "ARPs", "SVZCs", "WMAs"]
    col = {k: SUBTYPE_COLORS[k] for k in subs}   # manuscript subtype palette
    fig, (ax0, ax) = plt.subplots(2, 1, figsize=(11, 3.6), gridspec_kw={"height_ratios": [0.12, 1]}, sharex=True)
    x = np.arange(len(prop)); bottom = np.zeros(len(prop))
    for s in subs:
        ax.bar(x, prop[s].values, bottom=bottom, color=col[s], width=0.86, label=s, linewidth=0)
        bottom += prop[s].values
    ax0.bar(x, 1, color=[GC[g] for g in prop.final_group], width=1)
    ax0.bar(x, 0.35, color=[CC[c] for c in prop.Condition], width=1)
    ax0.set_yticks([]); ax0.spines[:].set_visible(False)
    fig.suptitle("Astrocyte composition per donor×region unit, ordered by revised group (top strip: group; lower band: PD yellow / control green)", fontsize=8, y=1.04)
    ax.set_ylabel("fraction of astrocytes"); ax.set_xlim(-0.6, len(prop) - 0.4)
    anon = pd.read_csv(RESULTS / "01_metadata" / "extended_data_table1_donors.csv", index_col=0)["donor_id_anon"]
    anon.index = anon.index.astype(str)
    labels = [f"{anon.get(u.rsplit('_', 1)[0], u)}-{u.rsplit('_', 1)[1][:2]}" for u in prop.index]   # paper's anonymised IDs
    ax.set_xticks(x, labels, rotation=90, fontsize=5)
    ax.legend(ncol=6, bbox_to_anchor=(0.5, -0.38), loc="upper center", fontsize=7)
    for g in order_g:
        idx = np.where(prop.final_group == g)[0]
        if len(idx):
            ax0.text(idx.mean(), 1.15, f"{g} (n={len(idx)})", ha="center", fontsize=7, color=INK)
    save(fig, "F02_astro_composition_by_group")


# F3 PD-enrichment forest across schemes and sensitivity ------------------------------------------------------
def fig_forest():
    rows = []
    schemes = ["S0_original", "S1_grid_modal", "S2_order_free", "S3a_ctrl90", "S3b_gmm", "S4_binomial",
               "S5_scores_astro", "S5b_scores_astro_m22", "S5c_scores_micro", "S8_bootstrap", "final_group"]
    def add(label, d, col, kind):
        d = d[d[col].isin(["UPR", "Reactive", "Mixed", "Other"])]
        prog = d[col] != "Other"
        a = int((prog & (d.Condition == "PD")).sum()); b = int((prog & (d.Condition == "Control")).sum())
        c = int((~prog & (d.Condition == "PD")).sum()); e = int((~prog & (d.Condition == "Control")).sum())
        o, lo, hi = or_ci(a, b, c, e)
        p = stats.fisher_exact([[a, b], [c, e]])[1]
        rows.append(dict(label=label, OR=o, lo=lo, hi=hi, p=p, kind=kind, n=len(d)))
    for s in schemes:
        add(s.replace("_", " "), U, s, "scheme")
    flags = {"− incidental-LBD controls": "flag_incidental_lbd_control", "− DBS/pallidotomy": "flag_dbs_or_pallidotomy",
             "− infection/sepsis": "flag_infection_sepsis", "− age <60": "flag_age_lt60"}
    for lab, f in flags.items():
        add(lab, U[~U[f].astype(bool)], "final_group", "sensitivity")
    add("− any flag", U[~U[list(flags.values())].astype(bool).any(axis=1)], "final_group", "sensitivity")
    add("Putamen only", U[U.Region == "Putamen"], "final_group", "sensitivity")
    add("Caudate only", U[U.Region == "Caudate"], "final_group", "sensitivity")
    one = U[U.final_group.isin(["UPR", "Reactive", "Other"])].sort_values("n_Astrocytes", ascending=False).drop_duplicates("Subject")
    add("one unit per donor", one, "final_group", "sensitivity")
    r = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(5.2, 5.4))
    y = np.arange(len(r))[::-1]
    for yi, (_, row) in zip(y, r.iterrows()):
        c = GC["UPR"] if row.label == "final group" else (INK if row.kind == "scheme" else "#7a7a7a")
        ax.plot([row.lo, row.hi], [yi, yi], color=c, lw=1.2)
        ax.scatter(row.OR, yi, s=28 if row.label == "final group" else 16, color=c, zorder=3,
                   marker="D" if row.label == "final group" else "o")
        ax.text(42, yi, f"{row.OR:.1f}  p={row.p:.3f}  n={row.n}", va="center", fontsize=6.5, color=MUTED)
    ax.axvline(1, color=MUTED, lw=0.8, ls="--")
    ax.set_xscale("log"); ax.set_xlim(0.3, 40)
    ax.set_xticks([0.5, 1, 2, 5, 10, 20]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20"]); ax.minorticks_off()
    ax.set_yticks(y, r.label); ax.axhline(y[len(schemes)] + 0.5, color=GRID, lw=1)
    ax.set_xlabel("odds ratio: programme (UPR/Reactive/Mixed) in PD vs control units (95% CI)")
    ax.set_title("PD enrichment is stable across classification schemes and exclusions", fontsize=9)
    save(fig, "F03_pd_enrichment_forest")


# F4 concordance heatmaps -------------------------------------------------------------------------------------
def fig_concordance():
    pc = pd.read_csv(RESULTS / "03_classification" / "putamen_vs_caudate_final_group.csv", index_col=0)
    am = pd.read_csv(RESULTS / "03_classification" / "astro_vs_microglia_scorecall_concordance.csv", index_col=0)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3))
    for ax, m, t, xl, yl in [(axes[0], pc, "Same donor: putamen vs caudate (final group)", "Caudate", "Putamen"),
                             (axes[1], am, "Same unit: astrocyte vs microglia score call", "Microglia (S5c)", "Astrocytes (S5)")]:
        sns.heatmap(m, annot=True, fmt="d", cmap=CMAP_SEQ, cbar=False, ax=ax, linewidths=1.5, linecolor="white",
                    annot_kws={"fontsize": 8})
        ax.set_title(t, fontsize=8); ax.set_xlabel(xl); ax.set_ylabel(yl)
    save(fig, "F04_region_and_celltype_concordance")


# F5 covariates by group --------------------------------------------------------------------------------------
def fig_covariates():
    d = U[(U.Condition == "PD") & U.final_group.isin(["UPR", "Reactive", "Other"])].join(
        META[["pmi_h", "lbd_braak", "thal", "cerad", "sn_pallor", "disease_duration"]], on="Subject")
    covs = [("age", "Age"), ("pmi_h", "PMI (h)"), ("lbd_braak", "LBD Braak"), ("thal", "Thal"),
            ("sn_pallor", "SN pallor"), ("disease_duration", "Disease duration (y)")]
    fig, axes = plt.subplots(1, len(covs), figsize=(11, 2.6))
    for ax, (c, lab) in zip(axes, covs):
        grp = ["Other", "Reactive", "UPR"]
        vals = [d.loc[d.final_group == g, c].dropna() for g in grp]
        p = stats.kruskal(*vals).pvalue if all(len(v) > 1 for v in vals) else np.nan
        for i, (g, v) in enumerate(zip(grp, vals)):
            ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, medianprops=dict(color=INK, lw=1),
                       boxprops=dict(color=MUTED, lw=0.7), whiskerprops=dict(color=MUTED, lw=0.7), capprops=dict(color=MUTED, lw=0.7))
            ax.scatter(i + np.random.default_rng(i).uniform(-0.15, 0.15, len(v)), v, s=10, c=GC[g], edgecolor="white", lw=0.4, zorder=3)
        ax.set_xticks(range(3), grp, rotation=30); ax.set_title(f"{lab}\nKW p={p:.2f}", fontsize=8)
    fig.suptitle("PD units: no demographic, stage or co-pathology covariate differs between revised groups", fontsize=9, y=1.08)
    save(fig, "F05_covariates_by_group")


# F6 snRNA vs Xenium proportions ------------------------------------------------------------------------------
def fig_crossmodal():
    cv = pd.read_csv(DATA / "subtype_proportions_subject_pooled_crossvalidation.csv")
    cor = pd.read_csv(DATA / "subtype_proportion_correlation_subject_pooled.csv").set_index("subtype")
    subs = ["AR1", "AR2", "A0", "MH_HSP", "M1", "MH"]
    fig, axes = plt.subplots(1, len(subs), figsize=(12, 2.4))
    for ax, s in zip(axes, subs):
        x = cv[cv.subtype == s]
        for c in ["Control", "PD"]:
            h = x[x.Condition == c]
            ax.scatter(h.proportion_sc, h.proportion_xen, s=14, c=CC[c], edgecolor="k", lw=0.25, label=c)
        lim = max(x.proportion_sc.max(), x.proportion_xen.max()) * 1.05
        ax.plot([0, lim], [0, lim], color=GRID, lw=1, zorder=0)
        ax.set_title(f"{s}  ρ={cor.loc[s,'spearman_rho']:.2f}", fontsize=8)
        ax.set_xlabel("snRNA-seq fraction")
    axes[0].set_ylabel("Xenium fraction"); axes[0].legend(fontsize=6)
    fig.suptitle("Subtype frequencies agree between snRNA-seq and Xenium in the same donors (donor-pooled)", fontsize=9, y=1.08)
    save(fig, "F06_snrna_vs_xenium_frequencies")


# F7 DE counts heatmap ----------------------------------------------------------------------------------------
def fig_de_counts():
    c = pd.read_csv(RESULTS / "05_de" / "summary" / "deg_counts.csv")
    # only show a method once it covers most cell type x region x comparison combinations
    cover = c.groupby("method").size()
    methods = [m for m in ["edgeR_pseudobulk", "MAST_RE", "MAST_fixed"] if cover.get(m, 0) >= 18]
    # one colour scale and one colour bar for all methods; row labels only on the first heatmap
    vmax = np.log10(c[c.method.isin(methods)].n_DEG.max() + 1)
    fig, axes = plt.subplots(1, len(methods) + 1, figsize=(2.6 * len(methods) + 1.6, 3.4), squeeze=False,
                             gridspec_kw={"width_ratios": [1] * len(methods) + [0.06]})
    for k, (ax, m) in enumerate(zip(axes[0], methods)):
        piv = c[c.method == m].pivot(index="dataset", columns="comparison", values="n_DEG")
        piv = piv.reindex(columns=["PD_vs_Control", "UPR_vs_Other", "Reactive_vs_Other"])
        sns.heatmap(np.log10(piv + 1), annot=piv.fillna(-1).astype(int).replace(-1, ""), fmt="", cmap=CMAP_SEQ,
                    vmin=0, vmax=vmax, cbar=k == len(methods) - 1, cbar_ax=axes[0][-1] if k == len(methods) - 1 else None,
                    cbar_kws={"label": "log10(n DEG + 1)"}, ax=ax, linewidths=1.5, linecolor="white", annot_kws={"fontsize": 7})
        ax.set_title(m.replace("_", " "), fontsize=9); ax.set_xlabel(""); ax.set_ylabel("")
        ax.set_xticklabels(["PD vs\nControl", "UPR vs\nOther", "Reactive vs\nOther"], rotation=0)
        if k == 0:
            ax.set_yticklabels([t.get_text().replace("_", " \u00b7 ").replace("Caudate", "caudate").replace("Putamen", "putamen")
                                for t in ax.get_yticklabels()], rotation=0)
        else:
            ax.set_yticks([])
    fig.suptitle("Covariate-aware DE (FDR<0.05, |log2FC|>0.25)", fontsize=9, y=1.02)
    fig.tight_layout()
    save(fig, "F07_de_counts")


# F8 UPR vs Reactive logFC orthogonality ----------------------------------------------------------------------
def fig_de_orthogonal():
    # all cell type x region datasets (rows = region); the few-DEG fits are explained by 05g_edger_diagnostics.R
    d = pd.concat([pd.read_csv(f) for f in (RESULTS / "05_de" / "out_edger").glob("*.csv")])
    cts, regs = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"], ["Caudate", "Putamen"]
    diag_f = RESULTS / "05_de" / "summary" / "edger_diagnostics.csv"
    diag = pd.read_csv(diag_f).set_index(["dataset", "comparison"]) if diag_f.exists() else None
    fig, axes = plt.subplots(2, 4, figsize=(12, 6.2), gridspec_kw=dict(hspace=0.55, wspace=0.3))
    for ax, ds in zip(axes.ravel(), [f"{c}_{r}" for r in regs for c in cts]):
        u = d[(d.dataset == ds) & (d.comparison == "UPR_vs_Other")].set_index("primerid")
        r = d[(d.dataset == ds) & (d.comparison == "Reactive_vs_Other")].set_index("primerid")
        g = u.index.intersection(r.index)
        su = (u.loc[g, "padj"] < 0.05) & (u.loc[g, "logFC"].abs() > 0.25)
        sr = (r.loc[g, "padj"] < 0.05) & (r.loc[g, "logFC"].abs() > 0.25)
        ax.scatter(u.loc[g, "logFC"], r.loc[g, "logFC"], s=2, c="#dddddd", rasterized=True)
        ax.scatter(u.loc[g][su & ~sr].logFC, r.loc[g][su & ~sr].logFC, s=3, c=GC["UPR"], label=f"UPR only ({int((su&~sr).sum())})", rasterized=True)
        ax.scatter(u.loc[g][sr & ~su].logFC, r.loc[g][sr & ~su].logFC, s=3, c=GC["Reactive"], label=f"Reactive only ({int((sr&~su).sum())})", rasterized=True)
        ax.scatter(u.loc[g][su & sr].logFC, r.loc[g][su & sr].logFC, s=6, c=INK, label=f"both ({int((su&sr).sum())})")
        rho = stats.spearmanr(u.loc[g, "logFC"], r.loc[g, "logFC"])[0]
        ax.axhline(0, color=GRID, lw=0.8); ax.axvline(0, color=GRID, lw=0.8)
        ax.set_title(f"{ds.replace('_', ' ')}  ρ={rho:.2f}", fontsize=8)
        ax.set_xlabel("log2FC UPR vs Other"); ax.legend(fontsize=6, markerscale=2, loc="upper left")
        if diag is not None:
            du, dr = diag.loc[(ds, "UPR_vs_Other")], diag.loc[(ds, "Reactive_vs_Other")]
            ax.text(0.98, 0.03, f"samples: {int(du.n_target)} UPR, {int(dr.n_target)} Reactive, {int(du.n_other)} Other\n"
                    f"genes p<0.01: {100 * du['frac_p_lt_0.01']:.1f}% / {100 * dr['frac_p_lt_0.01']:.1f}% (chance 1%)",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=5.5, color=MUTED)
    for ax in axes[:, 0]:
        ax.set_ylabel("log2FC Reactive vs Other")
    fig.suptitle("UPR vs Reactive fold changes in every cell type and region (edgeR pseudobulk; DEG = FDR < 0.05, |log2FC| > 0.25)",
                 fontsize=9, y=0.99)
    save(fig, "F08_upr_vs_reactive_logfc")


# F9 external: PD - control differences ------------------------------------------------------------------------
def fig_external_forest():
    u = pd.read_csv(RESULTS / "06_external" / "summary" / "unit_scores_all_datasets.csv")
    u = u[u.condition.isin(["PD", "Control"]) & u.given_celltype.isin(["Astrocytes", "Microglia"])]
    order = ["this_study_striatum", "xu2023_putamen", "fullard2024_multiregion", "kamath2022_sn",
             "smajic2022_midbrain", "wang2024_sn", "martirosyan2024_sn", "zhu2024_pfc"]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for ax, s, t in [(axes[0], "score_upr", "UPR module"), (axes[1], "score_reactive", "Reactive module")]:
        y = 0; ticks = []
        for ds in order:
            for ct, mk in [("Astrocytes", "o"), ("Microglia", "s")]:
                g = u[(u.dataset == ds) & (u.given_celltype == ct)]
                a, b = g[g.condition == "PD"][s], g[g.condition == "Control"][s]
                if len(a) < 2 or len(b) < 2:
                    continue
                diff = a.mean() - b.mean(); se = np.sqrt(a.var() / len(a) + b.var() / len(b))
                p = stats.mannwhitneyu(a, b).pvalue
                col = GC["UPR"] if s == "score_upr" else GC["Reactive"]
                ax.plot([diff - 1.96 * se, diff + 1.96 * se], [y, y], color=col, lw=1.1)
                ax.scatter(diff, y, marker=mk, s=22, color=col if p < 0.05 else "white", edgecolor=col, zorder=3, lw=1)
                ticks.append((y, f"{ds.split('_')[0]} · {ct[:5]}"))
                y -= 1
            y -= 0.5
        ax.axvline(0, color=MUTED, lw=0.8, ls="--"); ax.set_title(t, fontsize=9)
        ax.set_xlabel("PD − Control (unit-mean score, 95% CI)")
    axes[0].set_yticks([t[0] for t in ticks], [t[1] for t in ticks], fontsize=7)
    fig.suptitle("External cohorts: UPR higher in PD in 15/16 comparisons; Reactive inconsistent (filled = p<0.05)", fontsize=9, y=1.02)
    save(fig, "F09_external_pd_differences")


# F10 Fullard consistency vs null -----------------------------------------------------------------------------
def fig_fullard_null():
    n = pd.read_csv(RESULTS / "06_external" / "summary" / "fullard_consistency_null.csv")
    icc = pd.read_csv(RESULTS / "06_external" / "summary" / "fullard_intra_donor_region_consistency.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.2), gridspec_kw={"width_ratios": [1, 1.4]})
    ax = axes[0]
    for i, r in n.reset_index().iterrows():
        col = GC["UPR"] if r.module == "upr" else GC["Reactive"]
        ax.errorbar(i, r.null_mean, yerr=r.null_sd * 1.96, fmt="none", ecolor="#9e9e9e", lw=6, alpha=0.5)
        ax.scatter(i, r.real_mean_rho, s=40, color=col, zorder=3, marker="D")
        ax.text(i + 0.12, r.real_mean_rho, f"p={r.empirical_p:.2f}", ha="left", va="center", fontsize=7, color=MUTED)
    ax.set_xticks(range(len(n)), [f"{a[:5]}\n{m}" for a, m in zip(n.celltype, n.module)])
    ax.set_ylabel("mean cross-region ρ of donor z-scores"); ax.set_ylim(0, 1)
    ax.set_title("Real module (diamond) vs 50 random gene sets (grey: mean ± 1.96 SD)", fontsize=8)
    ax = axes[1]
    ab = {"dorsal motor nucleus of vagus nerve": "DMNX", "medial globus pallidus": "GPi", "primary motor cortex": "M1",
          "prefrontal cortex": "PFC", "primary visual cortex": "V1"}
    icc["pair"] = icc.region_a.map(ab) + "–" + icc.region_b.map(ab)
    piv = icc.pivot_table(index=["celltype", "score"], columns="pair", values="rho")
    piv.index = [f"{c[:5]} {s.replace('score_', '')}" for c, s in piv.index]
    sns.heatmap(piv, cmap=CMAP_SEQ, vmin=0, vmax=1, annot=True, fmt=".2f", annot_kws={"fontsize": 6}, ax=ax,
                cbar_kws={"label": "Spearman ρ"}, linewidths=1, linecolor="white")
    ax.set_title("Fullard: donor score consistency between region pairs", fontsize=8); ax.set_xlabel("")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=60, ha="right", fontsize=6)
    save(fig, "F10_fullard_consistency_null")


# F11 composition volcano -------------------------------------------------------------------------------------
def fig_composition():
    c = pd.read_csv(RESULTS / "08_composition" / "composition_clr_mwu_bh.csv")
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    sig = c.q_bh_within_population_region < 0.05
    ax.scatter(c.clr_diff[~sig], -np.log10(c.p_mwu[~sig]), s=14, c="#c9c9c9", edgecolor="white", lw=0.4)
    ax.scatter(c.clr_diff[sig], -np.log10(c.p_mwu[sig]), s=24, c=INK, edgecolor="white", lw=0.4)
    for _, r in c[sig | (c.p_mwu < 0.03)].iterrows():
        ax.annotate(f"{r.subpopulation} ({r.region[:2]})", (r.clr_diff, -np.log10(r.p_mwu)), fontsize=6.5,
                    xytext=(4, 2), textcoords="offset points", color=INK)
    thr = c.p_mwu[c.q_bh_all < 0.05].max() if (c.q_bh_all < 0.05).any() else 0.05 / len(c)
    ax.axhline(-np.log10(thr), color=MUTED, ls="--", lw=0.8)
    ax.text(ax.get_xlim()[0], -np.log10(thr) + 0.05, "BH across all 56 tests: none significant", fontsize=6.5, color=MUTED)
    ax.axvline(0, color=GRID, lw=0.8)
    ax.set_xlabel("CLR difference PD − Control"); ax.set_ylabel("−log10 p (Mann–Whitney)")
    ax.set_title("Composition PD vs control (black: BH q<0.05 within population×region)", fontsize=8)
    save(fig, "F11_composition_volcano")


# F12 states by group ----------------------------------------------------------------------------------------
def fig_states_by_group():
    obs = load_cell_obs()
    sel = {"Microglia": ["MH_HSP", "M1", "DAM", "MH"], "Astrocytes": ["AR1", "AR2", "A0", "SVZCs"]}
    fig, axes = plt.subplots(1, 8, figsize=(13, 2.6))
    k = 0
    for pop, subs in sel.items():
        g = obs[obs.population == pop]
        prop = pd.crosstab(g.unit, g.subpopulations, normalize="index").join(U[["final_group"]])
        prop = prop[prop.final_group.isin(["Other", "Reactive", "UPR"])]
        for s in subs:
            ax = axes[k]; k += 1
            vals = [prop.loc[prop.final_group == gg, s] for gg in ["Other", "Reactive", "UPR"]]
            for i, (gg, v) in enumerate(zip(["Other", "Reactive", "UPR"], vals)):
                ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, medianprops=dict(color=INK, lw=1),
                           boxprops=dict(color=MUTED, lw=0.7), whiskerprops=dict(color=MUTED, lw=0.7), capprops=dict(color=MUTED, lw=0.7))
                ax.scatter(i + np.random.default_rng(i).uniform(-0.15, 0.15, len(v)), v, s=7, c=GC[gg], edgecolor="white", lw=0.3, zorder=3)
            p = stats.kruskal(*vals).pvalue
            ax.set_title(f"{s}\nKW p={p:.1e}", fontsize=7.5); ax.set_xticks(range(3), ["O", "R", "U"])
    axes[0].set_ylabel("fraction within population")
    fig.suptitle("Glial states by revised group (O=Other, R=Reactive, U=UPR): DAM ↑ in UPR; SVZCs ↓ in Reactive", fontsize=9, y=1.08)
    save(fig, "F12_states_by_group")


# F13 UPR branch / HSPA5 heatmap ------------------------------------------------------------------------------
def fig_upr_branch():
    m = pd.read_csv(RESULTS / "09_upr_branch" / "mean_expr_by_subpopulations.csv", index_col=0)
    rows = ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs", "MH", "MH_HSP", "DAM", "M1"]
    cols = ["ERN1", "EIF2AK3", "ATF6", "HSPA5", "HSP90B1", "CALR", "PDIA4", "MANF", "XBP1", "DNAJB9", "ATF4", "DDIT3",
            "HSPA1A", "HSPA1B", "DNAJB1", "HSPH1", "BAG3", "CRYAB"]
    cols = [c for c in cols if c in m.columns]
    z = m.loc[rows, cols]
    z = (z - z.mean()) / z.std()
    fig, ax = plt.subplots(figsize=(8, 3.6))
    sns.heatmap(z, cmap=CMAP_DIV, center=0, vmin=-2.5, vmax=2.5, ax=ax, cbar_kws={"label": "z (mean log-expr across subtypes)"},
                linewidths=0.6, linecolor="white")
    for x in [3, 4, 8, 10, 12]:
        ax.axvline(x, color="white", lw=2.5)
    ax.axhline(6, color="white", lw=2.5)
    ax.set_title("sensors | HSPA5 | ATF6 targets | IRE1/XBP1 | PERK/ATF4 | heat shock  (z across listed subtypes)\nAR1: ER-stress + heat-shock; MH_HSP: mainly heat-shock", fontsize=8)
    ax.set_ylabel("")
    save(fig, "F13_upr_branch_heatmap")


# F14 covariates do not explain groups ---------------------------------------------------------------------------
def fig_covariates_explain():
    auc = pd.read_csv(RESULTS / "12_covariates" / "C_covariate_prediction_auc.csv")
    vp = pd.read_csv(RESULTS / "12_covariates" / "B_variance_partition_partialR2.csv")
    gee = pd.read_csv(RESULTS / "12_covariates" / "D_adjusted_pd_enrichment_gee.csv")
    fig, axes = plt.subplots(1, 4, figsize=(18.5, 3.8), gridspec_kw={"width_ratios": [1.1, 1.25, 1, 0.55]})
    fig.subplots_adjust(wspace=0.75)
    ax = axes[0]
    feats = ["PD status only", "demographic", "pathology", "technical", "all"]
    tcol = {"UPR vs rest": GC["UPR"], "Reactive vs rest": GC["Reactive"], "programme vs Other": "#555555"}
    for j, (t, c) in enumerate(tcol.items()):
        d = auc[auc.target == t].set_index("features").loc[feats]
        x = np.arange(len(feats)) + (j - 1) * 0.25
        ax.vlines(x, d.null_mean, d.null_q95, color="#c8c8c8", lw=5)
        ax.scatter(x, d.cv_AUC, s=30, color=c, zorder=3, label=t, edgecolor="white", lw=0.5)
    ax.axhline(0.5, color=MUTED, ls="--", lw=0.8)
    ax.set_xticks(range(len(feats)), ["PD status", "demographic", "pathology", "technical/QC", "all"], rotation=25)
    ax.set_ylabel("donor-grouped CV AUC"); ax.set_ylim(0.2, 0.8)
    ax.legend(fontsize=6.5, loc="upper right"); ax.set_title("a  Covariates cannot predict group\n(grey bar = permutation null, mean to 95th pct)", fontsize=8, loc="left")
    ax = axes[1]
    piv = vp[vp.term != "TOTAL (all covariates)"].pivot(index="term", columns="outcome", values="partial_R2")
    piv = piv[["logit_AR1", "logit_AR2", "astro_score_upr", "astro_score_reactive", "micro_score_upr", "micro_score_reactive"]]
    pv = vp[vp.term != "TOTAL (all covariates)"].pivot(index="term", columns="outcome", values="p")[piv.columns]
    ann = piv.map(lambda v: f"{v*100:.0f}") + pv.map(lambda p: "*" if p < 0.05 else "")
    sns.heatmap(piv * 100, annot=ann, fmt="", cmap=CMAP_SEQ, vmin=0, vmax=16, ax=ax, cbar_kws={"label": "partial R² (%)"},
                linewidths=1, linecolor="white", annot_kws={"fontsize": 7})
    ax.set_xticklabels(["AR1 frac", "AR2 frac", "astro UPR", "astro Reac", "micro UPR", "micro Reac"], rotation=30, ha="right")
    ax.set_ylabel(""); ax.set_xlabel(""); ax.set_title("b  Variance explained per covariate\n(partial R², %; * p<0.05)", fontsize=8, loc="left")
    ax = axes[2]
    g = gee[gee.outcome == "programme"].dropna(subset=["OR"])
    y = np.arange(len(g))[::-1]
    ax.hlines(y, g.lo, g.hi, color=GC["UPR"], lw=1.4); ax.scatter(g.OR, y, color=GC["UPR"], s=28, zorder=3)
    for yi, (_, r) in zip(y, g.iterrows()):
        ax.text(r.hi * 1.15, yi, f"OR {r.OR:.1f}, p={r.p:.3f}", va="center", fontsize=6.5, color=MUTED)
    ax.axvline(1, color=MUTED, ls="--", lw=0.8); ax.set_xscale("log")
    ax.set_xticks([0.5, 1, 2, 5, 10, 20, 50]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50"]); ax.minorticks_off()
    ax.set_yticks(y, g.model); ax.set_xlim(0.5, 200)
    ax.set_xlabel("OR programme in PD (GEE, donor clusters)"); ax.set_title("c  PD enrichment survives\ncovariate adjustment", fontsize=8, loc="left")
    # d: age by revised group (PD samples), as in F05
    ax = axes[3]
    d = U[(U.Condition == "PD") & U.final_group.isin(["UPR", "Reactive", "Other"])]
    grp = ["Other", "Reactive", "UPR"]
    vals = [d.loc[d.final_group == g2, "age"].dropna() for g2 in grp]
    p = stats.kruskal(*vals).pvalue
    for i, (g2, v) in enumerate(zip(grp, vals)):
        ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, medianprops=dict(color=INK, lw=1),
                   boxprops=dict(color=MUTED, lw=0.7), whiskerprops=dict(color=MUTED, lw=0.7), capprops=dict(color=MUTED, lw=0.7))
        ax.scatter(i + np.random.default_rng(i).uniform(-0.15, 0.15, len(v)), v, s=12, c=GC[g2], edgecolor="white", lw=0.4, zorder=3)
    ax.set_xticks(range(3), grp, rotation=30); ax.set_ylabel("age at death (y)")
    ax.set_title(f"d  Age by group (PD)\nKruskal–Wallis p={p:.2f}", fontsize=8, loc="left")
    save(fig, "F14_covariates_do_not_explain_groups")


# F15 PD vs control dilution ------------------------------------------------------------------------------------
def fig_dilution():
    sv = pd.read_csv(RESULTS / "13_pd_vs_control" / "summary_variants.csv")
    order = ["V1_full", "V2_nocov", "V3_PDother_vs_ctrl", "V4_PDupr_vs_ctrl", "V5_PDreactive_vs_ctrl"]
    labels = ["PD vs Ctrl", "PD vs Ctrl\n(no covariates)", "PD 'Other'\nvs Ctrl", "PD UPR\nvs Ctrl", "PD Reactive\nvs Ctrl"]
    piv = sv.pivot(index="dataset", columns="variant", values="n_FDR05")[order]
    nn = sv.pivot(index="dataset", columns="variant", values="n_PD")[order]
    ann = piv.astype(int).astype(str) + "\n(n=" + nn.astype(int).astype(str) + ")"
    wil = pd.read_csv(RESULTS / "13_pd_vs_control" / "summary_original_wilcoxon_genes.csv")
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 3.9), gridspec_kw={"width_ratios": [1.5, 1]})
    fig.subplots_adjust(wspace=0.75)
    sns.heatmap(np.log10(piv + 1), annot=ann, fmt="", cmap=CMAP_SEQ, ax=axes[0], cbar_kws={"label": "log10(n DEG+1)"},
                linewidths=1.2, linecolor="white", annot_kws={"fontsize": 6.5})
    axes[0].set_xticklabels(labels, rotation=0, fontsize=7); axes[0].set_ylabel(""); axes[0].set_xlabel("")
    axes[0].set_title("edgeR pseudobulk DEGs (FDR<0.05); n = PD units in the comparison", fontsize=8)
    ax = axes[1]
    w = wil[wil.set == "all"].copy()
    w["lab"] = w.dataset.str.replace("_", " ") + " " + w.direction
    y = np.arange(len(w))[::-1]
    ax.barh(y, w.frac_same_direction_pb, color="#cfcfcf", height=0.6, label="same direction in pseudobulk")
    ax.barh(y, w.n_p05_pb_PDall / w.n_tested_pb, color="#7d7d7d", height=0.6, label="nominal p<0.05")
    ax.barh(y, w.n_FDR05_PDreactive_vs_ctrl / w.n_tested_pb, color=GC["Reactive"], height=0.3,
            label="FDR<0.05 in PD Reactive vs Ctrl")
    ax.set_yticks(y, w.lab, fontsize=7); ax.set_xlim(0, 1); ax.set_xlabel("fraction of original Wilcoxon PD DEGs")
    ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1); ax.set_title("Original Wilcoxon PD DEGs in pseudobulk:\nright direction, diluted (0 at FDR<0.05 PD vs Ctrl)", fontsize=8)
    save(fig, "F15_pd_vs_control_dilution")


# F16 Fullard projection robustness ------------------------------------------------------------------------------
def fig_projection():
    P = RESULTS / "14_fullard_projection"
    fig, axes = plt.subplots(1, 4, figsize=(15, 3.5), gridspec_kw={"width_ratios": [1, 1.1, 1.2, 1]})
    fig.subplots_adjust(wspace=0.55)
    # (a) coherence real vs null
    ax = axes[0]; k = 0; ticks = []
    for ct in ["Astrocytes", "Microglia"]:
        c = pd.read_csv(P / f"{ct}_module_coherence.csv")
        for _, r in c[c.module.isin(["UPR", "Reactive"])].iterrows():
            col = GC["UPR"] if r.module == "UPR" else GC["Reactive"]
            if pd.notna(r.null_mean):
                ax.vlines(k, r.null_mean, r.null_q95, color="#c8c8c8", lw=6)
            ax.scatter(k, r.mean_pairwise_rho, color=col, s=40, marker="D", zorder=3)
            ticks.append(f"{ct[:5]}\n{r.module}"); k += 1
    ax.set_xticks(range(k), ticks, fontsize=7); ax.set_ylabel("mean pairwise ρ (donor×region pseudobulk)")
    ax.set_title("a  Module genes co-vary in Fullard\n(grey = random sets)", fontsize=8, loc="left")
    # (b) per-gene PD t
    ax = axes[1]
    for i, (ct, mods) in enumerate([("Astrocytes", (1, 3)), ("Microglia", (9, 5))]):
        t = pd.read_csv(P / f"{ct}_fullard_pergene_PD_t.csv", index_col=0)["t_PD"]
        sub = "astrocytes" if ct == "Astrocytes" else "microglia"
        from common import MODULES_SC
        for j, (m, lab) in enumerate(zip(mods, ["UPR", "Reactive"])):
            gs = [g for g in pd.read_csv(MODULES_SC / sub / f"module{m}.csv")["Gene"] if g in t.index]
            pos = i * 3 + j
            parts = ax.violinplot(t[gs], positions=[pos], widths=0.8, showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(GC["UPR"] if lab == "UPR" else GC["Reactive"]); b.set_alpha(0.75)
            ax.scatter(pos, t[gs].median(), color="white", edgecolor=INK, s=18, zorder=3)
        bgp = i * 3 + 1.5
    ax.axhline(0, color=MUTED, lw=0.8, ls="--")
    ax.set_xticks([0, 1, 3, 4], ["Astro\nUPR", "Astro\nReac", "Micro\nUPR", "Micro\nReac"], fontsize=7)
    ax.set_ylabel("per-gene PD vs Ctrl t (donor-clustered)")
    ax.set_title("b  No score: UPR genes individually ↑ in PD", fontsize=8, loc="left")
    # (c) label transfer fractions PD vs ctrl (donor-level)
    ax = axes[2]; pos = 0; xt = []
    for ct, subs in [("Astrocytes", ["AR1", "AR2"]), ("Microglia", ["MH_HSP", "M1"])]:
        f = pd.read_csv(P / f"{ct}_fullard_transfer_unit_fractions.csv", index_col=0)
        f["PD"] = f["disease"].astype(str) != "normal"
        d = f.groupby("donor_id").agg({**{s: "mean" for s in subs}, "PD": "first"})
        res = pd.read_csv(P / f"{ct}_fullard_transfer_pd_vs_ctrl.csv").set_index("subtype")
        for s in subs:
            for k2, (lab, mask) in enumerate([("Ctrl", ~d.PD.astype(bool)), ("PD", d.PD.astype(bool))]):
                v = d.loc[mask, s]
                ax.boxplot(v, positions=[pos + k2 * 0.42], widths=0.36, showfliers=False, patch_artist=True,
                           boxprops=dict(facecolor=CC["Control" if lab == "Ctrl" else "PD"], color=MUTED, lw=0.7),
                           medianprops=dict(color=INK, lw=1), whiskerprops=dict(color=MUTED, lw=0.7), capprops=dict(color=MUTED, lw=0.7))
            import matplotlib.transforms as mtrans
            ax.text(pos + 0.21, 0.97, f"q={res.loc[s, 'q_donor']:.3f}", ha="center", va="top", fontsize=6.5, color=MUTED,
                    transform=mtrans.blended_transform_factory(ax.transData, ax.transAxes))
            xt.append((pos + 0.21, s)); pos += 1.2
    ax.set_xticks([x for x, _ in xt], [l for _, l in xt], fontsize=7)
    ax.set_ylabel("fraction of transferred labels (donor mean)")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=CC["Control"], label="Control"), Patch(color=CC["PD"], label="PD")], fontsize=6.5,
              loc="upper left", bbox_to_anchor=(0, 0.92))
    ax.set_title("c  Label transfer (no gene-set assumption):\nAR1-/MH_HSP-like ↑ in PD; AR2-/M1-like not", fontsize=8, loc="left")
    # (d) region consistency of transferred subtype fractions
    ax = axes[3]; k = 0; tl = []
    for ct in ["Astrocytes", "Microglia"]:
        c = pd.read_csv(P / f"{ct}_fullard_transfer_region_consistency.csv")
        for _, r in c.iterrows():
            col = GC["UPR"] if r.subtype in ("AR1", "MH_HSP") else GC["Reactive"]
            ax.vlines(k, r.null_mean - 0.0, r.null_q95, color="#c8c8c8", lw=6)
            ax.scatter(k, r.real_mean_rho, color=col, s=40, marker="D", zorder=3); tl.append(r.subtype); k += 1
    ax.set_xticks(range(k), tl, fontsize=7); ax.set_ylim(-0.1, 1)
    ax.set_ylabel("mean cross-region ρ of donor fraction")
    ax.set_title("d  Same donors, 5 regions:\nconsistent vs shuffled-donor null", fontsize=8, loc="left")
    save(fig, "F16_fullard_projection_robustness")


# F17 module consistency across datasets (heatmaps) -------------------------------------------------------------
DS_ORDER = ["this_study_striatum", "fullard2024_multiregion", "menon2026", "xu2023_putamen", "kamath2022_sn", "smajic2022_midbrain",
            "wang2024_sn", "martirosyan2024_sn", "zhu2024_pfc"]
DS_LABEL = {"this_study_striatum": "This study\n(striatum)", "fullard2024_multiregion": "Fullard 2024\n(5 regions)",
            "menon2026": "Menon 2026\n(4 regions)",
            "xu2023_putamen": "Xu 2023\n(putamen)", "kamath2022_sn": "Kamath 2022\n(SN)", "smajic2022_midbrain": "Smajić 2022\n(midbrain)",
            "wang2024_sn": "Wang 2024\n(SN)", "martirosyan2024_sn": "Martirosyan 2024\n(SN)", "zhu2024_pfc": "Zhu 2024\n(PFC)"}


def fig_module_heatmaps(measured_only=False):
    """measured_only: drop, in each dataset, the module genes it does not measure (alternative version, F17b) instead of
    showing them as grey rows/columns. Heatmaps are opaque RGB images (heatmap_image) so the PDFs open in Illustrator."""
    from scipy.cluster.hierarchy import linkage, leaves_list
    P = RESULTS / "16_module_consistency"
    for ct, (u, r) in {"Astrocytes": ("UPR (m1)", "Reactive (m3)"), "Microglia": ("UPR (m9)", "Reactive (m5)")}.items():
        ref = pd.read_parquet(P / f"this_study_striatum__{ct}__corr_main_modules.parquet")
        from common import MODULES_SC
        sub = "astrocytes" if ct == "Astrocytes" else "microglia"
        nu, nr = (1, 3) if ct == "Astrocytes" else (9, 5)
        gu = [g for g in pd.read_csv(MODULES_SC / sub / f"module{nu}.csv")["Gene"] if g in ref.index]
        gr = [g for g in pd.read_csv(MODULES_SC / sub / f"module{nr}.csv")["Gene"] if g in ref.index and g not in gu]
        order = []
        for gs in (gu, gr):   # cluster within each module in the reference, keep module blocks
            sub_c = ref.loc[gs, gs].fillna(0).values
            order += [gs[i] for i in leaves_list(linkage(sub_c, "average"))] if len(gs) > 2 else gs
        dss = [d for d in DS_ORDER if (P / f"{d}__{ct}__corr_main_modules.parquet").exists() and (P / f"{d}__coherence.csv").exists()]
        coh = pd.concat([pd.read_csv(P / f"{d}__coherence.csv") for d in dss])
        fig, axes = plt.subplots(2, 4, figsize=(15, 7.2))
        for ax, d in zip(axes.ravel(), dss):
            C = pd.read_parquet(P / f"{d}__{ct}__corr_main_modules.parquet").reindex(index=order, columns=order)
            cov = C.notna().any(axis=1).mean()
            if measured_only:
                keep = [g for g in order if C.loc[g].notna().any()]
                C = C.loc[keep, keep]
            heatmap_image(ax, C.values, cmap=CMAP_DIV, vmin=-0.5, vmax=0.5, aspect="equal")
            n1 = len([g for g in C.index if g in gu])
            ax.axhline(n1 - 0.5, color="k", lw=0.6); ax.axvline(n1 - 0.5, color="k", lw=0.6)
            c = coh[(coh.dataset == d) & (coh.celltype == ct)].set_index("module")
            txt = (f"UPR ρ={c.loc[u, 'mean_rho']:.2f} (z={c.loc[u, 'z_vs_null']:.0f})\n"
                   f"Reac ρ={c.loc[r, 'mean_rho']:.2f} (z={c.loc[r, 'z_vs_null']:.0f})\n"
                   f"cross ρ={c.loc['UPR x Reactive (cross-block)', 'mean_rho']:.2f}; genes {cov*100:.0f}%") if u in c.index and r in c.index else ""
            ax.set_title(DS_LABEL[d], fontsize=8)
            ax.text(1.02, 0.5, txt, transform=ax.transAxes, fontsize=6.3, va="center", color=INK)
            ax.set_xticks([n1 / 2, n1 + (len(C) - n1) / 2], ["UPR", "Reactive"], fontsize=7)
            ax.set_yticks([n1 / 2, n1 + (len(C) - n1) / 2], ["UPR", "Reactive"], fontsize=7, rotation=90, va="center")
        for ax in axes.ravel()[len(dss):]:
            ax.axis("off")
        fig.subplots_adjust(wspace=1.0, hspace=0.3, bottom=0.14, top=0.88)
        sm = plt.cm.ScalarMappable(cmap=CMAP_DIV, norm=plt.Normalize(-0.5, 0.5))
        cax = fig.add_axes([0.35, 0.05, 0.3, 0.018])
        fig.colorbar(sm, cax=cax, orientation="horizontal", label="Spearman ρ between genes (metacells)" +
                     ("; genes not measured in a dataset are omitted" if measured_only else "; grey = gene not measured"))
        fig.suptitle(f"{ct}: module gene–gene correlation in every dataset, genes ordered as in our striatum\n"
                     f"(UPR/Reactive blocks preserved = modules transferable; z = coherence vs expression-matched random sets)",
                     fontsize=9, y=0.97)
        save(fig, f"F17{'b' if measured_only else ''}_module_consistency_{ct}{'_measured_genes' if measured_only else ''}")


def fig_module_heatmaps_measured():
    fig_module_heatmaps(measured_only=True)


# F18 Reactive deep dive -----------------------------------------------------------------------------------------
def fig_reactive():
    P = RESULTS / "16_module_consistency"
    dss = [d for d in DS_ORDER if (P / f"{d}__pd_association.csv").exists()]
    pa = pd.concat([pd.read_csv(P / f"{d}__pd_association.csv") for d in dss])
    cov = pd.concat([pd.read_csv(P / f"{d}__coverage.csv") for d in dss])
    coh = pd.concat([pd.read_csv(P / f"{d}__coherence.csv") for d in dss])
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.4), gridspec_kw={"width_ratios": [1, 1.25, 1.25]})
    fig.subplots_adjust(wspace=0.55, hspace=0.6)
    for row, ct in enumerate(["Astrocytes", "Microglia"]):
        mods = list({"Astrocytes": ["UPR (m1)", "Reactive (m3)", "Reactive alt (m22)"],
                     "Microglia": ["UPR (m9)", "Reactive (m5)", "Reactive alt (m8)", "Reactive alt (m15)"]}[ct])
        mcol = {m: (GC["UPR"] if m.startswith("UPR") else GC["Reactive"]) for m in mods}
        # coverage
        ax = axes[row, 0]
        cv = cov[(cov.celltype == ct) & cov.module.isin(mods)].pivot(index="dataset", columns="module", values="frac_expressed").reindex(dss)[mods]
        sns.heatmap(cv * 100, annot=True, fmt=".0f", cmap="Greys", vmin=0, vmax=100, cbar=False, ax=ax,
                    linewidths=1, linecolor="white", annot_kws={"fontsize": 6.5})
        ax.set_yticklabels([DS_LABEL[d].replace("\n", " ") for d in cv.index], fontsize=6.5)
        ax.set_xticklabels([m.replace(" ", "\n", 1) for m in mods], fontsize=6.5, rotation=0); ax.set_xlabel(""); ax.set_ylabel("")
        ax.set_title(f"{ct}: % module genes expressed", fontsize=8)
        # upper tail
        ax = axes[row, 1]
        d = pa[(pa.celltype == ct) & pa.module.isin(mods) & (pa.dataset != "fullard2024_multiregion_")]
        x0 = np.arange(len(dss)); w = 0.8 / len(mods)
        for j, m in enumerate(mods):
            v = d[d.module == m].set_index("dataset").reindex(dss)
            bars = ax.bar(x0 + j * w - 0.4 + w / 2, v.frac_pd_above_ctrl_p90, width=w * 0.9, color=mcol[m],
                          alpha=1 if j < 2 else 0.45, label=m)
            for xi, (_, rr) in zip(x0 + j * w - 0.4 + w / 2, v.iterrows()):
                if pd.notna(rr.p_upper_tail_binom) and rr.p_upper_tail_binom < 0.05:
                    ax.text(xi, rr.frac_pd_above_ctrl_p90 + 0.02, "*", ha="center", fontsize=9)
        ax.axhline(0.1, color=MUTED, ls="--", lw=0.8); ax.text(len(dss) - 0.5, 0.11, "expected 10%", fontsize=6, color=MUTED, ha="right")
        ax.set_xticks(x0, [DS_LABEL[d].split("\n")[0] for d in dss], rotation=40, ha="right", fontsize=6.5)
        ax.set_ylabel("PD units above control 90th pct"); ax.legend(fontsize=6, ncol=2, loc="upper left")
        ax.set_title(f"{ct}: upper-tail enrichment in PD (* binomial p<0.05)", fontsize=8)
        # Fullard per region
        ax = axes[row, 2]
        fr = P / "fullard2024_multiregion__fullard_per_region.csv"
        if fr.exists():
            pm = mods[:3] if ct == "Astrocytes" else mods[:2]     # astro: add m22 (m3 poorly covered in Fullard)
            r = pd.read_csv(fr); r = r[(r.celltype == ct) & r.module.isin(pm)]
            regs = ["dorsal motor nucleus of vagus nerve", "medial globus pallidus", "primary motor cortex", "prefrontal cortex", "primary visual cortex"]
            ab = {"dorsal motor nucleus of vagus nerve": "DMNX", "medial globus pallidus": "GPi", "primary motor cortex": "M1 ctx",
                  "prefrontal cortex": "PFC", "primary visual cortex": "V1"}
            bw = 0.8 / len(pm)
            for j, m in enumerate(pm):
                v = r[r.module == m].set_index("region").reindex(regs)
                xs = np.arange(5) - 0.4 + bw / 2 + j * bw
                ax.bar(xs, v.mean_diff_z, width=bw * 0.92, color=mcol[m], alpha=1 if j < 2 else 0.45, label=m)
                for xi, (_, rr) in zip(xs, v.iterrows()):
                    if rr.p_mwu < 0.05:
                        ax.text(xi, rr.mean_diff_z + (0.03 if rr.mean_diff_z >= 0 else -0.08), "*", ha="center", fontsize=9)
            ax.axhline(0, color=MUTED, lw=0.8)
            ax.set_xticks(range(5), [ab[x] for x in regs], fontsize=7)
            ax.set_ylabel("PD − control (module z, pseudobulk)"); ax.legend(fontsize=6)
            ax.set_title(f"{ct}: Fullard PD effect per region (* MWU p<0.05)", fontsize=8)
    fig.suptitle("Why is Reactive weaker outside our cohort? Gene coverage, minority (upper-tail) enrichment and region dependence",
                 fontsize=9, y=0.995)
    save(fig, "F18_reactive_deep_dive")


# F19 reproducibility scorecard ----------------------------------------------------------------------------------
def fig_scorecard():
    """Rows = properties; P2/P3/P6 judged against expression-matched random gene sets (script 16b): the cell shows
    real - null mean, * if real beats the null (one-sided, p<0.05)."""
    S = pd.read_csv(RESULTS / "17_reproducibility" / "scorecard_long.csv")
    P = RESULTS / "16_module_consistency"
    dss = [d for d in DS_ORDER if d in set(S.dataset)]
    nulls = {d: pd.read_csv(P / f"{d}__random_nulls_summary.csv", index_col=0) for d in dss if (P / f"{d}__random_nulls_summary.csv").exists()}
    rows = [("coh", "UPR", "Astrocytes"), ("coh", "UPR", "Microglia"), ("coh", "Reactive", "Astrocytes"), ("coh", "Reactive", "Microglia"),
            ("P2", "UPR", None), ("P2", "Reactive", None), ("P3", None, "Astrocytes"), ("P3", None, "Microglia"),
            ("tail", "UPR", "Astrocytes"), ("tail", "UPR", "Microglia"), ("tail", "Reactive", "Astrocytes"), ("tail", "Reactive", "Microglia"),
            ("mean", "UPR", "Astrocytes"), ("mean", "UPR", "Microglia"), ("mean", "Reactive", "Astrocytes"), ("mean", "Reactive", "Microglia")]
    names = {"coh": "genes co-vary (coherence z)", "P2": "astro ~ micro co-vary (ρ − null)", "P3": "UPR vs Reactive (ρ − null; <0 = separated)",
             "tail": "PD units > ctrl p90 (frac)", "mean": "PD − ctrl mean (z)"}
    prop = {"coh": "P1 coherence (z)", "tail": "P4 PD upper tail (frac)", "mean": "P5 PD mean shift (z)"}
    V = np.full((len(rows), len(dss)), np.nan); A = [[""] * len(dss) for _ in rows]
    for i, (kind, pg, ct) in enumerate(rows):
        for j, d in enumerate(dss):
            if kind in prop:
                q = S[(S.property == prop[kind]) & (S.programme == pg) & (S.celltype == ct) & (S.dataset == d)]
                if not len(q): continue
                v, p = q.value.iloc[0], q.p.iloc[0]
                V[i, j] = np.clip(v / 50 if kind == "coh" else (v * 2 if kind == "tail" else v), -1, 1)
                A[i][j] = (f"{v:.0f}" if kind == "coh" else f"{v:.2f}") + ("*" if p < 0.05 else "")
            else:
                if d not in nulls: continue
                key = f"P2 coupling {pg}" if kind == "P2" else f"P3 separation {ct}"
                if key not in nulls[d].index: continue
                r = nulls[d].loc[key]; delta = r.real - r.null_mean
                good = r.p_greater < 0.05 if kind == "P2" else r.p_less < 0.05
                V[i, j] = np.clip(delta * (1 if kind == "P2" else -1) * 2, -1, 1)
                A[i][j] = f"{delta:+.2f}" + ("*" if good else "")
    fig, ax = plt.subplots(figsize=(12.5, 7.4))
    im = heatmap(ax, V, cmap=CMAP_DIV, vmin=-1, vmax=1)
    for i in range(len(rows)):
        for j in range(len(dss)):
            ax.text(j, i, A[i][j], ha="center", va="center", fontsize=7, color=INK)
    def ylab(kind, pg, ct):
        c = {"Astrocytes": "astro", "Microglia": "micro", None: ""}[ct]
        return f"{names[kind]} · {pg or ''} {c}".replace("  ", " ").strip()
    ax.set_yticks(range(len(rows)), [ylab(*r) for r in rows], fontsize=7.5)
    ax.set_xticks(range(len(dss)), [DS_LABEL[d] for d in dss], fontsize=7.5)
    for y in [3.5, 5.5, 7.5, 11.5]:
        ax.axhline(y, color="white", lw=3)
    for i, (kind, pg, ct) in enumerate(rows):
        c = GC["UPR"] if pg == "UPR" else (GC["Reactive"] if pg == "Reactive" else MUTED)
        ax.add_patch(plt.Rectangle((-0.62, i - 0.5), 0.1, 1, color=c, clip_on=False))
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01); cb.set_label("supports the claim (red) / contradicts (blue)")
    ax.set_title("What reproduces? Each property tested identically in every dataset (* p<0.05; correlation rows vs random gene sets)\n"
                 "Reactive astro = m22; UPR rows green-tagged, Reactive purple, separation grey", fontsize=9)
    save(fig, "F19_reproducibility_scorecard")


# F20 astro vs micro per unit, per dataset -----------------------------------------------------------------------
def fig_multicellular():
    P = RESULTS / "16_module_consistency"
    dss = [d for d in DS_ORDER if (P / f"{d}__unit_scores.csv").exists()]
    fig, axes = plt.subplots(2, len(dss), figsize=(2.2 * len(dss), 4.8), squeeze=False)
    for j, d in enumerate(dss):
        u = pd.read_csv(P / f"{d}__unit_scores.csv")
        W = u.pivot_table(index=["unit", "condition"], columns=["celltype", "module"], values="score_z").reset_index()
        for i, (prog, am, mm) in enumerate([("Reactive", "Reactive alt (m22)", "Reactive (m5)"), ("UPR", "UPR (m1)", "UPR (m9)")]):
            ax = axes[i, j]
            if ("Astrocytes", am) not in W.columns or ("Microglia", mm) not in W.columns:
                ax.axis("off"); continue
            x = W[[("condition", ""), ("Astrocytes", am), ("Microglia", mm)]].dropna(); x.columns = ["c", "a", "m"]
            for c in ["Control", "PD"]:
                h = x[x.c == c]; ax.scatter(h.a, h.m, s=9, c=CC[c], edgecolor="k", lw=0.2)
            r, p = stats.spearmanr(x.a, x.m)
            ax.set_title(f"{DS_LABEL[d].split(chr(10))[0]}\nρ={r:.2f}{'*' if p < 0.05 else ''} (n={len(x)})", fontsize=7)
            ax.tick_params(labelsize=6)
            if j == 0: ax.set_ylabel(f"{prog}\nmicroglia score (z)", fontsize=7.5)
            if i == 1: ax.set_xlabel("astrocyte score (z)", fontsize=7)
    fig.suptitle("Is the programme multicellular? Astrocyte vs microglia score in the same donor×region unit "
                 "(top: Reactive, astro m22 / micro m5; bottom: UPR, m1 / m9; yellow PD, green control)", fontsize=8.5, y=1.02)
    fig.subplots_adjust(wspace=0.45, hspace=0.6)
    save(fig, "F20_multicellular_coupling")


# F21 Fullard per region, PD vs control --------------------------------------------------------------------------
def fig_fullard_regions():
    P = RESULTS / "16_module_consistency" / "fullard2024_multiregion__unit_scores.csv"
    u = pd.read_csv(P)
    regs = ["dorsal motor nucleus of vagus nerve", "medial globus pallidus", "primary motor cortex", "prefrontal cortex", "primary visual cortex"]
    ab = {"dorsal motor nucleus of vagus nerve": "DMNX", "medial globus pallidus": "GPi", "primary motor cortex": "M1 ctx",
          "prefrontal cortex": "PFC", "primary visual cortex": "V1"}
    panels = [("Astrocytes", "UPR (m1)", "UPR"), ("Astrocytes", "Reactive alt (m22)", "Reactive"),
              ("Microglia", "UPR (m9)", "UPR"), ("Microglia", "Reactive (m5)", "Reactive")]
    fig, axes = plt.subplots(2, 4, figsize=(15, 6.3), gridspec_kw={"height_ratios": [1, 1.25]})
    fig.subplots_adjust(wspace=0.4, hspace=0.55)
    for k, (ct, mod, prog) in enumerate(panels):
        ax = axes[0, k]
        x = u[(u.celltype == ct) & (u.module == mod)]
        for i, reg in enumerate(regs):
            for jj, c in enumerate(["Control", "PD"]):
                v = x[(x.region == reg) & (x.condition == c)].score_z
                ax.boxplot(v, positions=[i + (jj - 0.5) * 0.36], widths=0.32, showfliers=False, patch_artist=True,
                           boxprops=dict(facecolor=CC[c], color=MUTED, lw=0.6), medianprops=dict(color=INK, lw=1),
                           whiskerprops=dict(color=MUTED, lw=0.6), capprops=dict(color=MUTED, lw=0.6))
            a_, b_ = x[(x.region == reg) & (x.condition == "PD")].score_z, x[(x.region == reg) & (x.condition == "Control")].score_z
            p = stats.mannwhitneyu(a_, b_).pvalue
            ax.text(i, 0.98, "*" if p < 0.05 else "ns", ha="center", va="top", fontsize=7, color=INK if p < 0.05 else MUTED,
                    transform=__import__("matplotlib").transforms.blended_transform_factory(ax.transData, ax.transAxes))
        ax.set_xticks(range(5), [ab[r] for r in regs], fontsize=7)
        ax.set_title(f"{ct} · {prog} ({mod.split('(')[-1].rstrip(')')})", fontsize=8.5,
                     color=GC["UPR"] if prog == "UPR" else GC["Reactive"])
        if k == 0: ax.set_ylabel("module score (z), PD vs control")
        # donor x region heatmap (PD donors sorted by mean)
        ax = axes[1, k]
        x = x.assign(donor=x.unit.str.split("|").str[0])
        x["z"] = x.groupby("region").score_z.transform(lambda v: (v - v.mean()) / v.std())
        piv = x.pivot_table(index="donor", columns="region", values="z")[regs]
        cond = x.drop_duplicates("donor").set_index("donor").condition
        piv = piv.loc[piv.mean(1).sort_values(ascending=False).index]
        sns.heatmap(piv, cmap=CMAP_DIV, vmin=-2, vmax=2, ax=ax, cbar=k == 3, yticklabels=False,
                    cbar_kws={"label": "z within region"} if k == 3 else None)
        ax.set_xticklabels([ab[r] for r in regs], rotation=0, fontsize=7); ax.set_xlabel(""); ax.set_ylabel("donors (sorted)" if k == 0 else "")
        ax.scatter(np.full(len(piv), -0.35), np.arange(len(piv)) + 0.5, c=[CC[cond[d]] for d in piv.index], s=4, marker="s", clip_on=False)
    fig.suptitle("Fullard 5-region atlas: top, PD vs control per region (* MWU p<0.05); bottom, each donor's score across regions "
                 "(rows = donors sorted by mean; left strip PD yellow / control green)", fontsize=8.5, y=0.99)
    save(fig, "F21_fullard_regions_pd_and_donor_consistency")


# F22 cross-region consistency vs random gene sets, Fullard (5 regions) and Menon (4 regions) (cell-type-specific modules, astro Reactive = m22) -----
def fig_region_null():
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.2), sharey=True)
    for ax, (ds, lab) in zip(axes, [("fullard2024_multiregion", "Fullard: same donor, 5 regions"), ("menon2026", "Menon: same donor, 4 regions")]):
        n = pd.read_csv(RESULTS / "16_module_consistency" / f"{ds}__random_nulls_summary.csv", index_col=0)
        n = n[n.index.str.startswith("P6")]
        for i, (k, r) in enumerate(n.iterrows()):
            col = GC["UPR"] if k.endswith("UPR") else GC["Reactive"]
            ax.vlines(i, r.null_q05, r.null_q95, color="#c8c8c8", lw=8)
            ax.scatter(i, r.real, color=col, s=45, marker="D", zorder=3)
            ax.text(i + 0.15, r.real, f"p={r.p_greater:.2f}", fontsize=6.5, color=MUTED, va="center")
        ax.set_xticks(range(len(n)), [k.replace("P6 region consistency ", "").replace("Astrocytes", "Astro").replace("Microglia", "Micro").replace(" ", "\n") for k in n.index], fontsize=7)
        ax.set_ylim(0, 1)
        ax.set_title(f"{lab} — real module (diamond)\nvs 100 random gene sets (grey 5–95%)", fontsize=8)
    axes[0].set_ylabel("mean cross-region ρ of donor score")
    save(fig, "F22_fullard_region_consistency_vs_random")


if __name__ == "__main__":
    for f in [fig_age, fig_composition_bars, fig_forest, fig_concordance, fig_covariates, fig_crossmodal,
              fig_de_counts, fig_de_orthogonal, fig_external_forest, fig_fullard_null, fig_composition,
              fig_states_by_group, fig_upr_branch, fig_covariates_explain, fig_dilution, fig_projection, fig_module_heatmaps, fig_module_heatmaps_measured, fig_reactive, fig_scorecard, fig_multicellular, fig_fullard_regions, fig_region_null]:
        try:
            f()
        except Exception as e:  # keep going; report which figure failed
            print("FAILED", f.__name__, repr(e))
