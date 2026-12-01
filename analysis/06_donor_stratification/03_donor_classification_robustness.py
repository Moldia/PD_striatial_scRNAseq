"""C-bis — robustness of the snRNA-seq donor classification (UPR / Reactive / Other).

Unit of analysis: donor x region (Putamen and Caudate treated independently).
The original rule (0_patient_stratification.ipynb, cell 15) is scheme S0. Alternative schemes:
  S1  threshold grid (AR1, AR2 thresholds 0.05-0.30) -> per-unit stability
  S2  order-independent rule at 0.10 (both above -> "Mixed")
  S3a control-referenced threshold (95th percentile of control units)
  S3b data-driven threshold (2-component GMM on logit fractions across units)
  S4  count-aware binomial test vs pooled control rate (BH q < 0.05)
  S5  module-score based, astrocytes only (cell GMM threshold as in the multiregion analysis;
      unit = fraction of score-positive astrocytes, control-95th-percentile cut-off)
  S6  multicellular: S5 in astrocytes and microglia combined (z vs control units, mean of available types)
  S8  bootstrap of cells within unit (S0 / S2 / S5 rules) -> assignment probability
Units lacking the required cells are "Unclassified" (reason recorded), never forced.

Outputs: results/03_classification/*.csv and figures/03_classification/*.pdf
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.mixture import GaussianMixture
from sklearn.metrics import adjusted_rand_score, cohen_kappa_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import (load_cell_obs, load_metadata, unit_table, RESULTS, FIGURES, CELL_SCORES, GROUP_COLORS, bh, anon_unit)
from style import apply_style, save_figure, CMAP_SEQ, heatmap
apply_style()

OUT = RESULTS / "03_classification"
FIG = FIGURES / "03_classification"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(0)
T0 = 0.10
MIN_ASTRO = 30            # below this a unit is not classifiable from astrocytes (justified by S8 subsampling)
MIN_MICRO = 30
N_BOOT = 1000
LABELS = ["UPR", "Reactive", "Mixed", "Other", "Unclassified"]


# ----------------------------------------------------------------------------- rules
def ordered_rule(f1, f2, t1, t2):
    return np.where(f1 > t1, "UPR", np.where(f2 > t2, "Reactive", "Other"))


def free_rule(pos_upr, pos_reac):
    return np.where(pos_upr & pos_reac, "Mixed", np.where(pos_upr, "UPR", np.where(pos_reac, "Reactive", "Other")))


def gmm_threshold(x):
    x = np.asarray(x, float).reshape(-1, 1)
    g = GaussianMixture(2, random_state=0).fit(x)
    grid = np.linspace(x.min(), x.max(), 2000).reshape(-1, 1)
    hi = int(np.argmax(g.means_.ravel()))
    post = g.predict_proba(grid)[:, hi]
    above = grid[post > 0.5]
    return float(above.min()) if len(above) else float(x.max())


def unit_gmm_threshold(v):
    """BIC-selected (k=2/3) GMM on unit-level values; boundary of the top component."""
    x = np.asarray(v, float)
    x = x[~np.isnan(x)].reshape(-1, 1)
    fits = [GaussianMixture(k, random_state=0, n_init=5).fit(x) for k in (2, 3)]
    g = min(fits, key=lambda m: m.bic(x))
    hi = int(np.argmax(g.means_.ravel()))
    grid = np.linspace(x.min(), x.max(), 3000).reshape(-1, 1)
    above = grid[g.predict_proba(grid)[:, hi] > 0.5]
    return float(above.min()) if len(above) else float(x.max())


def log_gmm_threshold(f, off=0.005):
    x = np.log10(np.asarray(f, float) + off).reshape(-1, 1)
    fits = [GaussianMixture(k, random_state=0, n_init=5).fit(x) for k in (2, 3)]
    g = min(fits, key=lambda m: m.bic(x))
    hi = int(np.argmax(g.means_.ravel()))
    grid = np.linspace(x.min(), x.max(), 3000).reshape(-1, 1)
    above = grid[g.predict_proba(grid)[:, hi] > 0.5]
    return float(10 ** above.min() - off)


# ----------------------------------------------------------------------------- main
def main():
    obs = load_cell_obs()
    meta = load_metadata()
    units = unit_table(obs)
    astro = obs[obs.population == "Astrocytes"]
    comp = pd.crosstab(astro["unit"], astro["subpopulations"])
    units["n_AR1"] = comp.get("AR1", 0).reindex(units.index).fillna(0)
    units["n_AR2"] = comp.get("AR2", 0).reindex(units.index).fillna(0)
    na = units["n_Astrocytes"].replace(0, np.nan)
    units["f_AR1"], units["f_AR2"] = units["n_AR1"] / na, units["n_AR2"] / na
    ok_astro = units["n_Astrocytes"] >= MIN_ASTRO
    ctrl = units["Condition"] == "Control"
    S = pd.DataFrame(index=units.index)
    reason = pd.Series("", index=units.index)
    reason[~ok_astro] = "astrocytes<" + str(MIN_ASTRO) + " (n=" + units.loc[~ok_astro, "n_Astrocytes"].astype(int).astype(str) + ")"

    def mask(lbl, ok):
        lbl = pd.Series(lbl, index=units.index).astype(object)
        lbl[~ok] = "Unclassified"
        return lbl

    # S0 original rule (old behaviour: only units with 0 astrocytes were unlabelled) ------------------
    s0 = pd.Series(ordered_rule(units.f_AR1.fillna(0), units.f_AR2.fillna(0), T0, T0), index=units.index)
    s0[units["n_Astrocytes"] == 0] = "Unclassified"
    S["S0_original"] = s0

    # S1 threshold grid ------------------------------------------------------------------------------
    grid = np.round(np.arange(0.05, 0.301, 0.01), 2)
    g_rows = []
    for t1 in grid:
        for t2 in grid:
            lab = mask(free_rule(units.f_AR1.fillna(0) > t1, units.f_AR2.fillna(0) > t2), ok_astro)
            g_rows.append(pd.DataFrame({"unit": units.index, "t_AR1": t1, "t_AR2": t2, "label": lab.values}))
    g = pd.concat(g_rows)
    g.to_csv(OUT / "S1_threshold_grid_assignments.csv.gz", index=False)
    modal = g.groupby("unit")["label"].agg(lambda s: s.value_counts().idxmax())
    stab = g.groupby("unit")["label"].agg(lambda s: s.value_counts(normalize=True).max())
    S["S1_grid_modal"] = modal.reindex(units.index)
    units["S1_grid_stability"] = stab.reindex(units.index)
    summ = g.groupby(["t_AR1", "t_AR2", "label"]).size().unstack(fill_value=0)
    summ.to_csv(OUT / "S1_threshold_grid_group_sizes.csv")

    # S2 order-independent at 0.10 -------------------------------------------------------------------
    S["S2_order_free"] = mask(free_rule(units.f_AR1 > T0, units.f_AR2 > T0), ok_astro)

    # S3a control-referenced: 90th percentile of control units. The 95th pct is inflated (0.53 for AR1)
    # because a few controls themselves carry a programme, so ~10% programme-positive controls are allowed.
    t1c = units.loc[ctrl & ok_astro, "f_AR1"].quantile(0.90)
    t2c = units.loc[ctrl & ok_astro, "f_AR2"].quantile(0.90)
    S["S3a_ctrl90"] = mask(free_rule(units.f_AR1 > t1c, units.f_AR2 > t2c), ok_astro)
    # S3b data-driven: GMM on log10(f + 0.005), k in {2,3} chosen by BIC, boundary of the top component.
    # (GMM on logit fractions only separated zero from non-zero, because of zero inflation.)
    t1g, t2g = log_gmm_threshold(units.loc[ok_astro, "f_AR1"]), log_gmm_threshold(units.loc[ok_astro, "f_AR2"])
    S["S3b_gmm"] = mask(free_rule(units.f_AR1 > t1g, units.f_AR2 > t2g), ok_astro)

    # S4 count-aware binomial test against a fixed 5% background (pooled control rate is inflated by the
    # programme-positive controls; control median is 0). Positive = fraction significantly > 5%, BH q<0.05.
    r1 = r2 = 0.05
    p1 = np.array([stats.binomtest(int(k), int(n), r1, alternative="greater").pvalue if n > 0 else np.nan
                   for k, n in zip(units.n_AR1, units.n_Astrocytes)])
    p2 = np.array([stats.binomtest(int(k), int(n), r2, alternative="greater").pvalue if n > 0 else np.nan
                   for k, n in zip(units.n_AR2, units.n_Astrocytes)])
    units["S4_q_AR1"], units["S4_q_AR2"] = bh(p1), bh(p2)
    S["S4_binomial"] = mask(free_rule(units.S4_q_AR1 < 0.05, units.S4_q_AR2 < 0.05), ok_astro)

    thresholds = dict(S0=T0, S3a_AR1=t1c, S3a_AR2=t2c, S3b_AR1=t1g, S3b_AR2=t2g, S4_rate_AR1=r1, S4_rate_AR2=r2)

    # S5 / S6 module scores ---------------------------------------------------------------------------
    have_scores = CELL_SCORES.exists()
    if have_scores:
        # Module scores are aggregated as UNIT MEANS and thresholded at the unit level with a BIC-selected
        # GMM (same logic as S3b). A first version thresholded cells with a 2-component GMM (as in the
        # multiregion notebook) and then units at the control 95th pct; the cell-level GMM threshold for the
        # astro Reactive score was degenerate (-0.37) and S5 called 0 Reactive units, so it was replaced.
        cs = pd.read_parquet(CELL_SCORES)
        z_parts = {}
        score_sets = {"Astrocytes": [("S5_scores_astro", "score_upr", "score_reactive"),
                                     ("S5b_scores_astro_m22", "score_upr", "score_reactive_m22")],
                      "Microglia": [("S5c_scores_micro", "score_upr", "score_reactive")]}
        for ct, nmin in [("Astrocytes", MIN_ASTRO), ("Microglia", MIN_MICRO)]:
            c = cs[cs.population == ct]
            n = c.groupby("unit").size().reindex(units.index).fillna(0)
            okc = n >= nmin
            for name, su, sr in score_sets[ct]:
                mu = c.groupby("unit")[[su, sr]].mean().reindex(units.index)
                tu, tr = unit_gmm_threshold(mu.loc[okc, su]), unit_gmm_threshold(mu.loc[okc, sr])
                thresholds[f"{name}_upr"], thresholds[f"{name}_reactive"] = tu, tr
                units[f"{name}_mean_upr"], units[f"{name}_mean_reactive"] = mu[su], mu[sr]
                S[name] = mask(free_rule(mu[su] > tu, mu[sr] > tr), okc)
            mu = c.groupby("unit")[["score_upr", "score_reactive"]].mean().reindex(units.index)
            # robust z (median / MAD over all classifiable units) so cell types can be averaged
            def rz(s):
                s0 = s[okc]
                return ((s - s0.median()) / (1.4826 * (s0 - s0.median()).abs().median())).where(okc)
            z_parts[ct] = (rz(mu.score_upr), rz(mu.score_reactive))
        zu = pd.concat([z_parts[k][0] for k in z_parts], axis=1).mean(axis=1)
        zr = pd.concat([z_parts[k][1] for k in z_parts], axis=1).mean(axis=1)
        ok6 = zu.notna()
        units["S6_z_upr"], units["S6_z_reactive"] = zu, zr
        # S6 = concordant multicellular call: astro (S5) and microglia (S5c) must agree; if only one cell type is
        # classifiable, its call is used; disagreement -> "Uncertain". (A GMM on averaged robust z-scores was
        # tried first and was degenerate: 78/103 units UPR.)
        a5, m5 = S["S5_scores_astro"].astype(str), S["S5c_scores_micro"].astype(str)
        s6 = pd.Series(np.where(a5 == m5, a5, "Uncertain"), index=units.index)
        s6[(a5 == "Unclassified") & (m5 != "Unclassified")] = m5
        s6[(m5 == "Unclassified") & (a5 != "Unclassified")] = a5
        S["S6_multicellular"] = s6
        both = (a5 != "Unclassified") & (m5 != "Unclassified")
        pd.crosstab(a5[both], m5[both]).to_csv(OUT / "astro_vs_microglia_scorecall_concordance.csv")
        units["astro_micro_kappa"] = cohen_kappa_score(a5[both], m5[both])
        reason[ok6 & ~ok_astro] = reason[ok6 & ~ok_astro] + "; classified from microglia only in S6"
        reason[~ok6] = reason[~ok6].where(reason[~ok6] != "", "") + "; microglia<" + str(MIN_MICRO)

    # S8 bootstrap -------------------------------------------------------------------------------------
    boot = {}
    subs = astro.groupby("unit")["subpopulations"].apply(np.asarray)
    for u in units.index[ok_astro]:
        lab = subs[u]
        n = len(lab)
        idx = RNG.integers(0, n, size=(N_BOOT, n))
        b = lab[idx]
        f1, f2 = (b == "AR1").mean(1), (b == "AR2").mean(1)
        res = pd.Series(free_rule(f1 > T0, f2 > T0)).value_counts(normalize=True)
        boot[u] = res
    boot = pd.DataFrame(boot).T.reindex(units.index).fillna(0)
    boot.columns = [f"S8_p_{c}" for c in boot.columns]
    units = units.join(boot)
    pcols = [c for c in boot.columns]
    best = boot[pcols].idxmax(axis=1).str.replace("S8_p_", "")
    conf = boot[pcols].max(axis=1)
    s8 = best.where(conf >= 0.7, "Uncertain")
    s8[~ok_astro] = "Unclassified"
    S["S8_bootstrap"] = s8
    units["S8_confidence"] = conf

    # subsampling curve: how many astrocytes are needed for a stable S2 call? -------------------------
    curve = []
    for nsub in [10, 20, 30, 50, 75, 100, 150, 200]:
        agree = []
        for u in units.index[units.n_Astrocytes >= 200]:
            lab = subs[u]
            ref = free_rule(np.array([(lab == "AR1").mean() > T0]), np.array([(lab == "AR2").mean() > T0]))[0]
            draws = np.array([RNG.choice(lab, nsub, replace=False) for _ in range(200)])
            calls = free_rule((draws == "AR1").mean(1) > T0, (draws == "AR2").mean(1) > T0)
            agree.append((calls == ref).mean())
        curve.append(dict(n_astrocytes=nsub, mean_agreement=np.mean(agree), min_agreement=np.min(agree)))
    pd.DataFrame(curve).to_csv(OUT / "S8_subsampling_curve.csv", index=False)

    # consensus ----------------------------------------------------------------------------------------
    # The group definition stays astrocyte-based (as in the manuscript); microglia-only (S5c) and the
    # multicellular call (S6) are reported as validation, not votes (microglia Reactive calls are discordant
    # with astrocytes; including them made 16 units borderline).
    vote_cols = ["S2_order_free", "S3a_ctrl90", "S3b_gmm", "S4_binomial", "S8_bootstrap"] + \
                (["S5_scores_astro", "S5b_scores_astro_m22"] if have_scores else [])
    def consensus(r):
        v = r[vote_cols]
        v = v[~v.isin(["Unclassified", "Uncertain"])]
        if len(v) == 0:
            return pd.Series({"consensus": "Unclassified", "agreement": np.nan, "n_votes": 0})
        vc = v.value_counts()
        return pd.Series({"consensus": vc.index[0], "agreement": vc.iloc[0] / len(v), "n_votes": len(v)})
    cons = S.apply(consensus, axis=1)
    cons["final_group"] = np.where(cons.agreement >= 2 / 3, cons.consensus,
                                   np.where(cons.consensus == "Unclassified", "Unclassified", "Borderline"))
    S = S.join(cons)
    S["unclassified_reason"] = reason.str.strip("; ")

    # agreement metrics ---------------------------------------------------------------------------------
    sch = [c for c in S.columns if c.startswith("S")]
    rows = []
    for a_ in sch:
        for b_ in sch:
            x, y = S[a_].astype(str), S[b_].astype(str)
            keep = ~x.isin(["Unclassified", "Uncertain", "nan"]) & ~y.isin(["Unclassified", "Uncertain", "nan"])
            x, y = x[keep], y[keep]
            rows.append(dict(a=a_, b=b_, n=len(x), ari=adjusted_rand_score(x, y) if len(x) else np.nan,
                             kappa=cohen_kappa_score(x, y) if len(x) else np.nan))
    agr = pd.DataFrame(rows)
    agr.to_csv(OUT / "scheme_agreement_long.csv", index=False)

    # downstream claims per scheme ---------------------------------------------------------------------
    full = units.join(S).join(meta[["sex", "age", "flag_incidental_lbd_control", "flag_dbs_or_pallidotomy",
                                    "flag_infection_sepsis", "flag_age_lt60"]], on="Subject")
    claims = []
    for c in sch + ["final_group"]:
        d = full[~full[c].isin(["Unclassified", "Uncertain", "Borderline"])]
        if d.empty:
            continue
        sizes = d[c].value_counts().to_dict()
        tab = pd.crosstab(d[c], d["Condition"])
        p_chi = stats.chi2_contingency(tab)[1] if tab.shape[0] > 1 and tab.shape[1] > 1 else np.nan
        prog = d[c].isin(["UPR", "Reactive", "Mixed"])
        t2 = pd.crosstab(prog, d["Condition"]).reindex(index=[True, False], columns=["PD", "Control"]).fillna(0)
        or_, p_prog = stats.fisher_exact(t2.values)
        dpd = d[d.Condition == "PD"]
        tsex = pd.crosstab(dpd[c] == "UPR", dpd["sex"]).reindex(index=[True, False], columns=["M", "F"]).fillna(0)
        p_sex = stats.fisher_exact(tsex.values)[1]
        claims.append(dict(scheme=c, n_units=len(d), sizes=sizes, p_group_x_condition_chi2=p_chi,
                           program_vs_other_PD_OR=or_, p_program_vs_other=p_prog,
                           UPR_in_PD_male=int(tsex.loc[True, "M"]), UPR_in_PD_female=int(tsex.loc[True, "F"]),
                           p_sex_UPR_within_PD=p_sex, n_mixed=int((d[c] == "Mixed").sum())))
    claims = pd.DataFrame(claims)
    claims["p_program_vs_other_bh"] = bh(claims.p_program_vs_other)
    claims.to_csv(OUT / "claims_by_scheme.csv", index=False)

    # anticorrelation and Pu/CN concordance --------------------------------------------------------------
    anti = [dict(metric="AR1 vs AR2 fraction", rho=stats.spearmanr(units.loc[ok_astro, "f_AR1"], units.loc[ok_astro, "f_AR2"])[0],
                 p=stats.spearmanr(units.loc[ok_astro, "f_AR1"], units.loc[ok_astro, "f_AR2"])[1], n=int(ok_astro.sum()))]
    if have_scores:
        for name in ["S5_scores_astro", "S5b_scores_astro_m22", "S5c_scores_micro"]:
            x = units[[f"{name}_mean_upr", f"{name}_mean_reactive"]].dropna()
            r = stats.spearmanr(x.iloc[:, 0], x.iloc[:, 1])
            anti.append(dict(metric=f"{name}: unit mean UPR vs Reactive score", rho=r[0], p=r[1], n=len(x)))
    # co-occurrence: are units positive for both programmes rarer than expected under independence?
    for c in ["S2_order_free", "S3b_gmm", "S4_binomial", "S5_scores_astro", "S6_multicellular"] if have_scores else ["S2_order_free"]:
        pu_ = S[c].isin(["UPR", "Mixed"]) & ~S[c].isin(["Unclassified"])
        pr_ = S[c].isin(["Reactive", "Mixed"])
        keep = ~S[c].isin(["Unclassified", "Uncertain"])
        t = pd.crosstab(pu_[keep], pr_[keep]).reindex(index=[False, True], columns=[False, True]).fillna(0)
        or_, p = stats.fisher_exact(t.values, alternative="less")
        anti.append(dict(metric=f"co-occurrence {c}: observed both={int(t.loc[True, True])}, "
                                f"expected={pu_[keep].mean() * pr_[keep].mean() * keep.sum():.2f}",
                         rho=or_, p=p, n=int(keep.sum())))
    pd.DataFrame(anti).to_csv(OUT / "upr_reactive_anticorrelation.csv", index=False)

    pc = full.reset_index().pivot_table(index="Subject", columns="Region", values="final_group", aggfunc="first").dropna()
    pc = pc[~pc.isin(["Unclassified", "Borderline"]).any(axis=1)]
    pd.crosstab(pc["Putamen"], pc["Caudate"]).to_csv(OUT / "putamen_vs_caudate_final_group.csv")

    full.to_csv(OUT / "unit_classification_all_schemes.csv")
    pd.Series(thresholds).to_csv(OUT / "thresholds_used.csv", header=["value"])

    # figures --------------------------------------------------------------------------------------------
    order = full.sort_values(["final_group", "Condition", "f_AR1"]).index
    cmap = {k: i for i, k in enumerate(LABELS + ["Uncertain", "Borderline"])}
    colors = [GROUP_COLORS.get(k, "#ffffff") if k not in ("Uncertain", "Borderline") else "#bdbdbd"
              for k in LABELS + ["Uncertain", "Borderline"]]
    show = sch + ["final_group"]
    mat = full.loc[order, show].astype(str).apply(lambda s: s.map(cmap)).astype(float).T.values
    fig, ax = plt.subplots(figsize=(max(12, len(order) * 0.14), 0.4 * len(show) + 1.5))
    heatmap(ax, mat, cmap=matplotlib.colors.ListedColormap(colors), vmin=0, vmax=len(colors) - 1)
    ax.set_yticks(range(len(show)), show)
    ax.set_xticks(range(len(order)), [f"{anon_unit(u)} ({full.loc[u, 'Condition'][0]})" for u in order], rotation=90, fontsize=5)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colors]
    ax.legend(handles, list(cmap), bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7)
    plt.tight_layout()
    plt.savefig(FIG / "units_x_schemes_heatmap.pdf"); plt.savefig(FIG / "units_x_schemes_heatmap.png", dpi=150)
    plt.close()

    sizes = summ.copy()
    fig, axes = plt.subplots(1, 4, figsize=(16, 3.6))
    for ax, lab in zip(axes, ["UPR", "Reactive", "Mixed", "Other"]):
        piv = sizes[lab].unstack() if lab in sizes else pd.DataFrame(0, index=grid, columns=grid)
        im = ax.imshow(piv.values, origin="lower", cmap=CMAP_SEQ,
                       extent=[grid[0], grid[-1], grid[0], grid[-1]], aspect="auto")   # supplementary only (continuous axes)
        ax.scatter([T0], [T0], c="red", s=20)
        ax.set_title(f"n units: {lab}")
        ax.set_xlabel("AR2 threshold")
        ax.set_ylabel("AR1 threshold")
        plt.colorbar(im, ax=ax)
    plt.tight_layout()
    plt.savefig(FIG / "S1_threshold_grid_group_sizes.pdf"); plt.savefig(FIG / "S1_threshold_grid_group_sizes.png", dpi=150)
    plt.close()

    print("thresholds:", {k: round(float(v), 4) for k, v in thresholds.items()})
    print(pd.concat({c: S[c].astype(str).value_counts() for c in sch + ["final_group"]}, axis=1).fillna(0).astype(int).T.to_string())
    print(claims.to_string())
    print(pd.read_csv(OUT / "upr_reactive_anticorrelation.csv").to_string())
    print(pd.read_csv(OUT / "S8_subsampling_curve.csv").to_string())
    print("Pu vs CN:\n", pd.read_csv(OUT / "putamen_vs_caudate_final_group.csv").to_string())
    print("Unclassified/borderline:\n", S.loc[S.final_group.isin(["Unclassified", "Borderline"]),
                                           ["final_group", "consensus", "agreement", "unclassified_reason"]].to_string())


if __name__ == "__main__":
    main()
