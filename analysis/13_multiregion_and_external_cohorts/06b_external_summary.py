"""Summarise external validation (R1.12, R2.4a/b) across datasets, plus our striatum for reference.

Unit = donor x region. For each dataset and cell type:
  - PD vs Control of unit-mean UPR and Reactive scores (MWU)
  - UPR vs Reactive anticorrelation across units (Spearman); for Fullard also after regressing technical covariates
  - programme calls: unit is UPR-/Reactive-high if its mean exceeds control mean + 2 SD (control-referenced;
    datasets have few controls, so no GMM); co-occurrence of both programmes
  - Fullard: intra-donor consistency across regions (Spearman of donor z between region pairs; ICC)
Outputs results/06_external/summary/*.csv, figures/06_external/*.pdf|png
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
from common import RESULTS, FIGURES, CELL_SCORES, bh
from style import apply_style, CONDITION_COLORS
apply_style()

IN = RESULTS / "06_external"
OUT = IN / "summary"
FIG = FIGURES / "06_external"
MIN_CELLS = 30


def units_from_cells(c, extra=()):
    c = c.copy()
    c["unit"] = c["donor"].astype(str) + "_" + c["region"].astype(str)
    agg = {"score_upr": "mean", "score_reactive": "mean", "donor": "first", "region": "first", "condition": "first"}
    for e in extra:
        if e in c:
            agg[e] = "mean" if pd.api.types.is_numeric_dtype(c[e]) else "first"
    u = c.groupby(["given_celltype", "unit"]).agg(agg)
    u["n_cells"] = c.groupby(["given_celltype", "unit"]).size()
    return u[u.n_cells >= MIN_CELLS].reset_index()


def main():
    OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
    allu = []
    for d in sorted(p for p in IN.iterdir() if p.is_dir() and (p / "cell_scores.parquet").exists()):
        c = pd.read_parquet(d / "cell_scores.parquet")
        u = units_from_cells(c, extra=("n_counts", "n_genes", "PMI", "RIN", "Brain_bank", "path_braak_lb"))
        u["dataset"] = d.name
        allu.append(u)
    # our striatum (reference)
    cs = pd.read_parquet(CELL_SCORES).rename(columns={"Subject": "donor", "Region": "region", "Condition": "condition",
                                                       "population": "given_celltype"})
    u = units_from_cells(cs); u["dataset"] = "this_study_striatum"
    allu.append(u)
    U = pd.concat(allu, ignore_index=True)
    cond = U.condition.astype(str)
    U["condition"] = np.where(cond.str.contains("Parkinson|^PD", case=False), "PD",
                     np.where(cond.str.contains("control|ctrl|normal", case=False), "Control", cond))
    U = U[U.condition.isin(["PD", "Control"])]
    U.to_csv(OUT / "unit_scores_all_datasets.csv", index=False)

    rows = []
    for (ds, ct), g in U.groupby(["dataset", "given_celltype"]):
        if ct not in ("Astrocytes", "Microglia"):
            continue
        pdg, ctg = g[g.condition == "PD"], g[g.condition == "Control"]
        r = dict(dataset=ds, celltype=ct, n_units=len(g), n_pd=len(pdg), n_ctrl=len(ctg),
                 n_donors=g.donor.nunique())
        for s in ["score_upr", "score_reactive"]:
            r[f"{s}_PD_minus_Ctrl"] = pdg[s].mean() - ctg[s].mean()
            r[f"{s}_p_MWU"] = stats.mannwhitneyu(pdg[s], ctg[s]).pvalue if len(pdg) > 2 and len(ctg) > 2 else np.nan
        rho, p = stats.spearmanr(g.score_upr, g.score_reactive)
        r["rho_upr_reactive_all"], r["p_rho_all"] = rho, p
        if len(pdg) > 4:
            rho, p = stats.spearmanr(pdg.score_upr, pdg.score_reactive)
            r["rho_upr_reactive_PD"], r["p_rho_PD"] = rho, p
        if len(ctg) >= 3:
            hu = pdg.score_upr > ctg.score_upr.mean() + 2 * ctg.score_upr.std()
            hr = pdg.score_reactive > ctg.score_reactive.mean() + 2 * ctg.score_reactive.std()
            r.update(PD_UPR_high=int(hu.sum()), PD_Reactive_high=int(hr.sum()), PD_both=int((hu & hr).sum()),
                     PD_both_expected=float(hu.mean() * hr.mean() * len(pdg)),
                     PD_frac_any_programme=float((hu | hr).mean()))
        # technical-covariate regression (where available) -----------------------------------------------
        cov = [c for c in ["n_counts", "n_genes", "PMI", "RIN"] if c in g and g[c].notna().all()]
        if cov:
            import statsmodels.formula.api as smf
            gg = g.copy()
            for c in cov:
                gg[c] = (gg[c] - gg[c].mean()) / gg[c].std()
            f = " + ".join(cov + (["C(Brain_bank)"] if "Brain_bank" in gg and gg.Brain_bank.nunique() > 1 else [])
                           + (["C(region)"] if gg.region.nunique() > 1 else []))
            ru = smf.ols(f"score_upr ~ {f}", gg).fit().resid
            rr = smf.ols(f"score_reactive ~ {f}", gg).fit().resid
            rho, p = stats.spearmanr(ru, rr)
            r["rho_after_tech_regression"], r["p_after_tech_regression"], r["tech_covariates"] = rho, p, f
        rows.append(r)
    S = pd.DataFrame(rows)
    S.to_csv(OUT / "external_summary.csv", index=False)

    # Fullard intra-donor consistency across regions -------------------------------------------------------
    fu = U[U.dataset == "fullard2024_multiregion"]
    icc_rows = []
    for ct, g in fu.groupby("given_celltype"):
        for s in ["score_upr", "score_reactive"]:
            z = g.assign(z=g.groupby("region")[s].transform(lambda v: (v - v.mean()) / v.std()))
            piv = z.pivot_table(index="donor", columns="region", values="z")
            regs = list(piv.columns)
            for i, a in enumerate(regs):
                for b in regs[i + 1:]:
                    x = piv[[a, b]].dropna()
                    if len(x) > 5:
                        rho, p = stats.spearmanr(x[a], x[b])
                        icc_rows.append(dict(celltype=ct, score=s, region_a=a, region_b=b, n=len(x), rho=rho, p=p))
    icc = pd.DataFrame(icc_rows)
    if not icc.empty:
        icc["p_bh"] = bh(icc.p)
    icc.to_csv(OUT / "fullard_intra_donor_region_consistency.csv", index=False)

    # figure: UPR vs Reactive unit means per dataset ----------------------------------------------------------
    for ct in ["Astrocytes", "Microglia"]:
        dss = sorted(U.loc[U.given_celltype == ct, "dataset"].unique())
        fig, axes = plt.subplots(1, len(dss), figsize=(3.2 * len(dss), 3.2), squeeze=False)
        for ax, ds in zip(axes[0], dss):
            g = U[(U.dataset == ds) & (U.given_celltype == ct)]
            for cond, col in [("Control", CONDITION_COLORS["Control"]), ("PD", CONDITION_COLORS["PD"])]:
                h = g[g.condition == cond]
                ax.scatter(h.score_upr, h.score_reactive, s=12, c=col, label=cond, edgecolor="k", linewidth=0.2)
            rho = stats.spearmanr(g.score_upr, g.score_reactive)[0]
            ax.set_title(f"{ds}\nrho={rho:.2f}, n={len(g)}", fontsize=8)
            ax.set_xlabel("UPR score (unit mean)", fontsize=7); ax.set_ylabel("Reactive score", fontsize=7)
        axes[0][0].legend(fontsize=6)
        plt.tight_layout()
        plt.savefig(FIG / f"upr_vs_reactive_{ct}.pdf"); plt.savefig(FIG / f"upr_vs_reactive_{ct}.png", dpi=150)
        plt.close()
    pd.set_option("display.width", 300)
    print(S.round(3).to_string())
    print(icc.round(3).to_string() if not icc.empty else "no fullard")


if __name__ == "__main__":
    main()
