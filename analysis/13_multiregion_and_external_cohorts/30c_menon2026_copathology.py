"""Menon 2026: PD vs control and AD-type co-pathology vs UPR / Reactive programmes (putamen, substantia nigra, cortex).

Donor-level mean module scores per region x cell type (results/30_menon2026/cell_scores.parquet) joined to Supplementary
Table 1 (donor_metadata.csv): PlaqueTotal / Plaque density (amyloid), ThalPhase (47/101 donors), TangleTotal and Braak NFT
stage, CERAD, NIA-AA, neuropathological AD diagnosis, dementia, unified LB stage.
Tests (per region x cell type x score):
  A. PD vs control: mean difference, Mann-Whitney, upper tail (PD above control p90), OLS with age, sex, PMI, log mean counts.
  B. Within PD: Spearman vs PlaqueTotal, TangleTotal, Thal phase, Braak NFT, unified LB stage; amyloid-positive vs -negative.
  C. Is the PD effect on Reactive carried by amyloid? PD effect in amyloid-free donors only; PD effect adjusted for PlaqueTotal.
  D. PD + neuropathological AD (n = 5) vs PD without AD vs control.
Outputs results/30_menon2026/*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

OUT = RESULTS / "30_menon2026"
SC = ["score_upr", "score_reactive", "score_reactive_m22"]
meta = pd.read_csv(OUT / "donor_metadata.csv").rename(columns={"BannerID": "donor"})
meta["thal"] = meta.ThalPhase.str.extract(r"Phase (\d)")[0].astype(float)
meta["braak_nft"] = meta["Braak score"].map({"I": 1, "II": 2, "III": 3, "IV": 4})
meta["lb_stage"] = meta["Unified LB Stage"].str.extract(r"^(0|ll?a?|lll|lV)", expand=False).map({"0": 0, "lla": 2, "lll": 3, "lV": 4}).astype(float)
meta["plaque_total"] = pd.to_numeric(meta.PlaqueTotal, errors="coerce")
meta["tangle_total"] = pd.to_numeric(meta.TangleTotal, errors="coerce")
meta["amyloid_pos"] = np.where(meta.plaque_total.isna(), np.nan, (meta.plaque_total > 0).astype(float))
meta["ad_dx"] = (meta.AD == "yes").astype(int)
meta["age"] = pd.to_numeric(meta.age_at_death, errors="coerce"); meta["pmi"] = pd.to_numeric(meta.PMI, errors="coerce")
meta["female"] = (meta.sex == 2).astype(int)
meta["dementia"] = pd.to_numeric(meta.dementia_yn, errors="coerce")
meta["pd"] = (meta.PD == "yes").astype(int)

cells = pd.read_parquet(OUT / "cell_scores.parquet")
u = cells.groupby(["region", "given_celltype", "donor"], observed=True).agg(
    **{s: (s, "mean") for s in SC}, n_cells=("donor", "size"), log_counts=("n_counts", lambda x: np.log10(x.mean()))).reset_index()
u = u[u.n_cells >= 20].merge(meta[["donor", "pd", "age", "pmi", "female", "thal", "braak_nft", "lb_stage", "plaque_total", "tangle_total",
                                   "amyloid_pos", "ad_dx", "dementia", "Cerad NP", "NIA-AA"]], on="donor", how="left")
u.to_csv(OUT / "unit_scores.csv", index=False)

A, B, C, D = [], [], [], []
for (reg, ct), d in u.groupby(["region", "given_celltype"]):
    for s in SC:
        if d[s].isna().all():
            continue
        # A
        pdv, ctv = d.loc[d.pd == 1, s], d.loc[d.pd == 0, s]
        m = smf.ols(f"{s} ~ pd + age + female + pmi + log_counts", d.dropna(subset=[s, "age", "pmi"])).fit()
        A.append(dict(region=reg, celltype=ct, score=s, n_pd=len(pdv), n_ctrl=len(ctv), diff=pdv.mean() - ctv.mean(),
                      p_mwu=stats.mannwhitneyu(pdv, ctv).pvalue, frac_pd_above_ctrl_p90=(pdv > np.percentile(ctv, 90)).mean(),
                      beta_adj=m.params["pd"], p_adj=m.pvalues["pd"]))
        # B within PD
        p = d[d.pd == 1]
        for v in ["plaque_total", "tangle_total", "thal", "braak_nft", "lb_stage", "dementia"]:
            q = p.dropna(subset=[v, s])
            if len(q) >= 8 and q[v].nunique() > 1:
                r, pv = stats.spearmanr(q[v], q[s]); B.append(dict(region=reg, celltype=ct, score=s, variable=v, n=len(q), rho=r, p=pv))
        q = p.dropna(subset=["amyloid_pos", s])
        if q.amyloid_pos.nunique() == 2 and q.amyloid_pos.value_counts().min() >= 3:
            a, b = q.loc[q.amyloid_pos == 1, s], q.loc[q.amyloid_pos == 0, s]
            B.append(dict(region=reg, celltype=ct, score=s, variable="amyloid_pos (PlaqueTotal>0) vs 0", n=len(q), rho=a.mean() - b.mean(),
                          p=stats.mannwhitneyu(a, b).pvalue))
        # C
        e = d[(d.amyloid_pos == 0) | (d.pd == 0) & d.amyloid_pos.isna()]
        e = d[(d.amyloid_pos == 0)]
        if (e.pd == 1).sum() >= 3 and (e.pd == 0).sum() >= 3:
            C.append(dict(region=reg, celltype=ct, score=s, analysis="amyloid-free donors only (PlaqueTotal = 0)", n_pd=int((e.pd == 1).sum()),
                          n_ctrl=int((e.pd == 0).sum()), diff=e.loc[e.pd == 1, s].mean() - e.loc[e.pd == 0, s].mean(),
                          p=stats.mannwhitneyu(e.loc[e.pd == 1, s], e.loc[e.pd == 0, s]).pvalue))
        dd = d.dropna(subset=[s, "age", "pmi", "plaque_total"])
        if dd.pd.nunique() == 2:
            m2 = smf.ols(f"{s} ~ pd + plaque_total + age + female + pmi + log_counts", dd).fit()
            C.append(dict(region=reg, celltype=ct, score=s, analysis="PD effect adjusted for PlaqueTotal (+age, sex, PMI, counts)", n_pd=int(dd.pd.sum()),
                          n_ctrl=int((1 - dd.pd).sum()), diff=m2.params["pd"], p=m2.pvalues["pd"],
                          plaque_beta=m2.params["plaque_total"], plaque_p=m2.pvalues["plaque_total"]))
        # D
        g = np.where(d.pd == 0, "Control", np.where(d.ad_dx == 1, "PD + neuropathological AD", "PD without AD diagnosis"))
        for grp in ["PD without AD diagnosis", "PD + neuropathological AD"]:
            v, r0 = d.loc[g == grp, s], d.loc[g == "Control", s]
            if len(v) >= 3:
                D.append(dict(region=reg, celltype=ct, score=s, group=grp, n=len(v), n_ctrl=len(r0), diff=v.mean() - r0.mean(),
                              p=stats.mannwhitneyu(v, r0).pvalue, frac_above_ctrl_p90=(v > np.percentile(r0, 90)).mean()))
        v, r0 = d.loc[g == "PD + neuropathological AD", s], d.loc[g == "PD without AD diagnosis", s]
        if len(v) >= 3:
            D.append(dict(region=reg, celltype=ct, score=s, group="PD+AD vs PD without AD", n=len(v), n_ctrl=len(r0), diff=v.mean() - r0.mean(),
                          p=stats.mannwhitneyu(v, r0).pvalue, frac_above_ctrl_p90=np.nan))
for nm, L in zip("ABCD", [A, B, C, D]):
    pd.DataFrame(L).to_csv(OUT / f"test_{nm}.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 400)
for nm, L in zip("ABCD", [A, B, C, D]):
    df = pd.DataFrame(L)
    print(f"\n===== {nm} =====")
    print(df[df.region.isin(["PUT", "SN"])].round(3).to_string())
