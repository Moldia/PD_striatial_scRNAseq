"""Composition tests with multiple-testing correction + smaller reviewer checks (obs-only, light).

R3 (composition stats): CLR-transformed subpopulation proportions within each population, PD vs Control, Mann-Whitney
   U per region (as in the original analysis, CLR + MWU), now with BH correction across ALL tests; also a
   beta-binomial-free robustness check with a logistic GLM is omitted (small n) — t-test reported alongside.
R2 minor 1: DAM (and every microglia/astro state) proportion by revised donor group (Kruskal-Wallis + pairwise MWU vs Other).
R2 minor 2: SVZCs PD vs Control (within the CLR test) and their region restriction.
R3 minor (lymphocytes): lymphocyte subtypes and total lymphocytes / all glia, PD vs Control.
R1.10: SN pallor (nigral neuron-loss proxy) and LB density vs striatal glial state abundance (Spearman, PD units).
Outputs results/08_composition/*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, load_cell_obs, load_metadata, bh

OUT = RESULTS / "08_composition"
OUT.mkdir(parents=True, exist_ok=True)
PSEUDO = 0.5


def clr(counts):
    x = counts + PSEUDO
    lg = np.log(x)
    return lg.sub(lg.mean(axis=1), axis=0)


def main():
    obs = load_cell_obs()
    meta = load_metadata()
    groups = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)["final_group"]
    unit_meta = obs.drop_duplicates("unit").set_index("unit")[["Subject", "Region", "Condition"]]
    unit_meta["final_group"] = groups.reindex(unit_meta.index)

    # 1. CLR + MWU, all populations x regions, BH across everything ---------------------------------------------
    rows = []
    for pop, g in obs.groupby("population"):
        cnt = pd.crosstab(g["unit"], g["subpopulations"])
        cnt = cnt[cnt.sum(axis=1) >= 20]
        if cnt.shape[1] < 2:
            continue
        z = clr(cnt)
        prop = cnt.div(cnt.sum(axis=1), axis=0)
        for region in ["Putamen", "Caudate"]:
            idx = [u for u in z.index if unit_meta.loc[u, "Region"] == region]
            cond = unit_meta.loc[idx, "Condition"]
            for sub in z.columns:
                a, b = z.loc[idx][cond == "PD"][sub], z.loc[idx][cond == "Control"][sub]
                if len(a) < 3 or len(b) < 3:
                    continue
                rows.append(dict(population=pop, subpopulation=sub, region=region, n_pd=len(a), n_ctrl=len(b),
                                 median_prop_pd=prop.loc[a.index, sub].median(), median_prop_ctrl=prop.loc[b.index, sub].median(),
                                 clr_diff=a.mean() - b.mean(), p_mwu=stats.mannwhitneyu(a, b).pvalue,
                                 p_ttest=stats.ttest_ind(a, b, equal_var=False).pvalue))
    comp = pd.DataFrame(rows)
    comp["q_bh_all"] = bh(comp.p_mwu)
    comp["q_bh_within_population_region"] = comp.groupby(["population", "region"])["p_mwu"].transform(lambda p: bh(p.values))
    comp.sort_values("p_mwu").to_csv(OUT / "composition_clr_mwu_bh.csv", index=False)

    # 2. state proportions by revised donor group (DAM etc.) ----------------------------------------------------
    rows = []
    for pop in ["Microglia", "Astrocytes"]:
        g = obs[obs.population == pop]
        prop = pd.crosstab(g["unit"], g["subpopulations"], normalize="index")
        prop = prop.join(unit_meta[["final_group", "Condition"]])
        prop = prop[prop.final_group.isin(["UPR", "Reactive", "Other"])]
        for sub in [c for c in prop.columns if c not in ("final_group", "Condition")]:
            grp = {k: v[sub].values for k, v in prop.groupby("final_group")}
            r = dict(population=pop, subpopulation=sub, **{f"median_{k}": np.median(v) for k, v in grp.items()},
                     p_kruskal=stats.kruskal(*grp.values()).pvalue)
            for k in ["UPR", "Reactive"]:
                r[f"p_{k}_vs_Other"] = stats.mannwhitneyu(grp[k], grp["Other"]).pvalue
            rows.append(r)
    bygrp = pd.DataFrame(rows)
    bygrp["q_kruskal"] = bh(bygrp.p_kruskal)
    bygrp.to_csv(OUT / "state_proportion_by_donor_group.csv", index=False)

    # 3. lymphocytes relative to all glia ------------------------------------------------------------------------
    tot = obs.groupby("unit").size()
    lym = obs[obs.population == "Lymphocytes"].groupby("unit").size().reindex(tot.index).fillna(0)
    lf = (lym / tot).to_frame("lymph_frac").join(unit_meta)
    rows = []
    for region in ["Putamen", "Caudate", "both"]:
        x = lf if region == "both" else lf[lf.Region == region]
        a, b = x[x.Condition == "PD"].lymph_frac, x[x.Condition == "Control"].lymph_frac
        rows.append(dict(region=region, n_pd=len(a), n_ctrl=len(b), median_pd=a.median(), median_ctrl=b.median(),
                         p_mwu=stats.mannwhitneyu(a, b).pvalue))
    pd.DataFrame(rows).to_csv(OUT / "lymphocyte_fraction_pd_vs_control.csv", index=False)

    # 4. SN pallor / LB density vs striatal glial state abundance (PD units) ---------------------------------------
    rows = []
    states = {"Astrocytes": ["AR1", "AR2", "A0"], "Microglia": ["MH_HSP", "M1", "DAM", "MH"]}
    for pop, subs in states.items():
        g = obs[obs.population == pop]
        prop = pd.crosstab(g["unit"], g["subpopulations"], normalize="index").join(unit_meta)
        prop = prop.join(meta[["sn_pallor", "lbd_braak", "lb_density"]], on="Subject")
        prop = prop[prop.Condition == "PD"]
        for sub in subs:
            for var in ["sn_pallor", "lbd_braak", "lb_density"]:
                x = prop[[sub, var]].dropna()
                if len(x) > 5:
                    r, p = stats.spearmanr(x[sub], x[var])
                    rows.append(dict(population=pop, subpopulation=sub, covariate=var, n_units=len(x), rho=r, p=p))
    cor = pd.DataFrame(rows)
    cor["q_bh"] = bh(cor.p)
    cor.to_csv(OUT / "state_vs_nigral_pathology.csv", index=False)

    pd.set_option("display.width", 250)
    print(comp.sort_values("p_mwu").head(25).round(4).to_string())
    print("n tests:", len(comp), " q<0.05 (all):", int((comp.q_bh_all < 0.05).sum()))
    print(bygrp.round(4).to_string())
    print(pd.read_csv(OUT / "lymphocyte_fraction_pd_vs_control.csv").round(5).to_string())
    print(cor.round(3).to_string())


if __name__ == "__main__":
    main()
