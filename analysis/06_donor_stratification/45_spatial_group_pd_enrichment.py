"""Formal PD vs control imbalance across the four Xenium (GloScope) spatial donor groups (R3: case/control imbalance).
Mirrors the snRNA-seq tests (scripts 03 and 12) on the 40 Xenium replicates (20 donors x caudate/putamen; groups of
results/27_spatial_multipanel/replicates.csv, leiden 0/1/2/3 = Homeostatic 1/Reactive/Homeostatic 2/UPR-high).
  1. omnibus: chi-squared of condition x 4 groups (replicates), plus a donor-level permutation p (condition labels
     permuted across donors, both regions of a donor keep their label; 20,000 permutations) because the two regions
     of a donor are not independent
  2. PD-associated (UPR-high or Reactive) vs Homeostatic 1/2, and each group vs the rest: Fisher's exact OR and p
     (replicates), donor-permutation p, GEE logistic with donor clusters (exchangeable) unadjusted and adjusted for
     age, sex and region (PMI and brain bank as well where the model converges); BH across the three contrasts
Outputs results/45_spatial_enrichment/{counts.csv, tests.csv, gee.csv}
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, load_metadata, bh

warnings.filterwarnings("ignore")
OUT = RESULTS / "45_spatial_enrichment"; OUT.mkdir(parents=True, exist_ok=True)
GROUPS = ["Homeostatic 1", "Homeostatic 2", "Reactive", "UPR-high"]
CONTRASTS = {"PD-associated (UPR-high or Reactive)": ["UPR-high", "Reactive"], "Reactive": ["Reactive"], "UPR-high": ["UPR-high"]}
NPERM = 20000


def table():
    r = pd.read_csv(RESULTS / "27_spatial_multipanel" / "replicates.csv", dtype={"sample": str})
    m = load_metadata(cohort_only=False)
    r = r.join(m[["age", "sex", "pmi_h", "origin"]], on="sample")
    r["is_PD"] = (r.condition == "PD").astype(int)
    r["pmi_imp"] = r.pmi_h.fillna(r.pmi_h.median())
    return r


def perm_p(r, stat, rng):
    """Permute condition across donors (both replicates of a donor move together)."""
    donors = r.drop_duplicates("sample").set_index("sample").is_PD
    obs = stat(r.is_PD.values)
    idx = r["sample"].map({s: i for i, s in enumerate(donors.index)}).values
    null = np.array([stat(rng.permutation(donors.values)[idx]) for _ in range(NPERM)])
    return (1 + np.sum(null >= obs - 1e-12)) / (NPERM + 1)


def main():
    rng = np.random.default_rng(45)
    r = table()
    print(r[["replicate", "condition", "spatial_group", "age", "sex", "pmi_h", "origin"]].to_string(), flush=True)
    ct = pd.crosstab(r.spatial_group, r.condition).reindex(GROUPS)
    ctd = r.groupby(["spatial_group", "condition"])["sample"].nunique().unstack().reindex(GROUPS).fillna(0).astype(int)
    pd.concat([ct.add_suffix(" replicates"), ctd.add_suffix(" donors")], axis=1).to_csv(OUT / "counts.csv")
    print(ct, flush=True)

    g = r.spatial_group.values
    def chi(pd_lab):
        return stats.chi2_contingency(pd.crosstab(g, pd_lab).values, correction=False)[0]
    chi2, p_chi, dof, _ = stats.chi2_contingency(ct.values, correction=False)
    rows = [dict(test="omnibus chi-squared, condition x 4 groups", n=len(r), stat=chi2, df=dof, p=p_chi,
                 p_donor_perm=perm_p(r, chi, rng))]
    for name, gs in CONTRASTS.items():
        y = r.spatial_group.isin(gs).values
        t = np.array([[np.sum(y & (r.is_PD == 1)), np.sum(~y & (r.is_PD == 1))],
                      [np.sum(y & (r.is_PD == 0)), np.sum(~y & (r.is_PD == 0))]])
        OR, p = stats.fisher_exact(t)
        def logor(pd_lab, y=y):
            a, b = np.sum(y & (pd_lab == 1)) + 0.5, np.sum(~y & (pd_lab == 1)) + 0.5
            c, d = np.sum(y & (pd_lab == 0)) + 0.5, np.sum(~y & (pd_lab == 0)) + 0.5
            return np.log(a * d / (b * c))
        rows.append(dict(test=f"{name} vs rest (Fisher)", n=len(r), stat=OR, p=p, p_donor_perm=perm_p(r, logor, rng),
                         PD_in=t[0, 0], PD_out=t[0, 1], Ctrl_in=t[1, 0], Ctrl_out=t[1, 1]))
    T = pd.DataFrame(rows)
    k = T.test.str.contains("Fisher")
    T.loc[k, "q_bh"] = bh(T.loc[k, "p"]); T.loc[k, "q_bh_donor_perm"] = bh(T.loc[k, "p_donor_perm"])
    T.to_csv(OUT / "tests.csv", index=False)
    print(T.round(4).to_string(), flush=True)

    models = {"unadjusted": "is_PD", "+ age, sex, region": "is_PD + age + C(sex) + C(region)",
              "+ age, sex, PMI, bank, region": "is_PD + age + C(sex) + pmi_imp + C(origin) + C(region)"}
    gee = []
    for name, gs in CONTRASTS.items():
        d = r.assign(y=r.spatial_group.isin(gs).astype(int))
        for mname, f in models.items():
            try:
                m = smf.gee(f"y ~ {f}", "sample", d, family=sm.families.Binomial(), cov_struct=sm.cov_struct.Exchangeable()).fit()
                b, se = m.params["is_PD"], m.bse["is_PD"]
                gee.append(dict(outcome=name, model=mname, OR=np.exp(b), lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se),
                                p=m.pvalues["is_PD"], n=len(d)))
            except Exception as e:
                gee.append(dict(outcome=name, model=mname, note=repr(e)))
    G = pd.DataFrame(gee); G.to_csv(OUT / "gee.csv", index=False)
    print(G.round(4).to_string(), flush=True)


if __name__ == "__main__":
    main()
