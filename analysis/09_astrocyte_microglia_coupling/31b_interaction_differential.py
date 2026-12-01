"""31b. Donor-aware differential cell-cell interactions (R1.16, R1.17).

LIANA scores (31a) are computed on pooled cells, so a difference between PD and control runs could be driven by a few
donors. Here every interaction that is prioritised by LIANA in at least one of the compared runs
(specificity_rank < SPEC and magnitude_rank < MAG) is re-scored per donor x region unit:

    score(unit, sender S, receiver T, ligand L, receptor R) = sqrt( mean log-normalised expression of L in the S cells of the unit
                                                                  x mean of R in the T cells of the unit )

(components of complexes: minimum over subunits), using the units with >= MIN_CELLS cells in both S and T. For each
region, the score is regressed on the contrast (PD vs control, UPR-high vs other, Reactive vs other) with age, sex, PMI
and brain bank as covariates (OLS, vectorised over all interactions of a sender/receiver pair); the two regions are combined with
Stouffer's method and corrected with Benjamini-Hochberg. An interaction is called differential if q < 0.05 and the
effect has the same sign in both regions.

Run: python 31b_interaction_differential.py        (liana environment)
Output: results/31_cell_communication/differential_<contrast>.csv.gz, interaction_counts.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS, glia_counts  # noqa: E402

OUT = RESULTS / "31_cell_communication"
SPEC, MAG = 0.05, 0.05
MIN_CELLS, MIN_PER_ARM = 15, 4
CONTRASTS = {  # name -> (runs whose prioritised interactions are re-scored, unit column, case, reference)
    "PD_vs_Control": (["PD", "Control"], "Condition", "PD", "Control"),
    "UPR_vs_Other": (["group_UPR", "group_Other"], "final_group", "UPR", "Other"),
    "Reactive_vs_Other": (["group_Reactive", "group_Other"], "final_group", "Reactive", "Other"),
}


def components(x):
    return str(x).split("_")


def main():
    U = pd.concat([pd.read_csv(RESULTS / "05_de" / "inputs" / f"Astrocytes_{r}" / "units.csv") for r in ["Putamen", "Caudate"]])
    U = U.drop_duplicates("unit").set_index("unit")
    cand, runs = {}, {}
    for r in ["PD", "Control", "group_UPR", "group_Reactive", "group_Other"]:
        f = OUT / f"liana_{r}.csv.gz"
        if f.exists():
            d = pd.read_csv(f)
            runs[r] = d
    # interaction counts per run (all pairs)
    rows = []
    for r, d in runs.items():
        sig = d[(d["specificity_rank"] < SPEC) & (d["magnitude_rank"] < MAG)]
        for (s, t), g in sig.groupby(["source", "target"]):
            rows.append(dict(run=r, source=s, target=t, n_interactions=len(g)))
    pd.DataFrame(rows).to_csv(OUT / "interaction_counts.csv", index=False)

    a = ad.read_h5ad(GLIA_H5AD)
    a.X = glia_counts(a)   # counts rebuilt from X (layers["counts"] wrong for oligodendrocytes, astrocytes, EpCs; step 38)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.obs["unit"] = a.obs["Subject"].astype(str) + "_" + a.obs["Region"].astype(str)
    allgenes = set()
    for r in runs.values():
        for c in ["ligand_complex", "receptor_complex"]:
            for x in r[c].unique():
                allgenes.update(components(x))
    genes = [g for g in a.var_names if g in allgenes]
    gi = a.var_names.get_indexer(genes)
    key = a.obs["unit"].astype(str) + "||" + a.obs["subpopulations"].astype(str)
    cat = pd.Categorical(key)
    ind = sp.csr_matrix((np.ones(a.n_obs), (cat.codes, np.arange(a.n_obs))), shape=(len(cat.categories), a.n_obs))
    n = np.asarray(ind.sum(axis=1)).ravel()
    M = (sp.diags(1.0 / n) @ ind @ a.X[:, gi]).toarray()
    M = pd.DataFrame(M, index=cat.categories, columns=genes)
    cnt = pd.Series(n, index=cat.categories)
    unit_of = pd.Series([k.split("||")[0] for k in cat.categories], index=cat.categories)
    sub_of = pd.Series([k.split("||")[1] for k in cat.categories], index=cat.categories)
    print("unit x subpopulation matrix", M.shape, flush=True)

    def gene_mean(unit, sub, comp):
        k = f"{unit}||{sub}"
        return np.min([M.loc[k, c] if c in M.columns else np.nan for c in comp])

    summary = []
    for name, (rlist, ucol, case, ref) in CONTRASTS.items():
        rl = [r for r in rlist if r in runs]
        if len(rl) < 2:
            continue
        pool = pd.concat([runs[r] for r in rl])
        pool = pool[(pool["specificity_rank"] < SPEC) & (pool["magnitude_rank"] < MAG)]
        pool = pool[["source", "target", "ligand_complex", "receptor_complex"]].drop_duplicates()
        print(name, "candidate interactions", len(pool), flush=True)
        res = []
        for region in ["Putamen", "Caudate"]:
            us = U[(U["Region"] == region) & (U[ucol].isin([case, ref]))].copy()
            if ucol == "Condition":
                pass
            us["case"] = (us[ucol] == case).astype(float)
            for (s, t), g in pool.groupby(["source", "target"]):
                ok = [u for u in us.index if cnt.get(f"{u}||{s}", 0) >= MIN_CELLS and cnt.get(f"{u}||{t}", 0) >= MIN_CELLS]
                d = us.loc[ok]
                if d["case"].sum() < MIN_PER_ARM or (1 - d["case"]).sum() < MIN_PER_ARM:
                    continue
                X = pd.DataFrame({"i": 1.0, "case": d["case"], "age": (d["age"] - d["age"].mean()) / d["age"].std(),
                                  "male": (d["sex"] == "M").astype(float),
                                  "pmi": (d["pmi_h"] - d["pmi_h"].mean()) / d["pmi_h"].std()})
                if d["origin"].nunique() > 1:
                    X = X.join(pd.get_dummies(d["origin"], drop_first=True).astype(float))
                X = X.values
                if np.linalg.matrix_rank(X) < X.shape[1]:
                    continue
                Ls = np.vstack([[gene_mean(u, s, components(l)) for u in ok] for l in g["ligand_complex"]])
                Rs = np.vstack([[gene_mean(u, t, components(r)) for u in ok] for r in g["receptor_complex"]])
                Y = np.sqrt(np.clip(Ls, 0, None) * np.clip(Rs, 0, None)).T          # units x interactions
                good = ~np.isnan(Y).any(axis=0)
                if good.sum() == 0:
                    continue
                Y = Y[:, good]
                XtXi = np.linalg.inv(X.T @ X)
                beta = XtXi @ X.T @ Y
                resid = Y - X @ beta
                dof = X.shape[0] - X.shape[1]
                s2 = (resid ** 2).sum(axis=0) / dof
                se = np.sqrt(s2 * XtXi[1, 1])
                tval = beta[1] / np.where(se > 0, se, np.nan)
                gg = g.iloc[np.where(good)[0]].copy()
                gg["region"], gg["beta"], gg["t"] = region, beta[1], tval
                gg["p"] = 2 * stats.t.sf(np.abs(tval), dof)
                gg["n_case"], gg["n_ref"] = int(d["case"].sum()), int((1 - d["case"]).sum())
                gg["mean_ref"] = Y[d["case"].values == 0].mean(axis=0)
                res.append(gg)
        if not res:
            continue
        R = pd.concat(res)
        k = ["source", "target", "ligand_complex", "receptor_complex"]
        w = R.pivot_table(index=k, columns="region", values=["beta", "t", "p"])
        w.columns = [f"{a_}_{b}" for a_, b in w.columns]
        w = w.dropna().reset_index()
        w["z_comb"] = (w["t_Putamen"].apply(lambda x: stats.norm.isf(stats.t.sf(abs(x), 20)) * np.sign(x) if False else x)
                       + w["t_Caudate"]) / np.sqrt(2)
        zp = np.sign(w["beta_Putamen"]) * stats.norm.isf(w["p_Putamen"] / 2)
        zc = np.sign(w["beta_Caudate"]) * stats.norm.isf(w["p_Caudate"] / 2)
        w["z_comb"] = (zp + zc) / np.sqrt(2)
        w["p_comb"] = 2 * stats.norm.sf(np.abs(w["z_comb"]))
        w["q"] = stats.false_discovery_control(w["p_comb"].values)
        w["same_sign"] = np.sign(w["beta_Putamen"]) == np.sign(w["beta_Caudate"])
        w["differential"] = (w["q"] < 0.05) & w["same_sign"]
        w["direction"] = np.where(w["z_comb"] > 0, f"higher in {case}", f"higher in {ref}")
        w.to_csv(OUT / f"differential_{name}.csv.gz", index=False)
        summary.append(dict(contrast=name, n_tested=len(w), n_differential=int(w["differential"].sum()),
                            n_up=int((w["differential"] & (w["z_comb"] > 0)).sum()),
                            n_down=int((w["differential"] & (w["z_comb"] < 0)).sum())))
        print(summary[-1], flush=True)
    pd.DataFrame(summary).to_csv(OUT / "differential_summary.csv", index=False)


if __name__ == "__main__":
    main()
