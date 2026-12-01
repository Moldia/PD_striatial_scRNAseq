"""R2 minor 2 — subventricular zone cells (SVZCs): inputs for DE within the SVZC population (caudate only; the putamen
has a median of 4 SVZCs per sample).

Same layout and covariates as 05a (counts.mtx, genes.txt, cells.csv, pseudobulk_counts.csv.gz, units.csv), so
05b_mast_edger.R runs unchanged on results/41_svzc/inputs/SVZCs_Caudate (PD_vs_Control, UPR_vs_Other, Reactive_vs_Other).
Also writes per-cell UPR/Reactive module scores of SVZCs and per-sample SVZC counts and fractions (with and without
SVZCs in the astrocyte denominator used for the AR1/AR2 classification).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.io
import scipy.sparse as sp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS, CELL_SCORES, load_metadata, load_cell_obs, glia_counts

OUT = RESULTS / "41_svzc"
D = OUT / "inputs" / "SVZCs_Caudate"
D.mkdir(parents=True, exist_ok=True)
MAX_PER_UNIT = 500
MIN_PCT = 0.05
RNG = np.random.default_rng(0)
T0 = 0.10


def classification_with_without_svzc():
    o = load_cell_obs()
    a = o[o.population == "Astrocytes"]
    c = pd.crosstab(a.unit, a.subpopulations)
    U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)

    def rule(den):
        f1, f2 = c["AR1"] / den, c["AR2"] / den
        return pd.Series(np.where(f1 > T0, "UPR", np.where(f2 > T0, "Reactive", "Other")), index=c.index)
    d = pd.DataFrame({"n_astro": c.sum(1), "n_SVZCs": c["SVZCs"], "svzc_frac_astro": c["SVZCs"] / c.sum(1),
                      "rule_svzc_included": rule(c.sum(1)), "rule_svzc_excluded": rule(c.drop(columns="SVZCs").sum(1))})
    d = d.join(U[["Subject", "Region", "Condition", "final_group"]])
    d.to_csv(OUT / "svzc_per_sample.csv")


def main():
    classification_with_without_svzc()
    meta = load_metadata()
    groups = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv",
                         index_col=0)["final_group"]
    sc = pd.read_parquet(CELL_SCORES)
    sc[sc.subpopulations == "SVZCs"].to_csv(OUT / "svzc_cell_module_scores.csv.gz")
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    m = ((a.obs["population"] == "Astrocytes") & (a.obs["subpopulations"] == "SVZCs") &
         (a.obs["Region"] == "Caudate")).values
    sub = a[m].to_memory()
    X = glia_counts(sub)
    o = sub.obs[["Subject", "Region", "Condition", "subpopulations", "population"]].astype(str).copy()
    o["unit"] = o["Subject"] + "_" + o["Region"]
    units = o["unit"].values
    uniq = pd.unique(units)
    ind = sp.csr_matrix((np.ones(len(units)), (pd.Categorical(units, uniq).codes, np.arange(len(units)))),
                        shape=(len(uniq), len(units)))
    pb = (ind @ X).toarray()
    keep = np.sort(np.concatenate([RNG.permutation(np.where(units == u)[0])[:MAX_PER_UNIT] for u in uniq]))
    o2, X2 = o.iloc[keep].copy(), X[keep]
    gk = np.asarray((X2 > 0).mean(axis=0)).ravel() >= MIN_PCT
    genes = np.asarray(sub.var_names)[gk]
    X2 = X2[:, gk]
    o2["cdr"] = np.asarray((X2 > 0).mean(axis=1)).ravel()
    o2["libsize"] = np.asarray(X2.sum(axis=1)).ravel()

    def add_cov(df):
        df = df.join(meta[["age", "sex", "pmi_h", "origin"]], on="Subject")
        df["pmi_imputed"] = df["pmi_h"].isna()
        df["pmi_h"] = df["pmi_h"].fillna(meta["pmi_h"].median())
        df["final_group"] = df["unit"].map(groups).fillna("NA")
        return df
    o2 = add_cov(o2.drop(columns="population"))
    scipy.io.mmwrite(str(D / "counts.mtx"), sp.csr_matrix(X2.T))
    pd.Series(genes).to_csv(D / "genes.txt", index=False, header=False)
    o2.to_csv(D / "cells.csv")
    pbdf = pd.DataFrame(pb.T, index=sub.var_names, columns=uniq)
    pbdf.loc[pbdf.sum(axis=1) > 0].to_csv(D / "pseudobulk_counts.csv.gz")
    u = o.drop_duplicates("unit")[["unit", "Subject", "Region", "Condition"]]
    u["n_cells"] = pd.Series(units).value_counts().reindex(u.unit).values
    add_cov(u).set_index("unit").to_csv(D / "units.csv")
    print(f"SVZCs caudate: {m.sum()} nuclei, {len(o2)} for MAST, {gk.sum()} genes, {len(uniq)} samples")
    print(o2.drop_duplicates("unit").groupby(["Condition", "final_group"]).size())


if __name__ == "__main__":
    main()
