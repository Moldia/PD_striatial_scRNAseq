"""38d. Are obs (donor, sample) aligned with X in the glia object? Y-gene check per nucleus (step 38 audit).

The counts layer was misassigned between nuclei for astrocytes/EpCs (38a). If obs were misaligned with X in the same way,
nuclei would carry the X expression of a nucleus from another donor, often of the other sex.
XIST and UTY are not in this object (removed upstream), so the check is one-sided, on the Y genes that are present:
a nucleus is Y+ if any Y gene is detected. In female donors Y+ nuclei come only from ambient RNA/doublets (~0); in male
donors the Y+ rate is high. A misaligned obs shows as female samples with many Y+ nuclei and male samples with too few.
Positive control: the same call on layers['counts'] of the astrocytes, known to be shifted between nuclei.
Outputs results/38_counts_audit/sex_alignment_{by_population_batch,by_donor,by_sample}.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS, load_metadata, anon  # noqa: E402

OUT = RESULTS / "38_counts_audit"
Y_GENES = ["RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "ZFY", "UTY", "USP9Y", "NLGN4Y", "TXLNGY", "PCDH11Y", "TBL1Y", "TMSB4Y"]


def y_positive(M, yi):
    return np.asarray(sp.csr_matrix(M)[:, yi].sum(1)).ravel() > 0


def summarise(df, keys):
    g = df.groupby(keys + ["donor_sex"], observed=True)
    return g.agg(n_nuclei=("y_pos", "size"), y_pos_rate=("y_pos", "mean")).reset_index()


def main():
    meta = load_metadata(cohort_only=False)
    sex = meta["sex"].str.strip().str.upper().str[0].map({"M": "M", "F": "F"})
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    vn = pd.Index(a.var_names)
    present = [g for g in Y_GENES if g in vn]
    yi = vn.get_indexer(present)
    print("Y genes used:", present, flush=True)
    obs = a.obs[["Subject", "sample", "Batch", "population"]].astype(str).copy()
    obs["donor_sex"] = obs["Subject"].map(sex)
    print("donors without metadata sex:", sorted(obs.loc[obs.donor_sex.isna(), "Subject"].unique()), flush=True)
    if "Sex" in a.obs:
        osx = a.obs["Sex"].astype(str).str.strip().str.upper().str[0]
        print("obs Sex vs metadata sex, share of nuclei agreeing:", float((osx.values == obs.donor_sex.values).mean()), flush=True)
    ypos = np.zeros(a.n_obs, bool)
    ctrl = None
    pops = obs["population"].values
    for p in sorted(pd.unique(pops)):
        idx = np.where(pops == p)[0]
        sub = a[idx].to_memory()
        ypos[idx] = y_positive(sub.X, yi)
        if p == "Astrocytes":   # positive control: the counts layer, misassigned between nuclei
            ctrl = obs.iloc[idx].copy()
            ctrl["y_pos"] = y_positive(sub.layers["counts"], yi)
        print(p, len(idx), "Y+ share", round(ypos[idx].mean(), 3), flush=True)
        del sub
    obs["y_pos"] = ypos
    obs = obs[obs.donor_sex.notna()]
    pb = summarise(obs, ["population", "Batch"]).assign(matrix="X")
    if ctrl is not None:
        pb = pd.concat([pb, summarise(ctrl[ctrl.donor_sex.notna()], ["population", "Batch"])
                        .assign(matrix="layer_counts (positive control)")])
    pb.to_csv(OUT / "sex_alignment_by_population_batch.csv", index=False)
    bd = summarise(obs, ["Subject"])
    bd["donor"] = bd["Subject"].map(anon)
    bd.to_csv(OUT / "sex_alignment_by_donor.csv", index=False)
    bs = summarise(obs, ["Subject", "sample", "population"])
    if ctrl is not None:
        c = summarise(ctrl[ctrl.donor_sex.notna()], ["Subject", "sample", "population"])
        bs = bs.merge(c[["sample", "population", "y_pos_rate"]].rename(columns={"y_pos_rate": "y_pos_rate_layer"}),
                      on=["sample", "population"], how="left")
    bs["donor"] = bs["Subject"].map(anon)
    bs.to_csv(OUT / "sex_alignment_by_sample.csv", index=False)
    pd.set_option("display.width", 200)
    print(pb.pivot_table(index=["matrix", "population", "Batch"], columns="donor_sex", values="y_pos_rate").round(4).to_string(), flush=True)
    print(bd.pivot_table(index="donor_sex", values="y_pos_rate", aggfunc=["min", "median", "max"]).round(4).to_string(), flush=True)
    big = bs[bs.n_nuclei >= 20]
    print("female sample x population, >= 20 nuclei, Y+ rate > 0.05:", flush=True)
    print(big[(big.donor_sex == "F") & (big.y_pos_rate > 0.05)].round(3).to_string(index=False), flush=True)
    lo = big[big.donor_sex == "M"].y_pos_rate.quantile(0.05)
    print(f"male sample x population, >= 20 nuclei, Y+ rate below the male 5th percentile ({lo:.3f}):", flush=True)
    print(big[(big.donor_sex == "M") & (big.y_pos_rate < lo)].round(3).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
