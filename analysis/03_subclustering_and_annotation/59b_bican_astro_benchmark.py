"""Reviewer 1, comment 11 (extension): our astrocyte subpopulations vs the BICAN human basal ganglia astrocytes.

Reference: Fu et al. 2026, Cell, doi:10.1016/j.cell.2026.09.041 (HMBA-10xMultiome-BG, consensus taxonomy CCN20250428;
nuclei prepared by 59a). Healthy adult donors, striatum (caudate, putamen, nucleus accumbens) and extra-striatal basal
ganglia (globus pallidus, subthalamic nucleus, substantia nigra, VTA, ventral pallidum).

Reference labels at two levels:
 - cluster: human consensus-taxonomy clusters of Subclass 'Astrocyte' (Groups 'Astrocyte' and 'ImAstro'), >= 100 nuclei;
 - subgroup: the paper's three anatomical subgroups (striatal grey matter, extra-striatal grey matter, white matter)
   plus ImAstro. The cluster-to-subgroup assignment is not distributed with the data, so it is reconstructed per
   cluster from the dissected region and from the features the paper uses to define the subgroups: a cluster is
   'WM' when the fibrous/white-matter markers (GFAP, CD44, CRYAB mean z across clusters) are high (>= 1) and the
   protoplasmic markers (SLC1A2, GJA1 ... ) are low; otherwise 'STR-GM' when LHX2 (telencephalic identity) is
   expressed and most nuclei come from striatal dissections, 'extra-STR-GM' otherwise. The rule, the per-cluster
   features and the result are written out (bican_cluster_subgroups.csv) so the assignment can be checked.

Per level, as in 29b: (1) two-way signature correspondence (top 50 Wilcoxon markers, score_genes, z across groups);
(2) label transfer reference -> ours (multinomial logistic regression on shared reference HVGs, genes standardised
within each dataset, <= 3,000 training nuclei per label); (3) additionally the reference is restricted to striatal
dissections (caudate/putamen) for a region-matched transfer.
Outputs results/59_bican_astro/*.csv
"""
import importlib
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from sklearn.linear_model import LogisticRegression
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS
bm = importlib.import_module("29b_reference_benchmark")

GLIA = bm.GLIA
REF = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/published_datasets/bican_hmba_bg/bican_hmba_bg_human_astro.h5ad")
OUT = RESULTS / "59_bican_astro"; OUT.mkdir(parents=True, exist_ok=True)
SEED = 0
STRIATAL = ["caudate", "putamen", "accumbens"]
DORSAL = ["caudate", "putamen"]
WM_MARKERS = ["GFAP", "CD44", "CRYAB", "AQP4", "ID3"]
GM_MARKERS = ["SLC1A2", "GJA1", "SLC6A11", "GRM3", "SPARCL1"]
log = bm.log


def subsample(a, key, n, rng):
    idx = np.concatenate([rng.choice(np.where(a.obs[key].to_numpy() == c)[0], min(n, int((a.obs[key] == c).sum())), replace=False)
                          for c in a.obs[key].cat.categories])
    return a[np.sort(idx)].copy()


def assign_subgroups(ref):
    reg = ref.obs.region.astype(str).str.lower()
    ref.obs["striatal"] = reg.str.contains("|".join(STRIATAL))
    feats = pd.DataFrame(index=ref.obs.cluster.cat.categories)
    feats["group"] = ref.obs.groupby("cluster", observed=True).group.first()
    feats["n"] = ref.obs.cluster.value_counts()
    feats["frac_striatal"] = ref.obs.groupby("cluster", observed=True).striatal.mean()
    feats["top_region"] = ref.obs.groupby("cluster", observed=True).region.agg(lambda s: s.astype(str).value_counts().index[0])
    for g in ["LHX2"] + WM_MARKERS + GM_MARKERS:
        if g in ref.var_names:
            v = ref[:, g].X
            v = np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()
            feats[g] = pd.Series(v, index=ref.obs_names).groupby(ref.obs.cluster, observed=True).mean()
    z = (feats[[g for g in WM_MARKERS + GM_MARKERS + ["LHX2"] if g in feats]] - feats[[g for g in WM_MARKERS + GM_MARKERS + ["LHX2"] if g in feats]].mean()) / feats[[g for g in WM_MARKERS + GM_MARKERS + ["LHX2"] if g in feats]].std()
    feats["wm_z"] = z[[g for g in WM_MARKERS if g in z]].mean(1)
    feats["gm_z"] = z[[g for g in GM_MARKERS if g in z]].mean(1)
    feats["lhx2_z"] = z["LHX2"]

    def rule(r):
        if r.group == "ImAstro":
            return "ImAstro"
        if r.wm_z >= 1 and r.gm_z < 0:
            return "WM"
        if r.lhx2_z > -0.5 and r.frac_striatal >= 0.5:
            return "STR-GM"
        return "extra-STR-GM"
    feats["subgroup"] = feats.apply(rule, axis=1)
    return feats


def compare(ours, ref, key, tag, our_mk, rng, corr_rows, transfer_rows):
    ref = ref[ref.obs[key].isin(ref.obs[key].value_counts()[lambda s: s >= 100].index)].copy()
    ref.obs[key] = ref.obs[key].astype(str).astype("category")
    small = subsample(ref, key, 2000, rng)
    ref_mk = bm.markers(small, key)
    pd.DataFrame({k: pd.Series(v) for k, v in ref_mk.items()}).to_csv(OUT / f"bican_markers_{tag}.csv", index=False)
    M1 = bm.score_matrix(ours, "sub", ref_mk)
    M2 = bm.score_matrix(small, key, our_mk)
    for M, direction in [(M1, "reference_signature_in_ours"), (M2, "our_signature_in_reference")]:
        for s in M.index:
            for g in M.columns:
                corr_rows.append(dict(level=tag, direction=direction, signature=s, group=g, z=M.loc[s, g]))
    sc.pp.highly_variable_genes(small, n_top_genes=3000, flavor="seurat")
    hv = [g for g in small.var_names[small.var.highly_variable] if g in ours.var_names]
    tr = subsample(ref, key, 3000, rng)
    clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.1).fit(bm.zgenes(tr, hv), tr.obs[key].astype(str).to_numpy())
    Xo = bm.zgenes(ours, hv)
    pred = clf.predict(Xo)
    prob = clf.predict_proba(Xo).max(1)
    ct = pd.crosstab(ours.obs["sub"].astype(str).to_numpy(), pred, normalize="index")
    for g in ct.index:
        for lab in ct.columns:
            transfer_rows.append(dict(level=tag, subpopulation=g, ref_label=lab, fraction=ct.loc[g, lab]))
    pd.DataFrame({"sub": ours.obs["sub"].astype(str).values, "pred": pred, "prob": prob, "region": ours.obs.Region.astype(str).values},
                 index=ours.obs_names).to_csv(OUT / f"bican_transfer_per_nucleus_{tag}.csv.gz")
    log(f"{tag}: {len(hv)} genes, {ref.n_obs} ref nuclei\n{ct.round(2).to_string()}\n{M1.round(2).to_string()}")


def main():
    rng = np.random.default_rng(SEED)
    A = ad.read_h5ad(GLIA, backed="r")
    ours = A[(A.obs.population == "Astrocytes").to_numpy()].to_memory()
    ours.obs["sub"] = ours.obs.subpopulations.astype(str).astype("category")
    our_mk = pd.read_csv(bm.OUT / "ref_our_markers_Astrocytes.csv").to_dict("list")
    our_mk = {k: [g for g in v if isinstance(g, str)] for k, v in our_mk.items()}
    ref = ad.read_h5ad(REF)
    ref.layers["counts"] = ref.X.copy()
    sc.pp.normalize_total(ref, target_sum=1e4); sc.pp.log1p(ref)
    log(f"ours {ours.n_obs} astrocytes; BICAN {ref.n_obs} astrocytes, {ref.obs.donor_label.nunique()} donors")
    feats = assign_subgroups(ref)
    feats.to_csv(OUT / "bican_cluster_subgroups.csv")
    log(feats.round(2).to_string())
    ref.obs["subgroup"] = feats.loc[ref.obs.cluster.astype(str), "subgroup"].values
    ref.obs["subgroup"] = ref.obs.subgroup.astype("category")
    pd.crosstab([ref.obs.cluster, ref.obs.subgroup], ref.obs.region).to_csv(OUT / "bican_cluster_by_region.csv")
    corr_rows, transfer_rows = [], []
    compare(ours, ref, "subgroup", "subgroup", our_mk, rng, corr_rows, transfer_rows)
    compare(ours, ref, "cluster", "cluster", our_mk, rng, corr_rows, transfer_rows)
    dors = ref[ref.obs.region.astype(str).str.lower().str.contains("|".join(DORSAL)).to_numpy()].copy()
    compare(ours, dors, "cluster", "cluster_dorsal_striatum", our_mk, rng, corr_rows, transfer_rows)
    pd.DataFrame(corr_rows).to_csv(OUT / "bican_signature_correspondence.csv", index=False)
    pd.DataFrame(transfer_rows).to_csv(OUT / "bican_label_transfer.csv", index=False)
    log("done")


if __name__ == "__main__":
    main()
