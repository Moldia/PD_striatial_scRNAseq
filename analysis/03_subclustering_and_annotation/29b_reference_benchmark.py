"""Reviewer 1, comment 11: benchmark of the astrocyte and microglia subpopulations against public references.

References (local copies): Martirosyan et al. 2024 (PD and control substantia nigra; astrocyte and microglia
subtypes astrocytes0–5, microglia0–5) and Siletti et al. 2023 (human brain atlas, non-neuronal cells; astrocyte and
microglia subclusters from putamen and body of caudate nucleus, >= 100 nuclei; striatal microglia form a single
subcluster in Siletti, so only astrocytes are compared there).
Per population (astrocytes, microglia):
 1. Signature correspondence in both directions: top 50 markers of each reference subtype (Wilcoxon vs the other
    subtypes of the same lineage in the reference, log2FC > 0.5, adjusted p < 0.05) scored in our nuclei
    (scanpy score_genes on adata.X) -> mean score per our subpopulation, z-scored across subpopulations; and our top
    50 markers per subpopulation scored in the reference nuclei -> mean score per reference subtype.
 2. Label transfer reference -> ours: multinomial logistic regression on shared highly variable genes (each gene
    standardised within its dataset), trained on reference nuclei (<= 3,000 per subtype), applied to our nuclei;
    fraction of each of our subpopulations assigned to each reference subtype.
Outputs results/29_annotation_benchmark/ref_*.csv
"""
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

GLIA = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
PUB = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/published_datasets")
OUT = RESULTS / "29_annotation_benchmark"; OUT.mkdir(parents=True, exist_ok=True)
SEED = 0


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def refs():
    m = ad.read_h5ad(PUB / "adata_martirosyan.h5ad")
    m.var_names_make_unique()
    out = {}
    for pop, pref in [("Astrocytes", "astrocytes"), ("Microglia", "microglia")]:
        x = m[m.obs.SUBTYPES.astype(str).str.startswith(pref)].copy()
        x.obs["ref_label"] = x.obs.SUBTYPES.astype(str)
        out[("Martirosyan", pop)] = x
    s = ad.read_h5ad(PUB / "siletti_non_neuronal.h5ad", backed="r")
    keep = s.obs.tissue.isin(["putamen", "body of caudate nucleus"]) & s.obs.supercluster_term.isin(["Astrocyte", "Microglia"])
    s = s[keep.to_numpy()].to_memory()
    s.var_names = s.var["Gene"].astype(str) if "Gene" in s.var else s.var_names
    s.var_names_make_unique()
    for pop, sup in [("Astrocytes", "Astrocyte"), ("Microglia", "Microglia")]:
        x = s[s.obs.supercluster_term == sup].copy()
        x.obs["ref_label"] = "S" + x.obs.subcluster_id.astype(str)
        vc = x.obs.ref_label.value_counts()
        x = x[x.obs.ref_label.isin(vc[vc >= 100].index)].copy()
        out[("Siletti_striatum", pop)] = x
    for k, x in out.items():
        sc.pp.normalize_total(x, target_sum=1e4); sc.pp.log1p(x)
        log(f"{k}: {x.n_obs} nuclei, {x.obs.ref_label.nunique()} subtypes")
    return out


def markers(a, key, n=50):
    sc.tl.rank_genes_groups(a, key, method="wilcoxon", n_genes=300)
    res = {}
    for c in a.obs[key].cat.categories:
        r = sc.get.rank_genes_groups_df(a, c)
        res[c] = r[(r.logfoldchanges > 0.5) & (r.pvals_adj < 0.05)].head(n).names.tolist()
    return res


def score_matrix(target, target_key, sigs):
    rows = {}
    for name, genes in sigs.items():
        g = [x for x in genes if x in target.var_names]
        if len(g) < 5:
            continue
        sc.tl.score_genes(target, g, score_name="_s", random_state=SEED)
        rows[name] = target.obs.groupby(target_key, observed=True)["_s"].mean()
    M = pd.DataFrame(rows).T          # signatures x target groups
    return M.sub(M.mean(1), axis=0).div(M.std(1) + 1e-9, axis=0)


def zgenes(a, genes):
    x = a[:, genes].X
    x = x.toarray() if sp.issparse(x) else np.asarray(x)
    return (x - x.mean(0)) / (x.std(0) + 1e-6)


def main():
    rng = np.random.default_rng(SEED)
    A = ad.read_h5ad(GLIA)
    R = refs()
    corr_rows, transfer_rows = [], []
    for pop in ["Astrocytes", "Microglia"]:
        ours = A[A.obs.population == pop].copy()
        ours.obs["sub"] = ours.obs.subpopulations.astype(str).astype("category")
        our_mk = markers(ours, "sub")
        pd.DataFrame({k: pd.Series(v) for k, v in our_mk.items()}).to_csv(OUT / f"ref_our_markers_{pop}.csv", index=False)
        for refname in ["Martirosyan", "Siletti_striatum"]:
            ref = R[(refname, pop)]
            if ref.obs.ref_label.nunique() < 2:
                log(f"{pop} vs {refname}: only {ref.obs.ref_label.nunique()} subtype(s) ({ref.n_obs} nuclei) - skipped")
                continue
            ref.obs["ref_label"] = ref.obs.ref_label.astype("category")
            ref_mk = markers(ref, "ref_label")
            pd.DataFrame({k: pd.Series(v) for k, v in ref_mk.items()}).to_csv(OUT / f"ref_markers_{refname}_{pop}.csv", index=False)
            M1 = score_matrix(ours, "sub", ref_mk)                 # reference signatures x our subpopulations
            M2 = score_matrix(ref, "ref_label", our_mk)            # our signatures x reference subtypes
            for M, direction in [(M1, "reference_signature_in_ours"), (M2, "our_signature_in_reference")]:
                for sig in M.index:
                    for grp in M.columns:
                        corr_rows.append(dict(population=pop, reference=refname, direction=direction, signature=sig, group=grp, z=M.loc[sig, grp]))
            # label transfer
            sc.pp.highly_variable_genes(ref, n_top_genes=3000, flavor="seurat")
            hv = [g for g in ref.var_names[ref.var.highly_variable] if g in ours.var_names]
            Xr, Xo = zgenes(ref, hv), zgenes(ours, hv)
            yr = ref.obs.ref_label.astype(str).to_numpy()
            tr = np.concatenate([rng.choice(np.where(yr == c)[0], min(3000, (yr == c).sum()), replace=False) for c in np.unique(yr)])
            clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.1).fit(Xr[tr], yr[tr])
            pred = clf.predict(Xo)
            ct = pd.crosstab(ours.obs["sub"].astype(str).to_numpy(), pred, normalize="index")
            for grp in ct.index:
                for lab in ct.columns:
                    transfer_rows.append(dict(population=pop, reference=refname, subpopulation=grp, ref_label=lab, fraction=ct.loc[grp, lab]))
            log(f"{pop} vs {refname}: {len(hv)} genes; transfer\n{ct.round(2).to_string()}")
            print(M1.round(2).to_string(), flush=True)
    pd.DataFrame(corr_rows).to_csv(OUT / "ref_signature_correspondence.csv", index=False)
    pd.DataFrame(transfer_rows).to_csv(OUT / "ref_label_transfer.csv", index=False)
    log("done")


if __name__ == "__main__":
    main()
