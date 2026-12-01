"""Reviewer 1, comment 11: do our astrocyte and microglia states re-appear in independent datasets that have no
published subtype annotation, and are they PD-associated there?

Datasets: Menon et al. 2026 PD multiome atlas, putamen (author major cell types); Xu et al. 2023 putamen (GSE161045;
cell types assigned by markers as in step 06); Smajić et al. 2022 midbrain (GSE157783; author major cell types).
Per dataset and population (astrocytes, microglia; <= 40,000 nuclei sampled evenly across donors):
 1. Independent clustering of the external nuclei: normalisation (1e4) + log1p, 3,000 highly variable genes, 30
    principal components, kNN (k = 15), Leiden (resolution 0.5); no donor correction (donor-concentrated states kept).
 2. Label transfer ours -> external: multinomial logistic regression on the shared highly variable genes, each gene
    standardised within its dataset, trained on our nuclei (stored log-expression, <= 3,000 per subpopulation).
    Fraction of each external cluster assigned to each of our states.
 3. Signatures both ways: our top-50 markers per subpopulation (29b) scored in the external nuclei (mean per external
    cluster, z across clusters), and the top-50 markers of each external cluster scored in our nuclei.
 4. Disease association: per donor, fraction of nuclei transferred to each state; PD vs control (Mann–Whitney U).
Usage: python 29e_external_state_benchmark.py <menon2026_putamen|xu2023_putamen|smajic2022_midbrain>
Outputs results/29_annotation_benchmark/external/<dataset>_*.csv
"""
import importlib.util
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from scipy import stats
from sklearn.linear_model import LogisticRegression
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, GLIA_H5AD, DATA

OUT = RESULTS / "29_annotation_benchmark" / "external"; OUT.mkdir(parents=True, exist_ok=True)
EXT = DATA / "external_validation"
ORDER = {"Astrocytes": ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"], "Microglia": ["MH", "MH_HSP", "DAM", "M1"]}
CAP, SEED = 40000, 0


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def loader06():
    spec = importlib.util.spec_from_file_location("ext06", next(__import__("pathlib").Path(__file__).resolve().parents[1].glob("*/06a_external_build_and_score.py")))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def load(name):
    """Return counts AnnData with obs: donor, condition, celltype (Astrocytes / Microglia / other)."""
    if name == "menon2026_putamen":
        a = ad.read_h5ad(EXT / "menon2026" / "menon2026_complete_rna.h5ad", backed="r")
        keep = (a.obs.region.astype(str) == "PUT") & a.obs.author_cell_type.isin(["Astrocyte", "Microglia"])
        a = a[keep.to_numpy()].to_memory()
        if a.raw is not None:
            a = ad.AnnData(a.raw.X, obs=a.obs, var=a.raw.var)
        a.var_names = a.var["feature_name"].astype(str) if "feature_name" in a.var else a.var_names
        a.var_names_make_unique()
        a.obs["donor"] = a.obs.donor_id.astype(str)
        a.obs["condition"] = np.where(a.obs.disease.astype(str) == "normal", "Control", "PD")
        a.obs["celltype"] = a.obs.author_cell_type.astype(str).map({"Astrocyte": "Astrocytes", "Microglia": "Microglia"})
        return a
    m = loader06()
    if name == "xu2023_putamen":
        m.OUTD = OUT; a = m.load_xu2023_putamen()
        b = m.annotate_by_markers(a)
        a = a[b.obs_names].copy(); a.obs["celltype"] = b.obs.given_celltype.astype(str).values
        a = a[a.obs.condition.isin(["PD", "Control"])].copy()
        return a
    if name == "smajic2022_midbrain":
        a = m.load_smajic2022_midbrain()
        a.obs["celltype"] = a.obs.given_celltype.astype(str)
        return a
    raise ValueError(name)


def lognorm(a):
    a = a.copy()
    x = a.X
    if sp.issparse(x) and np.allclose(x[:200].data, np.round(x[:200].data)) or (not sp.issparse(x) and np.allclose(x[:200], np.round(x[:200]))):
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    return a


def zgenes(a, genes):
    x = a[:, genes].X
    x = x.toarray() if sp.issparse(x) else np.asarray(x)
    return (x - x.mean(0)) / (x.std(0) + 1e-6)


def main():
    name = sys.argv[1]
    rng = np.random.default_rng(SEED)
    E = load(name)
    log(f"{name}: {E.n_obs} nuclei; cell types {E.obs.celltype.value_counts().to_dict()}; donors {E.obs.groupby('condition').donor.nunique().to_dict()}")
    A = ad.read_h5ad(GLIA_H5AD, backed="r")
    rows_t, rows_s, rows_d, rows_c = [], [], [], []
    for pop in ["Astrocytes", "Microglia"]:
        e = E[E.obs.celltype == pop]
        per = max(1, CAP // e.obs.donor.nunique())
        idx = np.concatenate([rng.choice(np.where(e.obs.donor.values == d)[0], min(per, (e.obs.donor.values == d).sum()), replace=False) for d in e.obs.donor.unique()])
        e = lognorm(e[np.sort(idx)].copy())
        sc.pp.highly_variable_genes(e, n_top_genes=3000, flavor="seurat")
        sc.pp.pca(e, n_comps=30, mask_var="highly_variable", random_state=SEED)
        sc.pp.neighbors(e, n_neighbors=15, random_state=SEED)
        sc.tl.leiden(e, resolution=0.5, random_state=SEED, flavor="igraph", n_iterations=2, key_added="ext_cluster")
        e.obs["ext_cluster"] = ("c" + e.obs.ext_cluster.astype(str)).astype("category")
        sc.tl.rank_genes_groups(e, "ext_cluster", method="wilcoxon", n_genes=200)
        ext_mk = {}
        for c in e.obs.ext_cluster.cat.categories:
            r = sc.get.rank_genes_groups_df(e, c)
            ext_mk[c] = r[(r.logfoldchanges > 0.5) & (r.pvals_adj < 0.05)].head(50).names.tolist()
            rows_c.append(dict(dataset=name, population=pop, ext_cluster=c, n=int((e.obs.ext_cluster == c).sum()), top_markers=", ".join(ext_mk[c][:10])))
        ours = A[A.obs.population == pop].to_memory()
        y = ours.obs.subpopulations.astype(str).to_numpy()
        hv = [g for g in e.var_names[e.var.highly_variable] if g in ours.var_names]
        Xo, Xe = zgenes(ours, hv), zgenes(e, hv)
        tr = np.concatenate([rng.choice(np.where(y == c)[0], min(3000, (y == c).sum()), replace=False) for c in ORDER[pop]])
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.1).fit(Xo[tr], y[tr])
        e.obs["our_state"] = clf.predict(Xe)
        ct = pd.crosstab(e.obs.ext_cluster, e.obs.our_state, normalize="index").reindex(columns=ORDER[pop], fill_value=0)
        for c in ct.index:
            for s in ct.columns:
                rows_t.append(dict(dataset=name, population=pop, ext_cluster=c, our_state=s, fraction=ct.loc[c, s]))
        log(f"{pop}: {len(hv)} genes, {e.obs.ext_cluster.nunique()} external clusters\n{ct.round(2).to_string()}")
        # signatures both ways
        our_mk = pd.read_csv(RESULTS / "29_annotation_benchmark" / f"ref_our_markers_{pop}.csv")
        for s in ORDER[pop]:
            g = [x for x in our_mk[s].dropna() if x in e.var_names]
            if len(g) >= 5:
                sc.tl.score_genes(e, g, score_name="_s", random_state=SEED)
                m = e.obs.groupby("ext_cluster", observed=True)["_s"].mean()
                for c, v in ((m - m.mean()) / (m.std() + 1e-9)).items():
                    rows_s.append(dict(dataset=name, population=pop, direction="our_signature_in_external", signature=s, group=c, z=v))
        ours.obs["sub"] = y
        for c, genes in ext_mk.items():
            g = [x for x in genes if x in ours.var_names]
            if len(g) >= 5:
                sc.tl.score_genes(ours, g, score_name="_s", random_state=SEED)
                m = ours.obs.groupby("sub")["_s"].mean().reindex(ORDER[pop])
                for s, v in ((m - m.mean()) / (m.std() + 1e-9)).items():
                    rows_s.append(dict(dataset=name, population=pop, direction="external_signature_in_ours", signature=c, group=s, z=v))
        # disease association of transferred states (per donor)
        fr = pd.crosstab(e.obs.donor, e.obs.our_state, normalize="index").reindex(columns=ORDER[pop], fill_value=0)
        cond = e.obs.drop_duplicates("donor").set_index("donor").condition.reindex(fr.index)
        for s in ORDER[pop]:
            a_, b_ = fr.loc[cond == "PD", s], fr.loc[cond == "Control", s]
            p = stats.mannwhitneyu(a_, b_).pvalue if len(a_) >= 3 and len(b_) >= 3 else np.nan
            rows_d.append(dict(dataset=name, population=pop, our_state=s, n_PD=len(a_), n_Control=len(b_),
                               median_PD=a_.median(), median_Control=b_.median(), p_mwu=p))
        fr.assign(condition=cond).to_csv(OUT / f"{name}_{pop}_donor_fractions.csv")
    pd.DataFrame(rows_t).to_csv(OUT / f"{name}_transfer.csv", index=False)
    pd.DataFrame(rows_s).to_csv(OUT / f"{name}_signatures.csv", index=False)
    pd.DataFrame(rows_c).to_csv(OUT / f"{name}_clusters.csv", index=False)
    D = pd.DataFrame(rows_d); D.to_csv(OUT / f"{name}_disease.csv", index=False)
    print(D.round(4).to_string(), flush=True)
    log("done")


if __name__ == "__main__":
    main()
