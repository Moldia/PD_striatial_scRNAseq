"""Module consistency across datasets (before projection) + why Reactive is weaker in external data.

Per dataset (our striatum, Fullard, Xu, Kamath, Smajic, Wang, Martirosyan, Zhu) and cell type (cell-type-specific
modules: astro UPR m1 / Reactive m3 (+m22, m4); microglia UPR m9 / Reactive m5 (+m8, m15)):
 A. Gene coverage: module genes present / expressed in the dataset.
 B. Coherence on metacells (20 cells pooled within donor x region; <= 3000 metacells): mean pairwise Spearman of
    module genes vs 100 expression-matched random sets; item-rest correlation; UPR x Reactive cross-block correlation.
    Gene x gene correlation matrices of the main UPR + Reactive modules are saved for heatmaps.
 C. PD association per module at unit level: mean difference (MWU) and UPPER TAIL (fraction of PD units above the
    control 90th percentile; binomial test vs 10%) — a minority programme dilutes means but not tails.
 D. Fullard only: PD effect per region for each module (is microglia more conserved across regions than astrocytes?).
Usage: python 16_module_consistency_and_reactive.py <dataset>
Outputs results/16_module_consistency/<dataset>__*.csv|parquet
"""
import sys
import importlib
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA, MODULES_SC, GLIA_H5AD, glia_counts

OUT = RESULTS / "16_module_consistency"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(0)
MODS = {"Astrocytes": {"UPR (m1)": 1, "Reactive (m3)": 3, "Reactive alt (m22)": 22, "m4 (AR1-like)": 4},
        "Microglia": {"UPR (m9)": 9, "Reactive (m5)": 5, "Reactive alt (m8)": 8, "Reactive alt (m15)": 15}}
MAIN = {"Astrocytes": ("UPR (m1)", "Reactive (m3)"), "Microglia": ("UPR (m9)", "Reactive (m5)")}
MC_SIZE, MAX_MC = 20, 3000


def module_genes(ct, num):
    sub = "astrocytes" if ct == "Astrocytes" else "microglia"
    return pd.read_csv(MODULES_SC / sub / f"module{num}.csv")["Gene"].tolist()


def load(dataset, ct):
    """return counts (cells x genes, csr), var_names, obs[unit, condition, region]"""
    if dataset == "this_study_striatum":
        a = ad.read_h5ad(GLIA_H5AD, backed="r")
        a = a[a.obs["population"] == ct].to_memory()
        obs = pd.DataFrame({"unit": a.obs.Subject.astype(str) + "|" + a.obs.Region.astype(str),
                            "condition": a.obs.Condition.astype(str), "region": a.obs.Region.astype(str)}, index=a.obs_names)
        return glia_counts(a), a.var_names, obs   # counts rebuilt from X for oligodendrocytes, astrocytes, EpCs (layers["counts"] is wrong for them; step 38)
    if dataset == "fullard2024_multiregion":
        f = "astro_with_modules.h5ad" if ct == "Astrocytes" else "micro_with_modules.h5ad"
        a = ad.read_h5ad(DATA / "multiregion_sc" / f)
        X = a.layers["raw"] if "raw" in a.layers else a.X
        obs = pd.DataFrame({"unit": a.obs.donor_id.astype(str) + "|" + a.obs.tissue.astype(str),
                            "condition": np.where(a.obs.disease.astype(str) == "normal", "Control", "PD"),
                            "region": a.obs.tissue.astype(str)}, index=a.obs_names)
        return sp.csr_matrix(X), a.var_names, obs
    if dataset == "menon2026":       # cached counts (script 33): astro/micro of putamen, substantia nigra, cingulate, middle temporal gyrus
        a = ad.read_h5ad(DATA / "external_validation" / "menon2026" / f"menon_{'astro' if ct == 'Astrocytes' else 'micro'}_counts.h5ad")
        obs = pd.DataFrame({"unit": a.obs.donor.astype(str) + "|" + a.obs.region.astype(str), "condition": a.obs.condition.astype(str).values,
                            "region": a.obs.region.astype(str)}, index=a.obs_names)
        return sp.csr_matrix(a.X), a.var_names, obs
    m06 = importlib.import_module("06a_external_build_and_score")
    a = getattr(m06, f"load_{dataset}")()
    cs = pd.read_parquet(RESULTS / "06_external" / dataset / "cell_scores.parquet")
    keep = cs.index[cs.given_celltype == ct].intersection(a.obs_names)
    a = a[keep]
    cond = a.obs.condition.astype(str)
    cond = np.where(cond.str.contains("Parkinson|^PD", case=False), "PD", np.where(cond.str.contains("control|ctrl|normal", case=False), "Control", cond))
    obs = pd.DataFrame({"unit": a.obs.donor.astype(str) + "|" + a.obs.region.astype(str), "condition": cond,
                        "region": a.obs.region.astype(str)}, index=a.obs_names)
    return sp.csr_matrix(a.X), a.var_names, obs


def metacells(X, obs):
    groups, meta = [], []
    for u, idx in obs.groupby("unit").indices.items():
        idx = RNG.permutation(idx)
        for k in range(0, len(idx) - MC_SIZE + 1, MC_SIZE):
            groups.append(idx[k:k + MC_SIZE]); meta.append(u)
    if len(groups) > MAX_MC:
        sel = RNG.choice(len(groups), MAX_MC, replace=False)
        groups = [groups[i] for i in sel]; meta = [meta[i] for i in sel]
    rows = np.concatenate([[i] * len(g) for i, g in enumerate(groups)]); cols = np.concatenate(groups)
    ind = sp.csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(len(groups), X.shape[0]))
    M = np.asarray((ind @ X).todense(), dtype=float)
    M = np.log2(M / M.sum(1, keepdims=True) * 1e6 + 1)
    return M, np.array(meta)


def pseudobulk(X, obs, min_cells=30):
    u = pd.Categorical(obs.unit); n = len(u.categories)
    ind = sp.csr_matrix((np.ones(len(u)), (u.codes, np.arange(len(u)))), shape=(n, len(u)))
    P = np.asarray((ind @ X).todense(), dtype=float)
    nc = np.bincount(u.codes, minlength=n); keep = nc >= min_cells
    P = np.log2(P[keep] / P[keep].sum(1, keepdims=True) * 1e6 + 1)
    meta = obs.drop_duplicates("unit").set_index("unit").loc[np.asarray(u.categories)[keep]]
    return P, meta


def main(dataset):
    rows_cov, rows_coh, rows_pd, rows_reg, unit_tabs = [], [], [], [], []
    for ct in ["Astrocytes", "Microglia"]:
        X, var, obs = load(dataset, ct)
        var = pd.Index(var)
        print(dataset, ct, X.shape, obs.unit.nunique(), flush=True)
        if X.shape[0] < 200:
            continue
        M, mc_unit = metacells(X, obs)
        expressed = M.mean(0) > 0.5
        ranks = pd.DataFrame(M[:, expressed], columns=var[expressed]).rank()
        bins = pd.qcut(pd.Series(M[:, expressed].mean(0), index=var[expressed]).rank(method="first"), 20, labels=False)
        def mean_rho(gs):
            C = np.corrcoef(ranks[gs].values.T); return np.nanmean(C[np.triu_indices(len(gs), 1)])
        genesets = {}
        for name, num in MODS[ct].items():
            g = module_genes(ct, num)
            present = [x for x in g if x in var]; expr = [x for x in present if x in ranks.columns]
            genesets[name] = expr
            rows_cov.append(dict(dataset=dataset, celltype=ct, module=name, n_module=len(g), n_present=len(present),
                                 n_expressed=len(expr), frac_expressed=len(expr) / len(g)))
            if len(expr) < 5:
                continue
            real = mean_rho(expr)
            null = np.array([mean_rho(list(dict.fromkeys(RNG.choice(bins.index[bins == b]) for b in bins[expr])))
                             for _ in range(100)])
            null = null[~np.isnan(null)]
            sc_ = ranks[expr]; item = [stats.spearmanr(sc_[x], sc_.drop(columns=x).mean(1))[0] for x in expr]
            rows_coh.append(dict(dataset=dataset, celltype=ct, module=name, n_genes=len(expr), mean_rho=real,
                                 null_mean=null.mean(), null_q95=np.quantile(null, .95),
                                 p_emp=(1 + (null >= real).sum()) / (1 + len(null)),
                                 z_vs_null=(real - null.mean()) / (null.std() + 1e-9),
                                 frac_item_rest_pos=float(np.mean(np.array(item) > 0)), n_metacells=M.shape[0]))
        u, r = MAIN[ct]
        if len(genesets[u]) >= 5 and len(genesets[r]) >= 5:
            union = genesets[u] + [g for g in genesets[r] if g not in genesets[u]]
            C = pd.DataFrame(np.corrcoef(ranks[union].values.T), index=union, columns=union)
            C.to_parquet(OUT / f"{dataset}__{ct}__corr_main_modules.parquet")
            cross = C.loc[genesets[u], genesets[r]].values.mean()
            rows_coh.append(dict(dataset=dataset, celltype=ct, module="UPR x Reactive (cross-block)", mean_rho=cross,
                                 n_genes=len(union), n_metacells=M.shape[0]))
        # C: PD association at unit level (pseudobulk module means of z-scored genes)
        P, meta = pseudobulk(X, obs)
        Pz = (P - P.mean(0)) / (P.std(0) + 1e-9)
        for name, gs in genesets.items():
            idx = [var.get_loc(g) for g in gs if g in var]
            if len(idx) < 5 or meta.condition.nunique() < 2:
                continue
            s = pd.Series(Pz[:, idx].mean(1), index=meta.index)
            unit_tabs.append(pd.DataFrame({"dataset": dataset, "celltype": ct, "module": name, "unit": meta.index,
                                           "condition": meta.condition.values, "region": meta.region.values, "score_z": s.values}))
            pdv, ct_ = s[meta.condition == "PD"], s[meta.condition == "Control"]
            if len(pdv) < 3 or len(ct_) < 3:
                continue
            thr = ct_.quantile(0.9); k = int((pdv > thr).sum())
            rows_pd.append(dict(dataset=dataset, celltype=ct, module=name, n_pd=len(pdv), n_ctrl=len(ct_),
                                mean_diff_z=pdv.mean() - ct_.mean(), p_mwu=stats.mannwhitneyu(pdv, ct_).pvalue,
                                frac_pd_above_ctrl_p90=k / len(pdv),
                                p_upper_tail_binom=stats.binomtest(k, len(pdv), 0.1, alternative="greater").pvalue))
            if dataset in ("fullard2024_multiregion", "menon2026", "this_study_striatum"):
                for reg in meta.region.unique():
                    m_ = meta.region == reg
                    a_, b_ = s[m_ & (meta.condition == "PD")], s[m_ & (meta.condition == "Control")]
                    if len(a_) > 2 and len(b_) > 2:
                        rows_reg.append(dict(celltype=ct, module=name, region=reg, n_pd=len(a_), n_ctrl=len(b_),
                                             mean_diff_z=a_.mean() - b_.mean(), p_mwu=stats.mannwhitneyu(a_, b_).pvalue,
                                             frac_pd_above_ctrl_p90=float((a_ > b_.quantile(0.9)).mean())))
    if unit_tabs:
        pd.concat(unit_tabs).to_csv(OUT / f"{dataset}__unit_scores.csv", index=False)
    pd.DataFrame(rows_cov).to_csv(OUT / f"{dataset}__coverage.csv", index=False)
    pd.DataFrame(rows_coh).to_csv(OUT / f"{dataset}__coherence.csv", index=False)
    pd.DataFrame(rows_pd).to_csv(OUT / f"{dataset}__pd_association.csv", index=False)
    if rows_reg:
        pd.DataFrame(rows_reg).to_csv(OUT / f"{dataset}__fullard_per_region.csv", index=False)    # (name kept for Fullard; written for every multi-region dataset)
        pd.DataFrame(rows_reg).assign(dataset=dataset).to_csv(OUT / f"{dataset}__per_region.csv", index=False)
    print(pd.DataFrame(rows_coh).round(3).to_string(), pd.DataFrame(rows_pd).round(4).to_string(), sep="\n", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
