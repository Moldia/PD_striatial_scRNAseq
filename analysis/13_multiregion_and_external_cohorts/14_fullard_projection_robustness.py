"""Is projecting module scores into the Fullard multiregion atlas justified? (R2.4, R1.12; user/reviewer concern)

Original approach (analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb): striatal Hotspot module gene lists scored
per cell with sc.tl.score_genes (mean module expression minus expression-matched control genes); GMM threshold on cells;
donor x region fraction of positive cells. This assumes module genes remain co-expressed in Fullard.

Checks here (astrocytes and microglia separately):
 1. COHERENCE: in Fullard donor x region pseudobulks (log-CPM), mean pairwise Spearman among module genes vs 200
    expression-matched random gene sets; item-rest correlation per gene (fraction of genes that track the module);
    block structure: within-UPR, within-Reactive and UPR-Reactive mean correlation.
 2. PER-GENE (no score): donor-level pseudobulk PD vs Control per gene (OLS on log-CPM with region; donor cluster-robust
    SE); fraction of module genes shifted in the striatal direction; rank-based enrichment (Mann-Whitney of module-gene
    t-statistics vs all genes).
 3. LABEL TRANSFER (no module assumption): logistic classifier trained on our annotated striatal subtypes
    (astro: A0/AR1/AR2/ARPs/WMAs; micro: MH/MH_HSP/DAM/M1) on shared genes; predict Fullard cells (prob >= 0.5 else
    'uncertain'); donor x region subtype fractions -> PD vs control, co-occurrence of AR1-/AR2-rich units,
    cross-region donor consistency (with region-shuffle null).
Outputs results/14_fullard_projection/*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
from scipy import stats
import statsmodels.formula.api as smf
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA, MODULES_SC, GLIA_H5AD, bh, glia_counts

OUT = RESULTS / "14_fullard_projection"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(0)
CFG = {"Astrocytes": dict(file="astro_with_modules.h5ad", sub="astrocytes", upr=1, reac=3,
                          subtypes=["A0", "AR1", "AR2", "ARPs", "WMAs"], upr_sub="AR1", reac_sub="AR2"),
       "Microglia": dict(file="micro_with_modules.h5ad", sub="microglia", upr=9, reac=5,
                         subtypes=["MH", "MH_HSP", "DAM", "M1"], upr_sub="MH_HSP", reac_sub="M1")}


def counts_of(a):
    for k in ["raw", "counts"]:
        if k in a.layers:
            return a.layers[k]
    if a.raw is not None:
        return a.raw[:, a.var_names].X
    return a.X


def pseudobulk(a, X):
    a.obs["unit"] = a.obs["donor_id"].astype(str) + "|" + a.obs["tissue"].astype(str)
    u = pd.Categorical(a.obs["unit"]); n = len(u.categories)
    ind = sp.csr_matrix((np.ones(a.n_obs), (u.codes, np.arange(a.n_obs))), shape=(n, a.n_obs))
    pb = np.asarray((ind @ X).todense()) if sp.issparse(X) else ind @ X
    ncell = np.bincount(u.codes, minlength=n)
    meta = a.obs.drop_duplicates("unit").set_index("unit").loc[u.categories, ["donor_id", "tissue", "disease"]]
    meta["n_cells"] = ncell
    keep = ncell >= 30
    pb, meta = pb[keep], meta[keep]
    cpm = pb / pb.sum(axis=1, keepdims=True) * 1e6
    return pd.DataFrame(np.log2(cpm + 1), index=meta.index, columns=a.var_names), meta


def coherence(L, genes_u, genes_r):
    rows = []
    expr_mean = L.mean(0)
    bins = pd.qcut(expr_mean.rank(method="first"), 20, labels=False)
    C = L.rank().corr()                      # Spearman via rank-Pearson
    def mean_r(gs):
        m = C.loc[gs, gs].values
        return m[np.triu_indices(len(gs), 1)].mean()
    for name, gs in [("UPR", genes_u), ("Reactive", genes_r)]:
        real = mean_r(gs)
        null = []
        for _ in range(200):
            rg = [RNG.choice(bins.index[bins == b]) for b in bins[gs]]
            null.append(mean_r(list(dict.fromkeys(rg))))
        score = L[gs].sub(L[gs].mean()).div(L[gs].std() + 1e-9).mean(1)
        item_rest = [stats.spearmanr(L[g], L[gs].drop(columns=g).mean(1))[0] for g in gs]
        null = np.array(null)[~np.isnan(null)]   # random sets containing zero-variance genes give NaN
        rows.append(dict(module=name, n_genes=len(gs), mean_pairwise_rho=real, null_mean=np.mean(null),
                         null_q95=np.quantile(null, 0.95), p_emp=(1 + np.sum(null >= real)) / (1 + len(null)),
                         frac_genes_item_rest_gt0=np.mean(np.array(item_rest) > 0),
                         frac_genes_item_rest_gt0_3=np.mean(np.array(item_rest) > 0.3)))
    cross = C.loc[genes_u, genes_r].values.mean()
    rows.append(dict(module="UPR x Reactive (cross-block mean rho)", n_genes=len(genes_u) + len(genes_r),
                     mean_pairwise_rho=cross))
    return pd.DataFrame(rows)


def per_gene(L, meta, genes_u, genes_r, ct):
    d = meta.copy(); d["PD"] = (d.disease.astype(str) != "normal").astype(int)
    expressed = L.columns[(L.mean(0) > 1)]
    tv = {}
    for g in expressed:
        dd = d.assign(y=L[g].values)
        m = smf.ols("y ~ PD + C(tissue)", dd).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(dd.donor_id)[0]})
        tv[g] = m.tvalues["PD"]
    t = pd.Series(tv)
    t.to_csv(OUT / f"{ct}_fullard_pergene_PD_t.csv", header=["t_PD"])
    rows = []
    for name, gs in [("UPR", genes_u), ("Reactive", genes_r)]:
        gs = [g for g in gs if g in t.index]
        rest = t.drop(gs)
        rows.append(dict(module=name, n_tested=len(gs), frac_t_positive=float((t[gs] > 0).mean()),
                         frac_t_gt2=float((t[gs] > 2).mean()), frac_t_lt_minus2=float((t[gs] < -2).mean()),
                         median_t=float(t[gs].median()), median_t_background=float(rest.median()),
                         p_mannwhitney_greater=stats.mannwhitneyu(t[gs], rest, alternative="greater").pvalue,
                         p_mannwhitney_two_sided=stats.mannwhitneyu(t[gs], rest).pvalue))
    return pd.DataFrame(rows)


def label_transfer(fa, ct, cfg):
    ref = ad.read_h5ad(GLIA_H5AD, backed="r")
    ref = ref[ref.obs["population"] == ct].to_memory()
    ref = ref[ref.obs["subpopulations"].isin(cfg["subtypes"])].copy()
    ref.X = glia_counts(ref)   # layers["counts"] is wrong for astrocytes (CHANGELOG 2026-10-21); fixed 2026-11-19
    shared = ref.var_names.intersection(fa.var_names)
    ref = ref[:, shared].copy()
    sc.pp.normalize_total(ref, target_sum=1e4); sc.pp.log1p(ref)
    sc.pp.highly_variable_genes(ref, n_top_genes=2000)
    hv = ref.var_names[ref.var.highly_variable]
    # balanced training sample
    idx = np.concatenate([RNG.permutation(np.where(ref.obs.subpopulations == s)[0])[:3000] for s in cfg["subtypes"]])
    Xr = ref[idx, hv].X; Xr = Xr.toarray() if sp.issparse(Xr) else Xr
    yr = ref.obs.subpopulations.values[idx]
    sca = StandardScaler().fit(Xr)
    clf = LogisticRegression(max_iter=3000, C=0.1, class_weight="balanced").fit(sca.transform(Xr), yr)
    # self-consistency on held-out reference cells
    hold = np.setdiff1d(np.arange(ref.n_obs), idx); hold = RNG.choice(hold, min(20000, len(hold)), replace=False)
    Xh = ref[hold, hv].X; Xh = Xh.toarray() if sp.issparse(Xh) else Xh
    acc = pd.crosstab(ref.obs.subpopulations.values[hold], clf.predict(sca.transform(Xh)), normalize="index")
    acc.to_csv(OUT / f"{ct}_label_transfer_reference_heldout_confusion.csv")
    # predict Fullard
    q = fa[:, hv].copy()
    q.X = counts_of(fa)[:, [fa.var_names.get_loc(g) for g in hv]] if True else q.X
    tot = np.asarray(counts_of(fa).sum(axis=1)).ravel()
    Xq = q.X.toarray() if sp.issparse(q.X) else np.asarray(q.X)
    Xq = np.log1p(Xq / tot[:, None] * 1e4)
    prob = clf.predict_proba(sca.transform(Xq))
    lab = np.where(prob.max(1) >= 0.5, clf.classes_[prob.argmax(1)], "uncertain")
    obs = fa.obs[["donor_id", "tissue", "disease"]].copy(); obs["pred"] = lab
    obs.to_parquet(OUT / f"{ct}_fullard_label_transfer_cells.parquet")
    return obs


def analyse_transfer(obs, ct, cfg):
    obs["unit"] = obs.donor_id.astype(str) + "|" + obs.tissue.astype(str)
    n = obs.groupby("unit").size()
    fr = pd.crosstab(obs.unit, obs.pred, normalize="index")[n[n >= 30].index.intersection(obs.unit.unique())] \
        if False else pd.crosstab(obs.unit, obs.pred, normalize="index").loc[n[n >= 30].index]
    meta = obs.drop_duplicates("unit").set_index("unit").loc[fr.index]
    meta["PD"] = (meta.disease.astype(str) != "normal")
    up, re_ = cfg["upr_sub"], cfg["reac_sub"]
    fr.join(meta).to_csv(OUT / f"{ct}_fullard_transfer_unit_fractions.csv")
    rows = []
    for s in [c for c in fr.columns if c != "uncertain"]:
        a, b = fr.loc[meta.PD, s], fr.loc[~meta.PD, s]
        rows.append(dict(subtype=s, median_PD=a.median(), median_ctrl=b.median(),
                         p_MWU_unit=stats.mannwhitneyu(a, b).pvalue))
    res = pd.DataFrame(rows)
    # donor-level (mean over regions) test, avoids pseudo-replication
    dfr = fr.join(meta[["donor_id", "PD"]]).groupby("donor_id").agg({**{c: "mean" for c in fr.columns}, "PD": "first"})
    dfr = dfr.dropna()                      # categorical donor_id yields empty groups
    dfr["PD"] = dfr["PD"].astype(bool)
    res["p_MWU_donor"] = [stats.mannwhitneyu(dfr.loc[dfr.PD, s], dfr.loc[~dfr.PD, s]).pvalue for s in res.subtype]
    res["q_donor"] = bh(res.p_MWU_donor)
    res.to_csv(OUT / f"{ct}_fullard_transfer_pd_vs_ctrl.csv", index=False)
    # programme-rich units (control-referenced: > control 90th pct per region) and co-occurrence
    thr = {s: fr.loc[~meta.PD, s].quantile(0.9) for s in [up, re_] if s in fr}
    hu, hr = fr[up] > thr[up], fr[re_] > thr[re_]
    t = pd.crosstab(hu, hr).reindex(index=[False, True], columns=[False, True]).fillna(0)
    co = dict(n_units=len(fr), upr_rich=int(hu.sum()), reactive_rich=int(hr.sum()), both=int(t.loc[True, True]),
              expected_both=float(hu.mean() * hr.mean() * len(fr)), p_fisher_less=stats.fisher_exact(t.values, "less")[1],
              rho_upr_reac=stats.spearmanr(fr[up], fr[re_])[0], p_rho=stats.spearmanr(fr[up], fr[re_])[1],
              upr_rich_PD=int((hu & meta.PD).sum()), upr_rich_ctrl=int((hu & ~meta.PD).sum()),
              reac_rich_PD=int((hr & meta.PD).sum()), reac_rich_ctrl=int((hr & ~meta.PD).sum()))
    pd.Series(co).to_csv(OUT / f"{ct}_fullard_transfer_cooccurrence.csv", header=["value"])
    # cross-region donor consistency + region-shuffle null
    rows = []
    for s in [up, re_]:
        z = fr[[s]].join(meta[["donor_id", "tissue"]])
        z["z"] = z.groupby("tissue")[s].transform(lambda v: (v - v.mean()) / (v.std() + 1e-9))
        piv = z.pivot_table(index="donor_id", columns="tissue", values="z")
        def mean_rho(p):
            r = []
            for i, a in enumerate(p.columns):
                for b in p.columns[i + 1:]:
                    x = p[[a, b]].dropna()
                    if len(x) > 5: r.append(stats.spearmanr(x[a], x[b])[0])
            return np.mean(r)
        real = mean_rho(piv)
        null = []
        for _ in range(200):
            pp = piv.copy()
            for c in pp.columns:
                pp[c] = RNG.permutation(pp[c].values)
            null.append(mean_rho(pp))
        rows.append(dict(subtype=s, real_mean_rho=real, null_mean=np.mean(null), null_q95=np.quantile(null, .95),
                         p_emp=(1 + np.sum(np.array(null) >= real)) / 201))
    pd.DataFrame(rows).to_csv(OUT / f"{ct}_fullard_transfer_region_consistency.csv", index=False)
    return res, co, pd.DataFrame(rows)


def main(ct):
    cfg = CFG[ct]
    fa = ad.read_h5ad(DATA / "multiregion_sc" / cfg["file"])
    print(ct, fa.shape, list(fa.layers.keys()), flush=True)
    X = counts_of(fa)
    L, meta = pseudobulk(fa, X)
    genes = {k: [g for g in pd.read_csv(MODULES_SC / cfg["sub"] / f"module{cfg[k]}.csv")["Gene"] if g in L.columns]
             for k in ["upr", "reac"]}
    coh = coherence(L, genes["upr"], genes["reac"]); coh.to_csv(OUT / f"{ct}_module_coherence.csv", index=False)
    print(coh.round(3).to_string(), flush=True)
    pg = per_gene(L, meta, genes["upr"], genes["reac"], ct); pg.to_csv(OUT / f"{ct}_pergene_enrichment.csv", index=False)
    print(pg.round(4).to_string(), flush=True)
    obs = label_transfer(fa, ct, cfg)
    res, co, cons = analyse_transfer(obs, ct, cfg)
    print(res.round(4).to_string(), co, cons.round(3).to_string(), sep="\n", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == "analyse_only":      # re-run step 3 analysis from saved predictions
        ct = sys.argv[1]
        obs = pd.read_parquet(OUT / f"{ct}_fullard_label_transfer_cells.parquet")
        res, co, cons = analyse_transfer(obs, ct, CFG[ct])
        print(res.round(4).to_string(), co, cons.round(3).to_string(), sep="\n")
    else:
        main(sys.argv[1])
