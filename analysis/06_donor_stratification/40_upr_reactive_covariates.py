"""Is the separation of the UPR and Reactive programs robust to technical covariates? (R2.4a)

Per dataset with multiple regions (this study: putamen/caudate; Fullard: 5 regions; Menon: 4 regions) and cell type, on
donor x region pseudobulks (same log-CPM z and modules as scripts 16/16b; astro UPR m1 / Reactive m22, micro UPR m9 /
Reactive m5):
  1. Spearman rho of UPR vs Reactive score across units: raw, and after regressing both scores (OLS) on
     T   technical covariates: region, mean log UMIs and genes per nucleus, % mitochondrial UMIs, log n nuclei,
         PMI, RIN and brain bank (where provided)
     TD  T + age and sex
     also within PD units only (model T).
  2. The same statistics for N_RAND random gene sets matched to each module in size and expression (control for donor-
     level quality that makes any two gene-set scores co-vary); delta = real - null mean, empirical p (two-sided).
  3. Fullard label-transfer fractions (script 14): AR1 vs AR2 and MH-HSP vs M1, raw and after model T.
Outputs results/40_upr_reactive_covariates/{separation_after_covariates.csv, random_draws.csv, transfer_fractions.csv}
Usage: python 40_upr_reactive_covariates.py <dataset>   (this_study_striatum | fullard2024_multiregion | menon2026)
"""
import sys
import importlib
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
m16 = importlib.import_module("16_module_consistency_and_reactive")
from common import RESULTS, load_metadata

OUT = RESULTS / "40_upr_reactive_covariates"; OUT.mkdir(parents=True, exist_ok=True)
N_RAND = 100
RNG = np.random.default_rng(40)
PROG = {"UPR": {"Astrocytes": 1, "Microglia": 9}, "Reactive": {"Astrocytes": 22, "Microglia": 5}}


def unit_qc(X, obs, var, meta):
    """Per-unit technical covariates computed from the counts themselves (identical for every dataset)."""
    X = sp.csr_matrix(X)
    umi = np.asarray(X.sum(1)).ravel(); ngen = np.diff(X.indptr)
    mt = np.asarray(var.str.upper().str.startswith("MT-"))
    mtf = np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(umi, 1) if mt.any() else np.zeros(len(umi))
    q = pd.DataFrame({"unit": obs.unit.values, "log_umi": np.log10(np.maximum(umi, 1)), "log_genes": np.log10(np.maximum(ngen, 1)),
                      "pct_mt": 100 * mtf})
    g = q.groupby("unit").agg(log_umi=("log_umi", "mean"), log_genes=("log_genes", "mean"), pct_mt=("pct_mt", "mean"),
                              n_nuclei=("log_umi", "size"))
    g["log_n_nuclei"] = np.log10(g.pop("n_nuclei"))
    return g.loc[meta.index]


def donor_covariates(dataset, donors):
    """Donor-level PMI, RIN, bank, age, sex (where the dataset provides them)."""
    if dataset == "this_study_striatum":
        m = load_metadata()
        rin = pd.to_numeric(m["RIN (Bioanalyzer)"], errors="coerce").fillna(pd.to_numeric(m["RIN (provided)"], errors="coerce")) \
            .fillna(pd.to_numeric(m["RIN (NIH)"], errors="coerce"))
        d = pd.DataFrame({"PMI": m.pmi_h, "RIN": rin, "bank": m.origin, "age": m.age, "sex": m.sex})
    elif dataset == "fullard2024_multiregion":
        import anndata as ad
        o = ad.read_h5ad(m16.DATA / "multiregion_sc" / "micro_with_modules.h5ad", backed="r").obs
        d = o.groupby("donor_id", observed=True).agg(PMI=("PMI", "first"), RIN=("RIN", "first"), bank=("Brain_bank", "first"),
                                                     age=("development_stage", "first"), sex=("sex", "first"))
        d["age"] = pd.to_numeric(d.age.astype(str).str.extract(r"(\d+)")[0], errors="coerce")
    else:   # Menon: one brain bank (Banner); no RIN in the public object
        u = pd.read_csv(RESULTS / "30_menon2026" / "unit_scores.csv")
        d = u.groupby("donor").agg(PMI=("pmi", "first"), age=("age", "first"), sex=("female", "first"))
    d.index = d.index.astype(str)
    return d.reindex(donors)


def design(C, model):
    cols = ["log_umi", "log_genes", "pct_mt", "log_n_nuclei"] + [c for c in ["PMI", "RIN"] if c in C and C[c].notna().mean() > 0.8]
    if model == "TD":
        cols += [c for c in ["age"] if c in C and C[c].notna().mean() > 0.8]
    Z = C[cols].astype(float)
    Z = (Z - Z.mean()) / Z.std()
    Z = Z.fillna(0)                              # missing PMI/RIN -> cohort mean (few donors)
    parts = [Z.loc[:, Z.std() > 0]]
    cats = ["region"] + (["bank"] if "bank" in C and C.bank.nunique() > 1 else []) + (["sex"] if model == "TD" and "sex" in C else [])
    for c in cats:
        parts.append(pd.get_dummies(C[c].astype(str), prefix=c, drop_first=True, dtype=float))
    D = pd.concat(parts, axis=1)
    return np.column_stack([np.ones(len(D)), D.values]), cols + cats


def resid(y, D):
    b, *_ = np.linalg.lstsq(D, y, rcond=None)
    return y - D @ b


def stats_for(su, sr, C, Ds):
    out = {"raw": stats.spearmanr(su, sr)[0]}
    for k, D in Ds.items():
        out[k] = stats.spearmanr(resid(su, D), resid(sr, D))[0]
    pdm = (C.condition == "PD").values
    out["T_PD_only"] = stats.spearmanr(resid(su[pdm], Ds["T"][pdm]), resid(sr[pdm], Ds["T"][pdm]))[0]
    return out


def main(dataset):
    rows, draws = [], []
    for ct in ["Astrocytes", "Microglia"]:
        X, var, obs = m16.load(dataset, ct)
        var = pd.Index(var).astype(str)
        P, meta = m16.pseudobulk(X, obs)
        qc = unit_qc(X, obs, var, meta)
        C = meta.join(qc)
        C["donor"] = C.index.str.split("|").str[0]
        C = C.join(donor_covariates(dataset, C.donor.unique()), on="donor")
        Ds, used = {}, {}
        for model in ["T", "TD"]:
            Ds[model], used[model] = design(C, model)
        Pz = pd.DataFrame((P - P.mean(0)) / (P.std(0) + 1e-9), index=meta.index, columns=var)
        me = pd.Series(P.mean(0), index=var)[P.mean(0) > 1]
        bins = pd.qcut(me.rank(method="first"), 20, labels=False)
        genes = {p: [g for g in m16.module_genes(ct, PROG[p][ct]) if g in bins.index] for p in PROG}
        for draw in range(N_RAND + 1):
            gs = genes if draw == 0 else {p: list(dict.fromkeys(RNG.choice(bins.index[bins == bins[g]]) for g in genes[p])) for p in PROG}
            st = stats_for(Pz[gs["UPR"]].mean(1).values, Pz[gs["Reactive"]].mean(1).values, C, Ds)
            draws.append(dict(dataset=dataset, celltype=ct, draw=draw, **st))
        R = pd.DataFrame([d for d in draws if d["celltype"] == ct])
        real, rnd = R[R.draw == 0].iloc[0], R[R.draw > 0]
        for k in ["raw", "T", "TD", "T_PD_only"]:
            nul = rnd[k]
            rows.append(dict(dataset=dataset, celltype=ct, model=k, n_units=len(C), n_donors=C.donor.nunique(),
                             rho=real[k], null_mean=nul.mean(), null_q05=nul.quantile(0.05), null_q95=nul.quantile(0.95),
                             delta=real[k] - nul.mean(), p_less=(1 + (nul <= real[k]).sum()) / (1 + len(nul)),
                             p_spearman=np.nan,
                             covariates=" + ".join(used["TD" if k == "TD" else "T"])))
        # parametric p of the real residual correlation
        su, sr = Pz[genes["UPR"]].mean(1).values, Pz[genes["Reactive"]].mean(1).values
        for r in rows[-4:]:
            k = r["model"]
            if k == "raw":
                r["p_spearman"] = stats.spearmanr(su, sr)[1]
            elif k == "T_PD_only":
                pdm = (C.condition == "PD").values
                r["p_spearman"] = stats.spearmanr(resid(su[pdm], Ds["T"][pdm]), resid(sr[pdm], Ds["T"][pdm]))[1]
            else:
                r["p_spearman"] = stats.spearmanr(resid(su, Ds[k]), resid(sr, Ds[k]))[1]
        C.assign(score_upr=su, score_reactive=sr).to_csv(OUT / f"{dataset}__{ct}__units.csv")
        print(pd.DataFrame(rows[-4:]).round(3).to_string(), flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(OUT / f"{dataset}__separation_after_covariates.csv", index=False)
    pd.DataFrame(draws).to_csv(OUT / f"{dataset}__random_draws.csv", index=False)

    if dataset == "fullard2024_multiregion":   # label-transfer fractions (module-free)
        tr = []
        for ct, (a, b) in [("Astrocytes", ("AR1", "AR2")), ("Microglia", ("MH_HSP", "M1"))]:
            f = pd.read_csv(RESULTS / "14_fullard_projection" / f"{ct}_fullard_transfer_unit_fractions.csv").set_index("unit")
            U = pd.read_csv(OUT / f"{dataset}__{ct}__units.csv", index_col=0)
            j = U.join(f[[a, b]], how="inner")
            D, _ = design(j, "T")
            tr.append(dict(celltype=ct, pair=f"{a} vs {b}", n_units=len(j), rho_raw=stats.spearmanr(j[a], j[b])[0],
                           p_raw=stats.spearmanr(j[a], j[b])[1], rho_T=stats.spearmanr(resid(j[a].values, D), resid(j[b].values, D))[0],
                           p_T=stats.spearmanr(resid(j[a].values, D), resid(j[b].values, D))[1]))
        T = pd.DataFrame(tr); T.to_csv(OUT / "fullard_transfer_fractions.csv", index=False)
        print(T.round(4).to_string(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
