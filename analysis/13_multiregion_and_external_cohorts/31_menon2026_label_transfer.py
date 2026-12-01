"""Menon 2026: projection-free test of the Reactive / UPR programmes by label transfer (answer to 'donor-mean scores dilute a minority programme').

Same classifier as script 14 (logistic regression trained on our annotated striatal subpopulations; astro A0/AR1/AR2/ARPs/WMAs,
micro MH/MH_HSP/DAM/M1; probability >= 0.5 else 'uncertain') applied to the astrocytes and microglia of the Menon putamen and
substantia nigra. Donor x region subtype fractions -> PD vs control (donor level, adjusted), programme-rich units (control p90),
and within-PD relation to amyloid (plaque total, Thal phase) and AD diagnosis.
Outputs results/31_menon2026_label_transfer/*.csv   (script 14 functions are reused with OUT redirected; Fullard files untouched)
"""
import sys
import importlib.util
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).parent
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA

spec = importlib.util.spec_from_file_location("s14", next(__import__("pathlib").Path(__file__).resolve().parents[1].glob("*/14_fullard_projection_robustness.py")))
s14 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s14)
OUT = RESULTS / "31_menon2026_label_transfer"; OUT.mkdir(parents=True, exist_ok=True)
s14.OUT = OUT                                           # never write into results/14_fullard_projection
try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

H5 = DATA / "external_validation" / "menon2026" / "menon2026_complete_rna.h5ad"
obs = pd.read_parquet(RESULTS / "30_menon2026" / "obs.parquet")
meta = pd.read_csv(RESULTS / "30_menon2026" / "donor_metadata.csv").rename(columns={"BannerID": "donor"})
REGIONS = ["PUT", "SN"]
AUTH = {"Astrocytes": "Astrocyte", "Microglia": "Microglia"}


def extract(ct):
    sel = (obs.author_cell_type.astype(str) == AUTH[ct]) & obs.region.astype(str).isin(REGIONS)
    rows = np.where(sel.values)[0]
    with h5py.File(H5, "r") as f:
        g = f["raw"]["X"]; n_genes = int(g.attrs["shape"][1]); indptr = g["indptr"][:]
        var = read_elem(f["raw"]["var"]); sym = var["feature_name"].astype(str).values
        D, I, L = [], [], []
        for b0 in range(0, len(indptr) - 1, 200_000):
            b1 = min(b0 + 200_000, len(indptr) - 1)
            blk = rows[(rows >= b0) & (rows < b1)]
            if len(blk):
                s, e = indptr[b0], indptr[b1]; d = g["data"][s:e]; ix = g["indices"][s:e]
                for r in blk:
                    a, b = indptr[r] - s, indptr[r + 1] - s
                    D.append(d[a:b]); I.append(ix[a:b]); L.append(b - a)
    M = sp.csr_matrix((np.concatenate(D).astype(np.float32), np.concatenate(I), np.concatenate([[0], np.cumsum(L)])), shape=(len(rows), n_genes))
    a = ad.AnnData(M, obs=pd.DataFrame(index=obs.index.values[rows]))
    a.var_names = sym; a.var_names_make_unique()
    o = obs.iloc[rows]
    a.obs["donor_id"] = o.donor_id.astype(str).values
    a.obs["tissue"] = o.region.astype(str).values
    a.obs["disease"] = np.where(o.disease.astype(str).values == "normal", "normal", "Parkinson disease")
    return a


res_all = []
for ct in ["Astrocytes", "Microglia"]:
    cfg = s14.CFG[ct]
    fa = extract(ct); print(ct, fa.shape, flush=True)
    o = s14.label_transfer(fa, ct, cfg)
    res, co, cons = s14.analyse_transfer(o, ct, cfg)
    print(res.round(4).to_string(), co, cons.round(3).to_string(), sep="\n", flush=True)
    del fa

# ---- donor x region fractions -> adjusted tests and co-pathology --------------------------------------------------------
m = meta.copy()
m["thal"] = m.ThalPhase.str.extract(r"Phase (\d)")[0].astype(float)
m["plaque_total"] = pd.to_numeric(m.PlaqueTotal, errors="coerce")
m["braak_nft"] = m["Braak score"].map({"I": 1, "II": 2, "III": 3, "IV": 4})
m["age"] = pd.to_numeric(m.age_at_death, errors="coerce"); m["pmi"] = pd.to_numeric(m.PMI, errors="coerce")
m["female"] = (m.sex == 2).astype(int); m["pd"] = (m.PD == "yes").astype(int); m["ad_dx"] = (m.AD == "yes").astype(int)
rows, B = [], []
SUB = {"Astrocytes": ["AR1", "AR2", "A0"], "Microglia": ["MH_HSP", "M1", "DAM", "MH"]}
for ct in ["Astrocytes", "Microglia"]:
    fr = pd.read_csv(OUT / f"{ct}_fullard_transfer_unit_fractions.csv", index_col=0)
    fr["region"] = fr.tissue.astype(str); fr["donor"] = fr.donor_id.astype(str)
    fr = fr.merge(m[["donor", "pd", "age", "pmi", "female", "thal", "plaque_total", "braak_nft", "ad_dx"]], on="donor", how="left")
    for reg, d in fr.groupby("region"):
        for s in SUB[ct]:
            if s not in d: continue
            a, c = d.loc[d.pd == 1, s], d.loc[d.pd == 0, s]
            mod = smf.ols(f"{s} ~ pd + age + female + pmi", d.dropna(subset=["age", "pmi"])).fit()
            rows.append(dict(celltype=ct, region=reg, subtype=s, n_pd=len(a), n_ctrl=len(c), mean_pd=a.mean(), mean_ctrl=c.mean(),
                             p_mwu=stats.mannwhitneyu(a, c).pvalue, beta_adj=mod.params["pd"], p_adj=mod.pvalues["pd"],
                             frac_pd_above_ctrl_p90=(a > np.percentile(c, 90)).mean()))
            p = d[d.pd == 1]
            for v in ["plaque_total", "thal", "braak_nft"]:
                q = p.dropna(subset=[v, s])
                if len(q) >= 8 and q[v].nunique() > 1:
                    r, pv = stats.spearmanr(q[v], q[s]); B.append(dict(celltype=ct, region=reg, subtype=s, variable=v, n=len(q), rho=r, p=pv))
            q = p.dropna(subset=["ad_dx"])
            if (q.ad_dx == 1).sum() >= 3:
                B.append(dict(celltype=ct, region=reg, subtype=s, variable="AD dx vs PD without", n=len(q),
                              rho=q.loc[q.ad_dx == 1, s].mean() - q.loc[q.ad_dx == 0, s].mean(),
                              p=stats.mannwhitneyu(q.loc[q.ad_dx == 1, s], q.loc[q.ad_dx == 0, s]).pvalue))
A = pd.DataFrame(rows); Bd = pd.DataFrame(B)
Bd["q_BH"] = multipletests(Bd.p, method="fdr_bh")[1]
A.to_csv(OUT / "pd_vs_ctrl_adjusted.csv", index=False); Bd.to_csv(OUT / "within_pd_copathology.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 30)
print(A.round(3).to_string()); print(Bd[Bd.p < 0.1].round(3).to_string()); print("family", len(Bd), "q<0.05:", int((Bd.q_BH < 0.05).sum()))
