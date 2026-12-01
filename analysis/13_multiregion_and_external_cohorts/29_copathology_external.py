"""Is AD / dementia co-pathology available in the external datasets, and does it track the Reactive programme?

Reuses the per-cell UPR / Reactive module scores of script 06a (results/06_external/<dataset>/cell_scores.parquet) and adds
the diagnosis / co-pathology information that script 06a collapsed into PD vs Control:
  Xu 2023 putamen     : AD arm (4 donors) next to PD (4) and control (4)
  Wang 2024 SN        : PD (no dementia) vs PD dementia (PDD) vs control; 'braak stage' column of GEO
  Kamath 2022 SN      : PD vs Lewy body dementia (LBD) vs control (DAPI/unsorted libraries only)
  Martirosyan 2024 SN : CERAD neuritic plaque score and NFT Braak per PD donor (GSE243639 clinical sheet)
Unit = donor x celltype (mean of cell scores; Wang samples collapsed to donor id).
Outputs results/29_copathology/*.csv
Usage: python 29_copathology_external.py
"""
import gzip
import io
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA

OUT = RESULTS / "29_copathology"
OUT.mkdir(parents=True, exist_ok=True)
X = DATA / "external_validation"
SCORES = ["score_upr", "score_reactive", "score_reactive_m22"]


def soft(acc):
    rows, cur = [], None
    for l in gzip.open(X / acc / f"{acc}_family.soft.gz", "rt"):
        if l.startswith("^SAMPLE"):
            cur = {}; rows.append(cur)
        elif cur is not None and l.startswith("!Sample_title"):
            cur["title"] = l.split("=", 1)[1].strip()
        elif cur is not None and l.startswith("!Sample_characteristics_ch1"):
            kv = l.split("=", 1)[1].strip().split(":", 1)
            if len(kv) == 2:
                cur[kv[0].strip()] = kv[1].strip()
    return pd.DataFrame(rows)


def unit_means(ds, extra=None):
    x = pd.read_parquet(RESULTS / "06_external" / ds / "cell_scores.parquet")
    if extra is not None:
        x = x.merge(extra, on="donor", how="left")
    return x


def agg(x, keys):
    return x.groupby(["given_celltype", "donor"] + keys, observed=True)[SCORES].mean().reset_index()


def group_tests(u, group_col, ref, ds, label):
    """each group vs reference, per celltype x score: mean difference and Mann-Whitney p."""
    rows = []
    for ct, d in u.groupby("given_celltype"):
        for s in SCORES:
            if d[s].isna().all():
                continue
            r = d.loc[d[group_col] == ref, s].dropna()
            for g, dg in d.groupby(group_col):
                if g == ref:
                    continue
                v = dg[s].dropna()
                if len(v) < 2 or len(r) < 2:
                    continue
                p = stats.mannwhitneyu(v, r, alternative="two-sided").pvalue
                rows.append(dict(dataset=ds, comparison=label, celltype=ct, score=s, group=g, n_group=len(v), reference=ref,
                                 n_ref=len(r), mean_group=v.mean(), mean_ref=r.mean(), diff=v.mean() - r.mean(), p_mwu=p,
                                 frac_group_above_ref_p90=(v > np.percentile(r, 90)).mean()))
    return pd.DataFrame(rows)


res = []
# ---- Xu: AD arm -----------------------------------------------------------------------------------------------------
x = unit_means("xu2023_putamen"); u = agg(x, ["condition"])
u["group"] = u.condition.map({"Control": "Control", "Parkinson disease (PD)": "PD", "Alzheimer disease (AD)": "AD"})
res.append(group_tests(u, "group", "Control", "xu2023_putamen", "AD / PD vs control"))
res.append(group_tests(u[u.group != "Control"], "group", "PD", "xu2023_putamen", "AD vs PD"))
u.to_csv(OUT / "xu2023_unit_scores.csv", index=False)

# ---- Wang: PD vs PDD ------------------------------------------------------------------------------------------------
meta = soft("GSE184950").rename(columns={"brain bank donor id": "donor_id", "disease state": "dx", "braak stage": "braak"})
meta = meta[["donor_id", "dx", "braak"]].drop_duplicates("donor_id")
meta["group"] = meta.dx.map({"Unaffected Control": "Control", "Parkinson's Disease": "PD (no dementia)",
                             "Parkinson's Disease Dementia": "PD dementia"})
meta["braak_num"] = meta.braak.map({"Stage II": 2, "Stage III": 3, "Stage IV": 4, "Stage V": 5, "Stage VI": 6})
x = unit_means("wang2024_sn").merge(meta, left_on="donor", right_on="donor_id", how="left")
u = x.groupby(["given_celltype", "donor", "group"], observed=True).agg(
    **{s: (s, "mean") for s in SCORES}, braak_num=("braak_num", "max")).reset_index()
res.append(group_tests(u, "group", "Control", "wang2024_sn", "PD / PDD vs control"))
res.append(group_tests(u[u.group != "Control"], "group", "PD (no dementia)", "wang2024_sn", "PDD vs PD"))
u.to_csv(OUT / "wang2024_unit_scores.csv", index=False)
rho = []
for ct, d in u[u.group != "Control"].dropna(subset=["braak_num"]).groupby("given_celltype"):
    for s in SCORES:
        if len(d) >= 5:
            r, p = stats.spearmanr(d.braak_num, d[s]); rho.append(dict(dataset="wang2024_sn", variable="braak stage (GEO)", celltype=ct, score=s,
                                                                        n=len(d), rho=r, p=p))

# ---- Kamath: PD vs LBD ----------------------------------------------------------------------------------------------
x = unit_means("kamath2022_sn"); x["group"] = x.disease_detail.map({"Ctrl": "Control", "PD": "PD", "LBD": "LBD (dementia)"})
u = x.groupby(["given_celltype", "donor", "group"], observed=True)[SCORES].mean().reset_index()
res.append(group_tests(u, "group", "Control", "kamath2022_sn", "PD / LBD vs control"))
res.append(group_tests(u[u.group != "Control"], "group", "PD", "kamath2022_sn", "LBD vs PD"))
u.to_csv(OUT / "kamath2022_unit_scores.csv", index=False)

# ---- Martirosyan: CERAD / NFT Braak in PD donors ----------------------------------------------------------------------
t = gzip.open(X / "GSE243639" / "GSE243639_Clinical_data.csv.gz", "rt").read().split("\n")
i = [k for k, l in enumerate(t) if l.startswith("N;Brain Bank")][0]
c = pd.read_csv(io.StringIO("\n".join(t[i:])), sep=";").dropna(how="all", axis=1)
c.columns = ["n", "bank_id", "donor", "dx", "age", "sex", "pmi", "rin", "lb_mid", "lb_limbic", "lb_neo", "cerad", "nft_braak"]
c["donor"] = c.donor.astype(str).str.strip()
x = unit_means("martirosyan2024_sn"); u = agg(x, ["condition"]).merge(c[["donor", "cerad", "nft_braak", "age", "sex"]], on="donor", how="left")
u["ad_copath"] = np.where(u.condition == "Control", "Control",
                          np.where((u.cerad >= 1) | (u.nft_braak >= 3), "PD + AD-type co-pathology", "PD, minimal AD-type"))
res.append(group_tests(u, "ad_copath", "Control", "martirosyan2024_sn", "PD split by CERAD>=1 or NFT Braak>=3, vs control"))
pdm = u[u.condition == "PD"]
for ct, d in pdm.groupby("given_celltype"):
    for var in ["cerad", "nft_braak"]:
        for s in SCORES:
            dd = d.dropna(subset=[var])
            if len(dd) >= 5:
                r, p = stats.spearmanr(dd[var], dd[s]); rho.append(dict(dataset="martirosyan2024_sn", variable=var, celltype=ct, score=s,
                                                                         n=len(dd), rho=r, p=p))
u.to_csv(OUT / "martirosyan2024_unit_scores.csv", index=False)

pd.concat(res).to_csv(OUT / "group_tests.csv", index=False)
pd.DataFrame(rho).to_csv(OUT / "copathology_spearman.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
g = pd.concat(res); g = g[g.score.isin(["score_reactive", "score_reactive_m22", "score_upr"])]
print(g[["dataset", "comparison", "celltype", "score", "group", "n_group", "n_ref", "diff", "p_mwu", "frac_group_above_ref_p90"]].round(3).to_string())
print(pd.DataFrame(rho).round(3).to_string())
