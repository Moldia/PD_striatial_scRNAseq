"""Could post-mortem interval (PMI) or age explain why the Reactive scores track PD in our cohort but not in external cohorts?
Per dataset: PMI of PD vs control donors; Spearman of donor-level scores (astrocyte m22, microglia m5, UPR m1 / m9) with PMI and age; PD effect with and without PMI/age adjustment.
Outputs results/36_pmi_age/pmi_age_check.csv"""
import gzip, io, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA
OUT = RESULTS / "36_pmi_age"; OUT.mkdir(parents=True, exist_ok=True)
X = DATA / "external_validation"; IN = RESULTS / "16_module_consistency"
def soft(acc):
    rows, cur = [], None
    for l in gzip.open(X / acc / f"{acc}_family.soft.gz", "rt"):
        if l.startswith("^SAMPLE"): cur = {}; rows.append(cur)
        elif cur is not None and l.startswith("!Sample_title"): cur["title"] = l.split("=", 1)[1].strip()
        elif cur is not None and l.startswith("!Sample_characteristics_ch1"):
            kv = l.split("=", 1)[1].strip().split(":", 1)
            if len(kv) == 2: cur[kv[0].strip()] = kv[1].strip()
    return pd.DataFrame(rows)
meta = {}
a = pd.read_csv(RESULTS / "20_amyloid" / "donor_amyloid.csv"); a["donor"] = a.Subject.astype(str); meta["this_study_striatum"] = a.set_index("donor")[["pmi_h", "age"]].rename(columns={"pmi_h": "pmi"})
m = pd.read_csv(RESULTS / "30_menon2026" / "donor_metadata.csv"); meta["menon2026"] = pd.DataFrame({"pmi": pd.to_numeric(m.PMI, errors="coerce").values, "age": pd.to_numeric(m.age_at_death, errors="coerce").values}, index=m.BannerID)
f = pd.read_parquet(RESULTS / "06_external" / "fullard2024_multiregion" / "cell_scores.parquet", columns=["donor", "PMI"]).groupby("donor").PMI.mean(); meta["fullard2024_multiregion"] = pd.DataFrame({"pmi": f})
s = soft("GSE178265"); s["donor"] = s.title.str.extract(r"(?:CN|SN|rSNxi|SNxi)?(\d{3,5})")[0]; meta["kamath2022_sn"] = s.drop_duplicates("donor").assign(pmi=lambda d: pd.to_numeric(d.pmi, errors="coerce"), age=lambda d: pd.to_numeric(d.age, errors="coerce")).set_index("donor")[["pmi", "age"]]
w = soft("GSE184950").drop_duplicates("brain bank donor id"); meta["wang2024_sn"] = pd.DataFrame({"pmi": pd.to_numeric(w["postmortem interval hours"], errors="coerce").values, "age": pd.to_numeric(w["age"], errors="coerce").values}, index=w["brain bank donor id"])
t = gzip.open(X / "GSE243639" / "GSE243639_Clinical_data.csv.gz", "rt").read().split("\n"); i = [j for j, l in enumerate(t) if l.startswith("N;Brain Bank")][0]
c = pd.read_csv(io.StringIO("\n".join(t[i:])), sep=";").dropna(how="all", axis=1); c.columns = ["n", "bank", "donor", "dx", "age", "sex", "pmi", "rin", "a", "b", "c", "cerad", "nft"]; meta["martirosyan2024_sn"] = c.assign(donor=c.donor.astype(str).str.strip()).set_index("donor")[["pmi", "age"]]
SC = {("Astrocytes", "Reactive alt (m22)"): "astro Reactive m22", ("Microglia", "Reactive (m5)"): "micro Reactive m5", ("Astrocytes", "UPR (m1)"): "astro UPR m1", ("Microglia", "UPR (m9)"): "micro UPR m9"}
rows = []
for ds, md in meta.items():
    u = pd.read_csv(IN / f"{ds}__unit_scores.csv"); u["donor"] = u.unit.str.split("|").str[0]
    if ds == "kamath2022_sn": u = u[u.region.str.contains("nigra")]
    md = md.copy(); md.index = md.index.astype(str)
    for (ct, mod), nm in SC.items():
        x = u[(u.celltype == ct) & (u.module == mod)].groupby("donor").agg(s=("score_z", "mean"), cond=("condition", "first")).reset_index().merge(md, left_on="donor", right_index=True, how="left")
        x["pd"] = (x.cond == "PD").astype(int); xx = x.dropna(subset=["pmi"])
        if len(xx) < 8 or xx.pd.nunique() < 2: continue
        sd = xx.s.std(); r = dict(dataset=ds, score=nm, n=len(xx), pmi_pd=xx[xx.pd == 1].pmi.median(), pmi_ctrl=xx[xx.pd == 0].pmi.median(), p_pmi_pd_vs_ctrl=stats.mannwhitneyu(xx[xx.pd == 1].pmi, xx[xx.pd == 0].pmi).pvalue,
                                  rho_pmi=stats.spearmanr(xx.pmi, xx.s)[0], p_rho_pmi=stats.spearmanr(xx.pmi, xx.s)[1])
        b0 = smf.ols("s ~ pd", xx).fit(); b1 = smf.ols("s ~ pd + pmi", xx).fit(); r.update(d_pd=b0.params["pd"] / sd, p_pd=b0.pvalues["pd"], d_pd_adj_pmi=b1.params["pd"] / sd, p_pd_adj_pmi=b1.pvalues["pd"])
        if "age" in xx and xx.age.notna().sum() > 8: yy = xx.dropna(subset=["age"]); r["rho_age"] = stats.spearmanr(yy.age, yy.s)[0]; r["p_rho_age"] = stats.spearmanr(yy.age, yy.s)[1]
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv(OUT / "pmi_age_check.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 100)
print(R.round(3).to_string(index=False))
