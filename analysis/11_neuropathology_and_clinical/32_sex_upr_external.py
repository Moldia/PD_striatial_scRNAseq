"""Is the UPR program male-biased in the external datasets? (our cohort: UPR-high donors are mostly male.)
Donor-level mean module score (mean over regions / libraries) by sex, per dataset and cell type; Mann-Whitney, Cohen's d (pooled SD),
OLS adjusted for PD status (and age/PMI where available). Reactive scores are tested as a specificity control.
Sex sources: Fullard (CELLxGENE obs), Kamath/Wang (GEO sample tables), Martirosyan (GEO clinical sheet), Menon (Supp. Table 1;
Banner coding 1 = male, 2 = female). Xu, Smajic and Zhu have no sex in their GEO records.
Our cohort: results/20_amyloid/donor_amyloid.csv (donor groups, scores) and the donor sheet.
Outputs results/32_sex_upr/*.csv
"""
import gzip, io, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA
OUT = RESULTS / "32_sex_upr"; OUT.mkdir(parents=True, exist_ok=True)
X = DATA / "external_validation"
SC = ["score_upr", "score_reactive", "score_reactive_m22"]

def soft(acc):
    rows, cur = [], None
    for l in gzip.open(X / acc / f"{acc}_family.soft.gz", "rt"):
        if l.startswith("^SAMPLE"): cur = {}; rows.append(cur)
        elif cur is not None and l.startswith("!Sample_title"): cur["title"] = l.split("=", 1)[1].strip()
        elif cur is not None and l.startswith("!Sample_characteristics_ch1"):
            kv = l.split("=", 1)[1].strip().split(":", 1)
            if len(kv) == 2: cur[kv[0].strip()] = kv[1].strip()
    return pd.DataFrame(rows)

def cells(ds): return pd.read_parquet(RESULTS / "06_external" / ds / "cell_scores.parquet")
D = {}
# Fullard: sex per cell
f = cells("fullard2024_multiregion"); f["sex"] = f["sex"].astype(str).str.lower(); D["Fullard 2024"] = f
# Kamath: library -> sex (DAPI/unsorted libraries only were scored)
k = cells("kamath2022_sn"); s = soft("GSE178265").set_index("title")
k["sex"] = k["sample"].map(s["Sex"]).str.lower(); k["age"] = pd.to_numeric(k["sample"].map(s["age"]), errors="coerce"); D["Kamath 2022"] = k
# Wang: donor id -> gender
w = cells("wang2024_sn"); s = soft("GSE184950").drop_duplicates("brain bank donor id").set_index("brain bank donor id")
w["sex"] = w["donor"].map(s["gender"]).str.lower(); w["age"] = pd.to_numeric(w["donor"].map(s["age"]), errors="coerce"); D["Wang 2024"] = w
# Martirosyan: Sample ID -> sex
t = gzip.open(X / "GSE243639" / "GSE243639_Clinical_data.csv.gz", "rt").read().split("\n")
i = [j for j, l in enumerate(t) if l.startswith("N;Brain Bank")][0]
c = pd.read_csv(io.StringIO("\n".join(t[i:])), sep=";").dropna(how="all", axis=1)
c.columns = ["n", "bank", "donor", "dx", "age", "sex", "pmi", "rin", "a", "b", "c", "cerad", "nft"]; c["donor"] = c.donor.astype(str).str.strip()
m = cells("martirosyan2024_sn").merge(c[["donor", "sex", "age"]], on="donor", how="left"); D["Martirosyan 2024"] = m
# Menon
me = pd.read_parquet(RESULTS / "30_menon2026" / "cell_scores.parquet")
md = pd.read_csv(RESULTS / "30_menon2026" / "donor_metadata.csv").rename(columns={"BannerID": "donor"})
md["sex_s"] = md.sex.map({1: "male", 2: "female"}); md["age"] = pd.to_numeric(md.age_at_death, errors="coerce")
me = me.merge(md[["donor", "sex_s", "age"]].rename(columns={"sex_s": "sex"}), on="donor", how="left"); D["Menon 2026 (putamen+nigra+cortex)"] = me
rows = []; comp = []
for name, d in D.items():
    d = d.dropna(subset=["sex"]).copy(); d["male"] = (d.sex.astype(str).str.startswith("m")).astype(int)
    d["pd"] = (d.condition == "PD").astype(int)
    for ct, g in d.groupby("given_celltype"):
        keep = [x for x in SC if x in g and g[x].notna().any()]
        dd = g.groupby("donor").agg(**{x: (x, "mean") for x in keep}, male=("male", "first"), pd=("pd", "first"), **({"age": ("age", "first")} if "age" in g else {})).reset_index()
        for x in keep:
            for sub, q in [("all donors", dd), ("PD donors", dd[dd.pd == 1]), ("controls", dd[dd.pd == 0])]:
                a, b = q.loc[q.male == 1, x].dropna(), q.loc[q.male == 0, x].dropna()
                if len(a) < 3 or len(b) < 3: continue
                sd = np.sqrt(((len(a) - 1) * a.var() + (len(b) - 1) * b.var()) / (len(a) + len(b) - 2))
                r = dict(dataset=name, celltype=ct, score=x, subset=sub, n_male=len(a), n_female=len(b), mean_diff_male_minus_female=a.mean() - b.mean(),
                         cohen_d=(a.mean() - b.mean()) / sd, p_mwu=stats.mannwhitneyu(a, b).pvalue)
                if sub == "all donors":
                    form = f"{x} ~ male + pd" + (" + age" if "age" in q and q.age.notna().sum() > 0.8 * len(q) else "")
                    mod = smf.ols(form, q.dropna(subset=[x] + (["age"] if "age" in form else []))).fit()
                    r.update(beta_adj=mod.params["male"], p_adj=mod.pvalues["male"], adjusted_for=form.split("~")[1].strip())
                rows.append(r)
        comp.append(dict(dataset=name, celltype=ct, n_donors=len(dd), male_pd=int(((dd.male == 1) & (dd.pd == 1)).sum()), female_pd=int(((dd.male == 0) & (dd.pd == 1)).sum()),
                         male_ctrl=int(((dd.male == 1) & (dd.pd == 0)).sum()), female_ctrl=int(((dd.male == 0) & (dd.pd == 0)).sum())))
res = pd.DataFrame(rows); res.to_csv(OUT / "sex_scores.csv", index=False)
pd.DataFrame(comp).drop_duplicates("dataset").to_csv(OUT / "sex_composition.csv", index=False)
# label-transfer fractions (Fullard, Menon)
lt = []
for name, path, idc in [("Fullard 2024", RESULTS / "14_fullard_projection", "donor_id"), ("Menon 2026", RESULTS / "31_menon2026_label_transfer", "donor_id")]:
    for ct, states in [("Astrocytes", ["AR1", "AR2"]), ("Microglia", ["MH_HSP", "M1"])]:
        fr = pd.read_csv(path / f"{ct}_fullard_transfer_unit_fractions.csv", index_col=0)
        fr["donor"] = fr[idc].astype(str)
        if name.startswith("Fullard"):
            sx = f.dropna(subset=["sex"]).drop_duplicates("donor").set_index("donor")["sex"].astype(str).str.lower()
        else:
            sx = md.set_index("donor")["sex_s"]
        fr["sex"] = fr.donor.map(sx)
        dd = fr.groupby("donor").agg(**{s: (s, "mean") for s in states}, sex=("sex", "first"), pd=("PD", "first")).dropna(subset=["sex"])
        for s_ in states:
            a, b = dd.loc[dd.sex.str.startswith("m"), s_], dd.loc[~dd.sex.str.startswith("m"), s_]
            sd = np.sqrt(((len(a) - 1) * a.var() + (len(b) - 1) * b.var()) / (len(a) + len(b) - 2))
            mod = smf.ols(f"{s_} ~ male + pd", dd.assign(male=dd.sex.str.startswith("m").astype(int), pd=dd.pd.astype(int))).fit()
            lt.append(dict(dataset=name, celltype=ct, state=s_, n_male=len(a), n_female=len(b), mean_male=a.mean(), mean_female=b.mean(), cohen_d=(a.mean() - b.mean()) / sd,
                           p_mwu=stats.mannwhitneyu(a, b).pvalue, p_adj_for_PD=mod.pvalues["male"]))
pd.DataFrame(lt).to_csv(OUT / "sex_label_transfer.csv", index=False)
# our cohort
o = pd.read_csv(RESULTS / "20_amyloid" / "donor_amyloid.csv"); o["male"] = (o.sex == "M").astype(int)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
print(pd.crosstab(o.donor_group, o.sex)); print(pd.crosstab([o.condition, o.donor_group], o.sex))
oo = []
for x in ["astro_UPR_score", "micro_UPR_score", "astro_Reactive_score", "micro_Reactive_score"]:
    for sub, q in [("all", o), ("PD", o[o.condition == "PD"])]:
        a, b = q.loc[q.male == 1, x].dropna(), q.loc[q.male == 0, x].dropna()
        sd = np.sqrt(((len(a) - 1) * a.var() + (len(b) - 1) * b.var()) / (len(a) + len(b) - 2))
        oo.append(dict(score=x, subset=sub, n_male=len(a), n_female=len(b), diff=a.mean() - b.mean(), d=(a.mean() - b.mean()) / sd, p=stats.mannwhitneyu(a, b).pvalue))
pd.DataFrame(oo).to_csv(OUT / "sex_own_cohort.csv", index=False); print(pd.DataFrame(oo).round(3).to_string())
print(pd.DataFrame(comp).drop_duplicates("dataset").to_string())
r = res[(res.subset == "all donors") & res.score.isin(["score_upr", "score_reactive", "score_reactive_m22"])]
print(r[["dataset", "celltype", "score", "n_male", "n_female", "mean_diff_male_minus_female", "cohen_d", "p_mwu", "p_adj", "adjusted_for"]].round(3).to_string())
print(res[(res.subset == "PD donors") & (res.score == "score_upr")].round(3).to_string())
print(pd.DataFrame(lt).round(3).to_string())
