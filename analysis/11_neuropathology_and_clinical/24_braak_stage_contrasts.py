"""Reviewer 1, comment 4: stage breakdown, LB evaluation of controls, Braak 1-2 vs controls and Braak 3 vs Braak 4-5.

Uses LBD Braak (Lewy body) from metadata v2.
 1. Stage table: PD donors per LBD Braak stage; control donors by LB evaluation (stage 0, incidental LB, not staged)
    and brain bank.
 2. Glial composition: per donor x region sample, CLR of subpopulation counts within each population (pseudocount
    0.5, >= 20 nuclei), averaged per donor. Contrasts (Mann-Whitney U, BH within contrast):
      PD Braak 3 vs PD Braak 4-5; controls (LBD Braak 0) vs PD Braak 3; controls vs PD Braak 4-5.
    PD Braak <= 2 has a single donor and is shown descriptively.
 3. Donor groups by stage (PD Braak 3 vs 4-5; Fisher, programme vs Homeostatic).
 4. Donor-level UPR and Reactive scores of astrocytes and microglia (per-cell scores of step 02, mean per sample, then
    per donor), with and without samples classified UPR; Braak 3 vs 4-5 and each vs controls (Mann-Whitney U).
 5. Writes results/24_braak_stage/donor_stage.csv for 24b (expression, Braak 3 vs 4-5).
Outputs results/24_braak_stage/*.csv (figure F31: 24c_braak_stage_figure.py)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, load_metadata, load_cell_obs, bh

OUT = RESULTS / "24_braak_stage"
OUT.mkdir(parents=True, exist_ok=True)
PSEUDO = 0.5


def stage_label(r):
    if r.condition == "Control":
        return "Control (LB 0)" if r.lbd_braak == 0 else ("Control (incidental LB)" if r.lbd_braak > 0 else "Control (not staged)")
    if pd.isna(r.lbd_braak):
        return "PD (not staged)"
    return "PD Braak ≤2" if r.lbd_braak <= 2 else ("PD Braak 3" if r.lbd_braak == 3 else "PD Braak 4–5")


def main():
    m = load_metadata()
    m["stage_group"] = m.apply(stage_label, axis=1)
    U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    U["Subject"] = U.Subject.astype(str)
    st = m[["condition", "origin", "lbd_braak", "nft_braak", "stage_group"]].copy()
    st.to_csv(OUT / "donor_stage.csv")
    tab = pd.crosstab([st.condition, st.stage_group], st.origin, margins=True)
    tab.to_csv(OUT / "stage_table.csv")
    print(tab.to_string(), flush=True)
    print("PD per LBD Braak:", m[m.condition == "PD"].lbd_braak.value_counts(dropna=False).sort_index().to_dict(), flush=True)
    print("controls with LBD Braak:", m[m.condition == "Control"][["lbd_braak", "origin"]].to_string(), flush=True)

    # composition: CLR within population per sample, then donor mean
    obs = load_cell_obs()
    obs["Subject"] = obs.Subject.astype(str)
    rows = []
    for pop, g in obs.groupby("population"):
        cnt = pd.crosstab(g.unit, g.subpopulations)
        cnt = cnt[cnt.sum(axis=1) >= 20]
        if cnt.shape[1] < 2:
            continue
        lg = np.log(cnt + PSEUDO); z = lg.sub(lg.mean(axis=1), axis=0)
        z["Subject"] = [u.rsplit("_", 1)[0] for u in z.index]
        d = z.groupby("Subject").mean()
        d.columns.name = None
        rows.append(d.add_prefix(f"{pop}|"))
    D = pd.concat(rows, axis=1).join(st)
    D.to_csv(OUT / "donor_clr_composition.csv")
    contrasts = [("PD Braak 3", "PD Braak 4–5"), ("Control (LB 0)", "PD Braak 3"), ("Control (LB 0)", "PD Braak 4–5")]
    res = []
    for a, b in contrasts:
        for col in [c for c in D.columns if "|" in c]:
            x, y = D.loc[D.stage_group == a, col].dropna(), D.loc[D.stage_group == b, col].dropna()
            if len(x) < 3 or len(y) < 3:
                continue
            res.append(dict(contrast=f"{b} vs {a}", population=col.split("|")[0], subpopulation=col.split("|")[1],
                            n_a=len(x), n_b=len(y), clr_diff=y.mean() - x.mean(), p_mwu=stats.mannwhitneyu(y, x).pvalue))
    R = pd.DataFrame(res)
    R["q_bh"] = R.groupby("contrast").p_mwu.transform(lambda p: bh(p.values))
    R.to_csv(OUT / "composition_stage_contrasts.csv", index=False)
    print(R.sort_values("p_mwu").groupby("contrast").head(8).round(4).to_string(), flush=True)

    # donor groups by stage
    g = U.pivot_table(index="Subject", columns="Region", values="final_group", aggfunc="first")
    reg = g.reindex(m.index)
    m["donor_group"] = np.where(reg.isin(["UPR"]).any(axis=1), "UPR", np.where(reg.isin(["Reactive"]).any(axis=1), "Reactive", "Other"))
    pdd = m[m.stage_group.isin(["PD Braak 3", "PD Braak 4–5"])]
    ct = pd.crosstab(pdd.stage_group, pdd.donor_group).reindex(columns=["Other", "Reactive", "UPR"], fill_value=0)
    prog = pd.crosstab(pdd.stage_group, pdd.donor_group != "Other")
    p_f = stats.fisher_exact(prog.values)[1] if prog.shape == (2, 2) else np.nan
    ct.to_csv(OUT / "donor_group_by_stage.csv")
    print(ct.to_string(), "\nFisher programme vs Homeostatic p =", round(p_f, 3), flush=True)

    # donor-level program scores
    sc = pd.read_parquet(RESULTS / "02_cell_scores" / "glia_astro_micro_cell_scores.parquet")
    sc["unit"] = sc.Subject.astype(str) + "_" + sc.Region.astype(str)
    grp = U.set_index(U.Subject + "_" + U.Region.astype(str)).final_group
    sc["group"] = sc.unit.map(grp)
    out, tests = [], []
    for pop in ["Astrocytes", "Microglia"]:
        for excl in [False, True]:
            d = sc[(sc.population == pop) & ((sc.group != "UPR") if excl else True)]
            u = d.groupby("unit")[["score_upr", "score_reactive"]].mean()
            u["Subject"] = [x.rsplit("_", 1)[0] for x in u.index]
            don = u.groupby("Subject").mean().join(st.stage_group)
            don["population"], don["excluding_UPR_samples"] = pop, excl
            out.append(don)
            for s_ in ["score_upr", "score_reactive"]:
                for a, b in contrasts:
                    x, y = don.loc[don.stage_group == a, s_].dropna(), don.loc[don.stage_group == b, s_].dropna()
                    tests.append(dict(population=pop, excluding_UPR_samples=excl, score=s_, contrast=f"{b} vs {a}",
                                      median_a=x.median(), median_b=y.median(), n_a=len(x), n_b=len(y),
                                      p_mwu=stats.mannwhitneyu(y, x).pvalue))
    pd.concat(out).to_csv(OUT / "donor_program_scores.csv")
    T = pd.DataFrame(tests); T.to_csv(OUT / "program_scores_stage_tests.csv", index=False)
    print(T.round(4).to_string(), flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
