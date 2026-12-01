"""Amyloid (Thal phase) and the donor programmes (user observation 2026-10-14: UPR-high donors have Thal 0).

1. Donor-level table: donor group (UPR if any region is UPR-high, else Reactive if any region is Reactive, else Other),
   Thal, CERAD, NIA-AA A/B/C, NFT/LBD Braak, bank. Thal is recorded for Harvard and some UK-BB donors only.
2. Tests (donor level, PD donors and all donors; with and without E8, the one UPR donor with amyloid):
   fraction of Thal-0 donors per group (Fisher: UPR vs rest, Reactive vs rest), Thal/CERAD/NIA-AA A across groups
   (Kruskal-Wallis), exact permutation p for the UPR-vs-rest difference in mean Thal.
3. Continuous: donor-mean glial state fractions (AR1, AR2, A0, MH_HSP, M1, DAM, MH) and module scores vs Thal
   (Spearman; PD donors), and an OLS with age and bank.
4. Writes results/20_amyloid/donor_amyloid.csv, used by 20b_amyloid_edger.R (expression vs amyloid).
Outputs results/20_amyloid/*.csv, figures/20_amyloid/F25_thal_by_group.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, load_metadata, load_cell_obs, anon
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)
from style import apply_style, save_figure, GROUP_COLORS, CONDITION_COLORS, INK, MUTED, GRID

OUT = RESULTS / "20_amyloid"; FIG = FIGURES / "20_amyloid"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
EXCEPTION = raw("E8")   # internal ID (table keys); figures show the manuscript code
EXC_LABEL = anon(EXCEPTION)
STATES = {"Astrocytes": ["AR1", "AR2", "A0"], "Microglia": ["MH_HSP", "M1", "DAM", "MH"]}
RNG = np.random.default_rng(0)


def donor_table():
    m = load_metadata()
    U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    U["Subject"] = U.Subject.astype(str)
    g = U.pivot_table(index="Subject", columns="Region", values="final_group", aggfunc="first").add_prefix("group_")
    d = m.join(g)
    reg = d[["group_Putamen", "group_Caudate"]]
    d["donor_group"] = np.where(reg.isin(["UPR"]).any(axis=1), "UPR",
                                np.where(reg.isin(["Reactive"]).any(axis=1), "Reactive", "Other"))
    for c in ["NIA-AA A", "NIA-AA B", "NIA-AA C"]:
        d[c.replace("-", "").replace(" ", "_").lower()] = pd.to_numeric(d[c], errors="coerce")
    d["amyloid"] = np.where(d.thal.isna(), np.nan, (d.thal > 0).astype(float))
    # glial state fractions and module scores, donor means over regions
    obs = load_cell_obs()
    fr = []
    for pop, subs in STATES.items():
        o = obs[obs.population == pop]
        p = pd.crosstab(o.Subject.astype(str), o.subpopulations, normalize="index")[subs]
        fr.append(p.add_prefix("frac_"))
    d = d.join(pd.concat(fr, axis=1))
    sc = U.groupby("Subject")[["S5b_scores_astro_m22_mean_upr", "S5b_scores_astro_m22_mean_reactive",
                               "S5c_scores_micro_mean_upr", "S5c_scores_micro_mean_reactive"]].mean()
    sc.columns = ["astro_UPR_score", "astro_Reactive_score", "micro_UPR_score", "micro_Reactive_score"]
    d = d.join(sc)
    keep = ["condition", "origin", "age", "sex", "pmi_h", "thal", "amyloid", "cerad", "niaaa_a", "niaaa_b", "niaaa_c",
            "nft_braak", "lbd_braak", "apoe4_carrier", "disease_duration", "group_Putamen", "group_Caudate", "donor_group"] + \
           [c for c in d.columns if c.startswith("frac_") or c.endswith("_score")]
    d = d[keep]
    d.to_csv(OUT / "donor_amyloid.csv")
    return d


def tests(d):
    rows = []
    for label, sub in [("PD donors", d[d.condition == "PD"]), ("all donors", d),
                       (f"PD donors without {EXCEPTION}", d[(d.condition == "PD") & (d.index != EXCEPTION)]),
                       (f"all donors without {EXCEPTION}", d[d.index != EXCEPTION])]:
        s = sub.dropna(subset=["thal"])
        row = dict(subset=label, n_with_thal=len(s), n_missing_thal=int(sub.thal.isna().sum()))
        for g in ["UPR", "Reactive", "Other"]:
            x = s[s.donor_group == g]
            row[f"{g}_thal0"] = f"{int((x.thal == 0).sum())}/{len(x)}"
            row[f"{g}_median_thal"] = x.thal.median()
        for g in ["UPR", "Reactive"]:
            a = s.donor_group == g
            t = [[int(((s.thal == 0) & a).sum()), int(((s.thal > 0) & a).sum())],
                 [int(((s.thal == 0) & ~a).sum()), int(((s.thal > 0) & ~a).sum())]]
            row[f"fisher_{g}_vs_rest_OR_thal0"], row[f"fisher_{g}_vs_rest_p"] = stats.fisher_exact(t)
            obs_diff = s.thal[a].mean() - s.thal[~a].mean()
            lab = a.values.copy(); null = []
            for _ in range(10000):
                pm = RNG.permutation(lab)
                null.append(s.thal.values[pm].mean() - s.thal.values[~pm].mean())
            row[f"perm_{g}_vs_rest_mean_thal_diff"] = obs_diff
            row[f"perm_{g}_vs_rest_p_two_sided"] = (1 + np.sum(np.abs(null) >= abs(obs_diff))) / 10001
        for v in ["thal", "cerad", "niaaa_a", "niaaa_b", "nft_braak"]:
            x = [s2[v].dropna().values for _, s2 in sub.groupby("donor_group")]
            x = [a for a in x if len(a) > 0]
            try:
                row[f"KW_{v}_p"] = stats.kruskal(*x).pvalue if len(x) > 1 and sum(len(a) for a in x) > 5 else np.nan
            except ValueError:   # all values identical
                row[f"KW_{v}_p"] = np.nan
        rows.append(row)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "thal_by_group_tests.csv", index=False)
    print(T.T.to_string(), flush=True)
    cov = pd.crosstab([d.origin, d.donor_group], d.thal.isna().map({True: "Thal missing", False: "Thal recorded"}))
    cov.to_csv(OUT / "thal_coverage_by_bank_group.csv")
    print(cov.to_string(), flush=True)
    return T


def continuous(d):
    rows = []
    pdd = d[(d.condition == "PD")].dropna(subset=["thal"])
    for v in [c for c in d.columns if c.startswith("frac_") or c.endswith("_score")]:
        for lab, s in [("PD donors", pdd), (f"PD donors without {EXCEPTION}", pdd[pdd.index != EXCEPTION])]:
            x = s[[v, "thal", "age", "origin"]].dropna()
            r, p = stats.spearmanr(x.thal, x[v])
            try:
                f = smf.ols(f"Q('{v}') ~ thal + age + C(origin)", data=x).fit()
                b, pb = f.params["thal"], f.pvalues["thal"]
            except Exception:
                b, pb = np.nan, np.nan
            rows.append(dict(variable=v, subset=lab, n=len(x), spearman_rho=r, p=p, ols_beta_thal=b, ols_p_thal=pb))
    C = pd.DataFrame(rows)
    from common import bh
    C["q_bh"] = C.groupby("subset")["p"].transform(lambda p: bh(p.values))
    C.to_csv(OUT / "states_vs_thal_pd.csv", index=False)
    print(C.round(4).to_string(), flush=True)
    return C


def figure(d, T, C):
    fig, axes = plt.subplots(1, 5, figsize=(19, 3.8), gridspec_kw={"width_ratios": [1.1, 0.9, 1, 1, 1]})
    fig.subplots_adjust(wspace=0.45)
    order = ["Other", "Reactive", "UPR"]
    ax = axes[0]
    s = d.dropna(subset=["thal"])
    for i, g in enumerate(order):
        x = s[s.donor_group == g]
        for cond, mk in [("Control", "o"), ("PD", "s")]:
            xx = x[x.condition == cond]
            ax.scatter(i + RNG.uniform(-0.18, 0.18, len(xx)), xx.thal + RNG.uniform(-0.08, 0.08, len(xx)), marker=mk, s=26,
                       c=GROUP_COLORS[g], edgecolor=INK if cond == "PD" else "white", lw=0.5, zorder=3)
        if EXCEPTION in x.index:
            ax.annotate(EXC_LABEL, (i, x.loc[EXCEPTION, "thal"]), xytext=(8, -2), textcoords="offset points", fontsize=7)
    ax.set_xticks(range(3), [f"{g}\n(n={int((s.donor_group == g).sum())})" for g in order])
    ax.set_ylabel("Thal phase"); ax.set_ylim(-0.4, 5.4)
    ax.scatter([], [], marker="o", c="grey", label="control"); ax.scatter([], [], marker="s", c="grey", edgecolor=INK, label="PD")
    ax.legend(fontsize=7, loc="upper left")
    ax.set_title("a  Thal phase per donor", fontsize=9, loc="left")
    ax = axes[1]
    for k, (lab, sub) in enumerate([("all", s), ("PD", s[s.condition == "PD"])]):
        fr = [((sub.donor_group == g) & (sub.thal == 0)).sum() / max(1, (sub.donor_group == g).sum()) for g in order]
        ax.bar(np.arange(3) + (k - 0.5) * 0.38, fr, width=0.36, color=[GROUP_COLORS[g] for g in order],
               alpha=1 if k == 0 else 0.55, edgecolor=INK if k == 1 else "none", lw=0.6)
    t = T.set_index("subset")
    ax.set_xticks(range(3), order); ax.set_ylim(0, 1.05); ax.set_ylabel("fraction of donors with Thal 0")
    ax.set_title(f"b  Donors with Thal 0\n(solid all, pale PD; Fisher UPR vs rest\np = {t.loc['all donors', 'fisher_UPR_vs_rest_p']:.2f} all, "
                 f"{t.loc['PD donors', 'fisher_UPR_vs_rest_p']:.2f} PD)", fontsize=8.5, loc="left")
    pdd = d[d.condition == "PD"].dropna(subset=["thal"])
    for ax, v, lab, let in [(axes[2], "frac_AR1", "AR1 fraction of astrocytes", "c"), (axes[3], "frac_AR2", "AR2 fraction of astrocytes", "d"),
                            (axes[4], "frac_M1", "M1 fraction of microglia", "e")]:
        ax.scatter(pdd.thal + RNG.uniform(-0.1, 0.1, len(pdd)), pdd[v], c=[GROUP_COLORS[g] for g in pdd.donor_group], s=26,
                   edgecolor="white", lw=0.5, zorder=3)
        r = C[(C.variable == v) & (C.subset == "PD donors")].iloc[0]
        r2 = C[(C.variable == v) & (C.subset == f"PD donors without {EXCEPTION}")].iloc[0]
        ax.set_xlabel("Thal phase"); ax.set_ylabel(lab)
        ax.set_title(f"{let}  PD donors: ρ = {r.spearman_rho:.2f}, p = {r.p:.2f}\nwithout {EXC_LABEL}: ρ = {r2.spearman_rho:.2f}, p = {r2.p:.2f}",
                     fontsize=8.5, loc="left")
    save_figure(fig, FIG / "F25_thal_by_group")


def main():
    d = donor_table()
    print(d.loc[[EXCEPTION]].T.to_string(), flush=True)
    T = tests(d)
    C = continuous(d)
    figure(d, T, C)
    print("done", flush=True)


if __name__ == "__main__":
    main()
