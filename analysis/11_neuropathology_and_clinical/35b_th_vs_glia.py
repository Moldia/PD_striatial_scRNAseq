"""Striatal TH loss (dopaminergic denervation) vs striatal glial states (Reviewer 1, comment 10).

The reviewer asked for nigral neuron loss as a complementary correlate to LB density, because LB counts become
sparse when the neurons carrying them die. TH+ area in caudate/putamen (35a) measures the loss of nigrostriatal
terminals in the very region that was sequenced, so it is matched to each donor x region sample.

Tests (Spearman unless stated; units = donor x region, region-matched TH):
1. TH PD vs control per region (Mann-Whitney; all 16 IHC donors and the 12 sequenced ones).
2. TH vs LB density (region-matched), LBD Braak, SN pallor and disease duration -> does LB sparsity track TH loss?
3. TH vs CLR abundance of the 13 subpopulations of the LB analysis of the manuscript (Methods: proportions of all
   nuclei of the sample, CLR, samples with >= 50 nuclei) and vs the astrocyte / microglia UPR and Reactive scores
   (mean module score per sample, schemes S5 / S5c): (a) PD samples; (b) all sequenced samples, partial Spearman
   adjusted for condition. BH within each family. Sensitivity: without A7 caudate (small hand-drawn ROI, 21% TH+,
   vs 0.13% in its putamen).
4. TH by donor group of the sample (UPR / Reactive / Other; PD samples; Kruskal-Wallis).
Outputs: results/35_th/*.csv, figures/35_th/F36_th_vs_glia.{pdf,png}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, load_cell_obs, load_metadata, bh, anon
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)
from style import apply_style, save_figure, CONDITION_COLORS, GROUP_COLORS, CMAP_DIV, heatmap

OUT = RESULTS / "35_th"
FIG = FIGURES / "35_th"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
SUBPOPS = ["A0", "AR1", "AR2", "MH", "MH_HSP", "M1", "DAM", "OPCs-A", "PDAOPCs", "MOL-A", "PDAO-1", "PDAO-2", "PDAO-3"]
SCORES = {"S5_scores_astro_mean_upr": "Astro UPR score", "S5_scores_astro_mean_reactive": "Astro Reactive score",
          "S5c_scores_micro_mean_upr": "Micro UPR score", "S5c_scores_micro_mean_reactive": "Micro Reactive score"}
MIN_NUCLEI, PSEUDO = 50, 0.5
EXCLUDE_SENS = (raw("A7"), "Caudate")


def partial_spearman(x, y, z):
    """Spearman correlation of x and y after removing a binary covariate z from both ranks."""
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    Z = np.column_stack([np.ones(len(z)), z])
    res = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    ex, ey = res(rx), res(ry)
    r = np.corrcoef(ex, ey)[0, 1]
    n = len(x)
    t = r * np.sqrt((n - 3) / max(1 - r ** 2, 1e-12))
    return r, 2 * stats.t.sf(abs(t), n - 3)


def build_units():
    th = pd.read_csv(OUT / "th_by_donor_region.csv", dtype={"Subject": str})
    meta = load_metadata()
    obs = load_cell_obs()
    cnt = pd.crosstab(obs["unit"], obs["subpopulations"])
    tot = cnt.sum(axis=1)
    lg = np.log(cnt + PSEUDO)
    clr = lg.sub(lg.mean(axis=1), axis=0)[SUBPOPS].add_prefix("clr_")
    cls = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    u = th[th.in_cohort].copy()
    u["unit"] = u.Subject + "_" + u.Region
    u["n_nuclei"] = u.unit.map(tot).fillna(0).astype(int)
    u = u.join(clr, on="unit").join(cls[list(SCORES) + ["final_group"]], on="unit")
    u["condition"] = u.Subject.map(meta["condition"])
    reg = u.Region.map({"Caudate": "lb_density_cn", "Putamen": "lb_density_pu"})
    u["lb_density_region"] = [meta.loc[s, c] for s, c in zip(u.Subject, reg)]
    for c in ["lbd_braak", "sn_pallor", "disease_duration", "age", "pmi_h"]:
        u[c] = u.Subject.map(meta[c])
    u["sequenced"] = u.n_nuclei >= MIN_NUCLEI
    return th, u


def corr_table(u, features, label):
    rows = []
    seq = u[u.sequenced]
    for sens in [False, True]:
        d = seq[~((seq.Subject == EXCLUDE_SENS[0]) & (seq.Region == EXCLUDE_SENS[1]))] if sens else seq
        for f in features:
            pdu = d[d.condition == "PD"][["th_pos_pct", f]].dropna()
            r, p = stats.spearmanr(pdu.th_pos_pct, pdu[f])
            a = d[["th_pos_pct", f, "condition"]].dropna()
            rp, pp = partial_spearman(a.th_pos_pct.values, a[f].values, (a.condition == "PD").astype(float).values)
            rows.append(dict(feature=f, family=label, without_A7_caudate=sens, n_pd=len(pdu), rho_pd=r, p_pd=p,
                             n_all=len(a), rho_partial_all=rp, p_partial_all=pp))
    t = pd.DataFrame(rows)
    for col in ["p_pd", "p_partial_all"]:
        t["q" + col[1:]] = t.groupby("without_A7_caudate")[col].transform(lambda p: bh(p.values))
    return t


def main():
    th, u = build_units()
    u.to_csv(OUT / "th_units_table.csv", index=False)

    # 1. PD vs control --------------------------------------------------------------------------------------------
    rows = []
    for subset, d in [("all IHC donors", th), ("sequenced cohort", th[th.in_cohort])]:
        for region in ["Caudate", "Putamen"]:
            x = d[d.Region == region]
            a, b = x[x.condition_th_file == "PD"].th_pos_pct, x[x.condition_th_file == "Control"].th_pos_pct
            rows.append(dict(subset=subset, region=region, n_pd=len(a), n_ctrl=len(b), median_pd=a.median(),
                             median_ctrl=b.median(), p_mwu=stats.mannwhitneyu(a, b).pvalue))
    t1 = pd.DataFrame(rows)
    t1.to_csv(OUT / "th_pd_vs_control.csv", index=False)

    # 2. TH vs other pathology measures (PD samples; all IHC-matched sequenced-cohort donors) ---------------------
    # region-matched LB density per sample; donor-level variables vs the donor's mean TH (one value per donor)
    rows = []
    donors = u.groupby("Subject").agg(th_pos_pct=("th_pos_pct", "mean"), condition=("condition", "first"),
                                      **{c: (c, "first") for c in ["lbd_braak", "sn_pallor", "disease_duration",
                                                                   "age", "pmi_h"]})
    for var in ["lb_density_region", "lbd_braak", "sn_pallor", "disease_duration", "age", "pmi_h"]:
        src, level = (u, "sample") if var == "lb_density_region" else (donors, "donor")
        for subset, d in [("PD", src[src.condition == "PD"]), ("all", src)]:
            x = d[["th_pos_pct", var]].dropna()
            r, p = stats.spearmanr(x.th_pos_pct, x[var]) if len(x) > 3 and x[var].nunique() > 1 else (np.nan, np.nan)
            n_donors = d.loc[x.index, "Subject"].nunique() if level == "sample" else len(x)
            rows.append(dict(variable=var, level=level, subset=subset, n=len(x), n_donors=n_donors, rho=r, p=p))
    # validation of TH as a readout of nigral degeneration: all 16 IHC donors, per region
    meta_all = load_metadata(cohort_only=False)
    w = th.pivot(index="Subject", columns="Region", values="th_pos_pct").join(meta_all[["sn_pallor", "lbd_braak"]])
    for var in ["sn_pallor", "lbd_braak"]:
        for region in ["Putamen", "Caudate"]:
            x = w[[region, var]].dropna()
            r, p = stats.spearmanr(x[region], x[var])
            rows.append(dict(variable=var, level=f"donor, {region} TH", subset="all IHC donors", n=len(x),
                             n_donors=len(x), rho=r, p=p))
    t2 = pd.DataFrame(rows)
    t2.to_csv(OUT / "th_vs_pathology.csv", index=False)

    # 3. TH vs glial states / programme scores -------------------------------------------------------------------
    t3 = pd.concat([corr_table(u, ["clr_" + s for s in SUBPOPS], "subpopulation CLR"),
                    corr_table(u, list(SCORES), "programme score")])
    t3.to_csv(OUT / "th_vs_glial_states.csv", index=False)

    # 4. TH by donor group (PD samples) ---------------------------------------------------------------------------
    g = u[(u.condition == "PD") & u.sequenced & u.final_group.isin(["UPR", "Reactive", "Other"])]
    grp = {k: v.th_pos_pct.values for k, v in g.groupby("final_group")}
    p_kw = stats.kruskal(*grp.values()).pvalue if len(grp) > 1 else np.nan
    t4 = g.groupby("final_group").th_pos_pct.agg(["size", "median", "min", "max"]).assign(p_kruskal=p_kw)
    t4.to_csv(OUT / "th_by_donor_group.csv")

    pd.set_option("display.width", 250)
    print(t1.round(4).to_string(), "\n")
    print(t2.round(3).to_string(), "\n")
    print(t3[~t3.without_A7_caudate].round(3).to_string(), "\n")
    print(t4.round(3).to_string(), "\n")
    print(u[["code", "Region", "condition", "th_pos_pct", "n_nuclei", "final_group", "lb_density_region"]].to_string())
    figure(th, u, t1, t2, t3, g, p_kw)


def figure(th, u, t1, t2, t3, g, p_kw):
    apply_style()
    fig, axes = plt.subplots(1, 5, figsize=(19, 3.9), gridspec_kw=dict(width_ratios=[1.1, 0.8, 1, 0.9, 1.25], wspace=0.55))
    rng = np.random.default_rng(0)
    # A: TH by condition and region
    ax = axes[0]
    for i, region in enumerate(["Caudate", "Putamen"]):
        for j, cond in enumerate(["Control", "PD"]):
            d = th[(th.Region == region) & (th.condition_th_file == cond)]
            x = i * 2.6 + j + rng.uniform(-0.15, 0.15, len(d))
            ax.scatter(x[d.in_cohort.values], d.th_pos_pct[d.in_cohort], s=26, color=CONDITION_COLORS[cond],
                       edgecolor="k", lw=0.4, zorder=3)
            ax.scatter(x[~d.in_cohort.values], d.th_pos_pct[~d.in_cohort], s=26, facecolor="white",
                       edgecolor=CONDITION_COLORS[cond], lw=1.1, zorder=3)
            ax.hlines(d.th_pos_pct.median(), i * 2.6 + j - 0.3, i * 2.6 + j + 0.3, color="k", lw=1.2, zorder=4)
        p = t1[(t1.subset == "all IHC donors") & (t1.region == region)].p_mwu.iloc[0]
        ax.text(i * 2.6 + 0.5, 40, f"p = {p:.3f}", ha="center", fontsize=8)
    ax.set_yscale("log")
    ax.set_ylim(0.05, 80)
    ax.set_xticks([0, 1, 2.6, 3.6], ["Ctrl", "PD", "Ctrl", "PD"])
    ax.text(0.5, -0.17, "Caudate", transform=ax.get_xaxis_transform(), ha="center")
    ax.text(3.1, -0.17, "Putamen", transform=ax.get_xaxis_transform(), ha="center")
    ax.set_ylabel("TH+ area (%)")
    ax.set_title("a  Striatal TH immunoreactivity", loc="left")
    ax.scatter([], [], s=26, color="grey", edgecolor="k", lw=0.4, label="sequenced")
    ax.scatter([], [], s=26, facecolor="white", edgecolor="grey", lw=1.1, label="IHC only")
    ax.legend(frameon=False, fontsize=7, loc="lower left")

    # B: validation, putamen TH vs SN depigmentation (all IHC donors)
    ax = axes[1]
    meta_all = load_metadata(cohort_only=False)
    w = th[th.Region == "Putamen"].set_index("Subject").join(meta_all[["sn_pallor"]])
    for cond in ["Control", "PD"]:
        x = w[w.condition_th_file == cond]
        ax.scatter(x.sn_pallor + rng.uniform(-0.12, 0.12, len(x)), x.th_pos_pct, s=26, color=CONDITION_COLORS[cond],
                   edgecolor="k", lw=0.4, label=cond)
    rv = t2[(t2.level == "donor, Putamen TH") & (t2.variable == "sn_pallor")].iloc[0]
    ax.set_yscale("log")
    ax.set_xticks(sorted(w.sn_pallor.dropna().unique()))
    ax.set_xlabel("SN depigmentation (0–3)")
    ax.set_ylabel("Putamen TH+ area (%)")
    ax.set_title("b  TH tracks nigral loss", loc="left")
    ax.text(0.97, 0.97, f"ρ = {rv.rho:.2f}, p = {rv.p:.3f}\n({int(rv.n)} donors)", transform=ax.transAxes,
            ha="right", va="top", fontsize=7)
    ax.legend(frameon=False, fontsize=7, loc="lower left")

    # C: TH vs region-matched LB density
    ax = axes[2]
    d = u[["th_pos_pct", "lb_density_region", "condition", "code", "Region"]].dropna()
    for cond in ["Control", "PD"]:
        x = d[d.condition == cond]
        ax.scatter(x.th_pos_pct, x.lb_density_region * 1e6, s=28, color=CONDITION_COLORS[cond], edgecolor="k",
                   lw=0.4, label=cond, marker="o")
    for _, r in d[d.condition == "PD"].iterrows():
        ax.annotate(f"{r.code}{r.Region[0]}", (r.th_pos_pct, r.lb_density_region * 1e6), fontsize=6,
                    xytext=(3, 2), textcoords="offset points")
    rr = t2[(t2.variable == "lb_density_region") & (t2.subset == "PD")].iloc[0]
    ax.set_xscale("log")
    ax.set_xlabel("TH+ area (%)")
    ax.set_ylabel("LB density (LBs per mm²)")
    ax.set_ylim(top=ax.get_ylim()[1] * 1.15)
    ax.set_title("c  TH vs LB density (same region)", loc="left")
    ax.text(0.97, 0.97, f"PD: ρ = {rr.rho:.2f}, p = {rr.p:.2f}\n({int(rr.n)} samples, {int(rr.n_donors)} donors)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7)
    ax.legend(frameon=False, fontsize=7, loc="center right")

    # D: TH by donor group, PD samples
    ax = axes[3]
    order = [k for k in ["Other", "UPR", "Reactive"] if k in set(g.final_group)]
    for i, k in enumerate(order):
        x = g[g.final_group == k]
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(x)), x.th_pos_pct, s=30, color=GROUP_COLORS[k], edgecolor="k", lw=0.4)
        ax.hlines(x.th_pos_pct.median(), i - 0.28, i + 0.28, color="k", lw=1.2)
    ax.set_xticks(range(len(order)), [f"{k}\n(n={int((g.final_group == k).sum())})" for k in order])
    ax.set_yscale("log")
    ax.set_ylabel("TH+ area (%)")
    ax.set_title("d  TH by donor group (PD)", loc="left")
    ax.text(0.03, 0.97, f"Kruskal–Wallis p = {p_kw:.2f}", transform=ax.transAxes, va="top", fontsize=7)

    # E: correlation heatmap
    ax = axes[4]
    t = t3[~t3.without_A7_caudate].copy()
    t["label"] = [f.replace("clr_", "") if f.startswith("clr_") else SCORES[f] for f in t.feature]
    M = t[["rho_pd", "rho_partial_all"]].values
    im = heatmap(ax, M, cmap=CMAP_DIV, vmin=-1, vmax=1)
    for i, (_, r) in enumerate(t.iterrows()):
        for j, (pc, qc) in enumerate([("p_pd", "q_pd"), ("p_partial_all", "q_partial_all")]):
            s = "**" if r[qc] < 0.05 else ("*" if r[pc] < 0.05 else "")
            ax.text(j, i, f"{M[i, j]:.2f}{s}", ha="center", va="center", fontsize=6.5)
    ax.set_yticks(range(len(t)), t.label, fontsize=7)
    n_pd, n_all = int(t.n_pd.max()), int(t.n_all.max())
    ax.set_xticks([0, 1], [f"PD\n(n={n_pd})", f"All, adj.\ncondition\n(n={n_all})"], fontsize=7)
    ax.set_title("e  TH vs glial states (ρ)", loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.03)
    cb.set_label("Spearman ρ", fontsize=7)
    fig.text(0.99, 0.005, "* p < 0.05; ** FDR < 0.05", ha="right", fontsize=7)
    save_figure(fig, FIG / "F36_th_vs_glia")


if __name__ == "__main__":
    main()
