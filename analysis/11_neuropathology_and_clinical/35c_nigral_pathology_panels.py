"""Figure panels for the nigral-loss / LB statements of the R1.10 answer that had no figure (requested 2026-10-20).

Re-plots existing tests (numbers are recomputed here and checked against the stored tables):
a. SN depigmentation (0-3) by condition, donors (01_metadata/condition_vs_covariates.csv: MWU, BH)
b. SN depigmentation by donor group, PD samples (04_group_sensitivity/covariates_by_group.csv: Kruskal-Wallis)
c. NFT Braak stage by donor group, PD samples (same table)
d. disease duration and e. age at onset by donor group, PD samples (same table)
f. Spearman rho of glial state abundance (within-population proportion) vs SN depigmentation, LB Braak and LB
   density, PD samples (08_composition/state_vs_nigral_pathology.csv)
Output: figures/35_th/F37_nigral_pathology_panels.{pdf,png}; assembled as Response Figure 11H-M.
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
from common import RESULTS, FIGURES, load_metadata
from style import apply_style, save_figure, CONDITION_COLORS, GROUP_COLORS, CMAP_DIV, heatmap

FIG = FIGURES / "35_th"
ORDER = ["Other", "UPR", "Reactive"]
STATES = ["AR1", "AR2", "A0", "MH_HSP", "M1", "DAM", "MH"]
COVS = {"sn_pallor": "SN depig.", "lbd_braak": "LB Braak", "lb_density": "LB density"}


def strip(ax, d, col, title, ylabel, p, rng, integer=False):
    for i, k in enumerate(ORDER):
        x = d[d.final_group == k][col].dropna()
        jy = rng.uniform(-0.12, 0.12, len(x)) if integer else 0
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(x)), x + jy, s=16, color=GROUP_COLORS[k], edgecolor="k", lw=0.3)
        ax.hlines(x.median(), i - 0.3, i + 0.3, color="k", lw=1.2)
    ns = [int(d[d.final_group == k][col].notna().sum()) for k in ORDER]
    ax.set_xticks(range(3), [f"{k}\n({n})" for k, n in zip(ORDER, ns)], fontsize=7)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left")
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.18 * (hi - lo))
    ax.text(0.03, 0.98, f"KW p = {p:.2f}", transform=ax.transAxes, va="top", fontsize=7)


def main():
    meta = load_metadata()
    u = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    u["Subject"] = u.Subject.astype(str)
    pdu = u[(u.Condition == "PD") & u.final_group.isin(ORDER)].join(
        meta[["sn_pallor", "nft_braak", "disease_duration", "age_onset"]], on="Subject")
    stored = pd.read_csv(RESULTS / "04_group_sensitivity" / "covariates_by_group.csv").set_index("covariate").p
    pk = {}
    for c in ["sn_pallor", "nft_braak", "disease_duration", "age_onset"]:
        pk[c] = stats.kruskal(*[x[c].dropna() for _, x in pdu.groupby("final_group")]).pvalue
        assert abs(pk[c] - stored[c]) < 1e-9, (c, pk[c], stored[c])
    cond = pd.read_csv(RESULTS / "01_metadata" / "condition_vs_covariates.csv").set_index("covariate").loc["sn_pallor"]
    cor = pd.read_csv(RESULTS / "08_composition" / "state_vs_nigral_pathology.csv")

    apply_style()
    rng = np.random.default_rng(1)
    fig, axes = plt.subplots(1, 6, figsize=(19, 3.6),
                             gridspec_kw=dict(width_ratios=[0.9, 0.8, 0.8, 0.8, 0.8, 0.9], wspace=0.6))
    # a: depigmentation by condition (stacked donor counts)
    ax = axes[0]
    don = meta[meta.condition.isin(["Control", "PD"])]
    ct = pd.crosstab(don.condition, don.sn_pallor).reindex(["Control", "PD"])
    shades = plt.cm.Greys(np.linspace(0.15, 0.85, ct.shape[1]))
    bottom = np.zeros(2)
    for j, s in enumerate(ct.columns):
        ax.bar([0, 1], ct[s].values, bottom=bottom, color=shades[j], edgecolor="k", lw=0.4, label=f"{s:g}")
        bottom += ct[s].values
    ax.set_xticks([0, 1], [f"Control\n({int(cond.n_ctrl)})", f"PD\n({int(cond.n_pd)})"], fontsize=7)
    ax.set_ylabel("Donors")
    ax.set_title("a  SN depigmentation", loc="left")
    ax.text(0.03, 0.98, f"MWU FDR = {cond.p_bh:.3f}", transform=ax.transAxes, va="top", fontsize=7)
    ax.legend(title="score", frameon=False, fontsize=6.5, title_fontsize=7, loc="upper left", bbox_to_anchor=(0, 0.9))
    ax.set_ylim(0, bottom.max() * 1.35)
    # b-e: donor-level covariates by donor group (PD samples)
    strip(axes[1], pdu, "sn_pallor", "b  SN depig. by group", "SN depigmentation (0–3)", pk["sn_pallor"], rng, True)
    strip(axes[2], pdu, "nft_braak", "c  NFT Braak by group", "NFT Braak stage", pk["nft_braak"], rng, True)
    strip(axes[3], pdu, "disease_duration", "d  Disease duration", "Years", pk["disease_duration"], rng)
    strip(axes[4], pdu, "age_onset", "e  Age at onset", "Years", pk["age_onset"], rng)
    # f: state abundance vs pathology (PD samples)
    ax = axes[5]
    R = cor.pivot(index="subpopulation", columns="covariate", values="rho").reindex(index=STATES, columns=list(COVS))
    Q = cor.pivot(index="subpopulation", columns="covariate", values="q_bh").reindex(index=STATES, columns=list(COVS))
    Pv = cor.pivot(index="subpopulation", columns="covariate", values="p").reindex(index=STATES, columns=list(COVS))
    N = cor.groupby("covariate").n_units.max()
    im = heatmap(ax, R.values, cmap=CMAP_DIV, vmin=-1, vmax=1)
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            s = "**" if Q.values[i, j] < 0.05 else ("*" if Pv.values[i, j] < 0.05 else "")
            ax.text(j, i, f"{R.values[i, j]:.2f}{s}", ha="center", va="center", fontsize=6.5)
    ax.set_yticks(range(len(STATES)), [s.replace("_", "-") for s in STATES], fontsize=7)
    ax.set_xticks(range(3), [f"{v}\n(n={int(N[k])})" for k, v in COVS.items()], fontsize=7)
    ax.set_title("f   States vs pathology (PD, ρ)", loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.07, pad=0.04)
    cb.set_label("Spearman ρ", fontsize=7)
    save_figure(fig, FIG / "F37_nigral_pathology_panels")
    print({k: round(v, 3) for k, v in pk.items()}, "pallor PD vs ctrl FDR", round(cond.p_bh, 4))
    print(R.round(2).to_string())


if __name__ == "__main__":
    main()
