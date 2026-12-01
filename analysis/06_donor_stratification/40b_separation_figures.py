"""Figures for R2.4a/b (script 40 outputs + Xenium spatial groups).
F42  UPR vs Reactive Spearman rho across donor x region units (this study, Fullard, Menon; astrocytes, microglia):
     raw, after technical covariates (T), after T + age and sex (TD), and within PD (T); diamonds = real modules,
     grey bars = 5-95% range of 100 expression-matched random gene sets under the same model.
F43  Xenium spatial donor group (GloScope, Fig. 4A) of the caudate (rows) vs the putamen (columns) of the same donor;
     agreement, Cohen's kappa and a permutation p (putamen labels shuffled across donors).
Outputs figures/40_upr_reactive_covariates/F42_*.pdf|png, F43_*.pdf|png; results/40_upr_reactive_covariates/xenium_region_concordance.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import cohen_kappa_score
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, INK, MUTED, GRID, CMAP_SEQ, POPULATION_COLORS
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
IN = RESULTS / "40_upr_reactive_covariates"; FIG = FIGURES / "40_upr_reactive_covariates"
DS = [("this_study_striatum", "This study\n(caudate, putamen)"), ("fullard2024_multiregion", "Fullard 2024\n(5 regions)"),
      ("menon2026", "Menon 2026\n(4 regions)")]
MODELS = [("raw", "Raw"), ("T", "Technical"), ("TD", "Technical\n+ age, sex"), ("T_PD_only", "Technical,\nPD only")]
COL = {k: POPULATION_COLORS[k] for k in ("Astrocytes", "Microglia")}
GROUPS = ["Homeostatic 1", "Homeostatic 2", "Reactive", "UPR-high"]


def fig_separation():
    S = pd.concat([pd.read_csv(IN / f"{d}__separation_after_covariates.csv") for d, _ in DS if (IN / f"{d}__separation_after_covariates.csv").exists()])
    S.to_csv(IN / "separation_after_covariates.csv", index=False)
    fig, axes = plt.subplots(1, len(DS), figsize=(7.2, 2.4), sharey=True)
    for ax, (d, lab) in zip(axes, DS):
        for j, ct in enumerate(["Astrocytes", "Microglia"]):
            for i, (m, _) in enumerate(MODELS):
                r = S[(S.dataset == d) & (S.celltype == ct) & (S.model == m)]
                if r.empty:
                    continue
                r = r.iloc[0]; x = i + (j - 0.5) * 0.32
                ax.plot([x, x], [r.null_q05, r.null_q95], color=GRID, lw=4, solid_capstyle="butt", zorder=1)
                ax.plot(x, r.null_mean, "_", color=MUTED, ms=6, zorder=2)
                ax.scatter(x, r.rho, marker="D", s=18, color=COL[ct], edgecolor=INK, lw=0.3, zorder=3,
                           label=ct if (i == 0 and d == DS[0][0]) else None)
                if r.p_less < 0.05:
                    ax.text(x, r.rho - 0.07, "*", ha="center", va="top", fontsize=7)
        ax.axhline(0, color=MUTED, lw=0.5, ls="--")
        ax.set_xticks(range(len(MODELS))); ax.set_xticklabels([m[1] for m in MODELS], fontsize=5.5)
        ax.set_title(lab, fontsize=7)
    axes[0].set_ylim(-0.62, 0.95)
    axes[0].set_ylabel("Spearman ρ, UPR vs Reactive\n(donor × region units)")
    axes[0].legend(frameon=False, fontsize=6, loc="upper left")
    fig.text(0.99, -0.06, "Grey bar: 5–95% of 100 matched random gene sets; *: real ρ below the random sets (p < 0.05)",
             ha="right", fontsize=5.5, color=MUTED)
    save_figure(fig, FIG / "F42_separation_after_covariates")
    plt.close(fig)


def fig_xenium():
    r = pd.read_csv(RESULTS / "27_spatial_multipanel" / "replicates.csv")
    p = r.pivot_table(index="sample", columns="region", values="spatial_group", aggfunc="first").dropna()
    ct = pd.crosstab(p.Caudate, p.Putamen).reindex(index=GROUPS, columns=GROUPS, fill_value=0)
    rng = np.random.default_rng(0)
    agree = float((p.Caudate == p.Putamen).mean())
    null = np.array([(p.Caudate.values == rng.permutation(p.Putamen.values)).mean() for _ in range(10000)])
    res = dict(n_donors=len(p), n_pd=int((r.drop_duplicates("sample").set_index("sample").loc[p.index].condition == "PD").sum()),
               agreement=agree, kappa=cohen_kappa_score(p.Caudate, p.Putamen), null_agreement=null.mean(),
               p_perm=(1 + (null >= agree).sum()) / (1 + len(null)),
               upr_reactive_discordant=int(((p.Caudate == "UPR-high") & (p.Putamen == "Reactive") | (p.Caudate == "Reactive") & (p.Putamen == "UPR-high")).sum()))
    pd.DataFrame([res]).to_csv(IN / "xenium_region_concordance.csv", index=False)
    print(res, flush=True)
    fig, ax = plt.subplots(figsize=(2.3, 2.0))
    ax.imshow(ct.values, cmap=CMAP_SEQ, vmin=0)
    for i in range(4):
        for j in range(4):
            v = ct.values[i, j]
            ax.text(j, i, str(v), ha="center", va="center", fontsize=7, color="white" if v > ct.values.max() / 2 else INK)
    ax.set_xticks(range(4)); ax.set_xticklabels(GROUPS, rotation=40, ha="right"); ax.set_yticks(range(4)); ax.set_yticklabels(GROUPS)
    ax.set_xlabel("Putamen (Xenium)"); ax.set_ylabel("Caudate (Xenium)")
    ax.set_title(f"Same donor, n = {res['n_donors']}\nagreement {agree:.0%}, κ = {res['kappa']:.2f}, p < 0.0001" if res["p_perm"] < 2e-4
                 else f"agreement {agree:.0%}, κ = {res['kappa']:.2f}, p = {res['p_perm']:.3g}", fontsize=6.5)
    ax.spines[:].set_visible(False)
    save_figure(fig, FIG / "F43_xenium_region_concordance")
    plt.close(fig)


if __name__ == "__main__":
    FIG.mkdir(parents=True, exist_ok=True); IN.mkdir(parents=True, exist_ok=True)
    fig_xenium()
    fig_separation()
