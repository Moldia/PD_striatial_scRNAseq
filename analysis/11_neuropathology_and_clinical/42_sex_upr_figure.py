"""Sex and the UPR-high program (R3.4 / Reviewer 3 Comment 4: male bias vs limited power).
F45  A  male fraction of the PD samples called UPR-high or Reactive under every classification scheme (script 03),
        against the male fraction of all PD samples (dashed); Fisher's exact p (program vs rest, male vs female, PD samples)
     B  donor-level astrocyte and microglia UPR scores of PD donors by sex (this study; points coloured by donor group)
     C  Cohen's d (male - female) of the donor UPR and Reactive scores of PD donors in this study and five external
        cohorts with donor sex (script 32), with Mann-Whitney p
Outputs figures/42_sex_upr/F45_sex_upr.pdf|png; results/32_sex_upr/sex_by_scheme.csv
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
from common import RESULTS, FIGURES
from style import apply_style, save_figure, INK, MUTED, GRID, GROUP_COLORS
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
OUT = RESULTS / "32_sex_upr"; FIG = FIGURES / "42_sex_upr"
SCHEMES = ["S0_original", "S1_grid_modal", "S2_order_free", "S3a_ctrl90", "S3b_gmm", "S4_binomial",
           "S5_scores_astro", "S5b_scores_astro_m22", "S5c_scores_micro", "S6_multicellular", "S8_bootstrap", "final_group"]
LAB = {"final_group": "Final groups"}
EXT = ["Fullard 2024", "Kamath 2022", "Wang 2024", "Martirosyan 2024", "Menon 2026 (putamen+nigra+cortex)"]
PCOL = {"UPR": GROUP_COLORS["UPR"], "Reactive": GROUP_COLORS["Reactive"]}


def pfmt(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.2f}" if p >= 0.01 else f"p = {p:.3f}"


def by_scheme():
    U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv")
    U = U[U.Condition == "PD"]
    rows = []
    for s in SCHEMES:
        d = U[~U[s].astype(str).isin(["Unclassified", "Uncertain", "Borderline", "nan"])]
        for g in ["UPR", "Reactive"]:
            t = pd.crosstab(d[s] == g, d.sex).reindex(index=[True, False], columns=["M", "F"]).fillna(0)
            rows.append(dict(scheme=s, program=g, n_pd_samples=len(d), male=int(t.loc[True, "M"]), female=int(t.loc[True, "F"]),
                             male_frac_all_pd=(d.sex == "M").mean(), p_fisher=stats.fisher_exact(t.values)[1]))
    r = pd.DataFrame(rows)
    r["male_frac"] = r.male / (r.male + r.female)
    r.to_csv(OUT / "sex_by_scheme.csv", index=False)
    return r


def panel_a(ax, r):
    y = np.arange(len(SCHEMES))[::-1]
    ref = r.male_frac_all_pd.median()
    ax.axvline(ref, color=MUTED, lw=0.6, ls="--")
    for k, g in enumerate(["UPR", "Reactive"]):
        q = r[r.program == g].set_index("scheme").loc[SCHEMES]
        yy = y + (0.17 if g == "UPR" else -0.17)
        ax.scatter(q.male_frac, yy, s=14, color=PCOL[g], edgecolor=INK, lw=0.3, zorder=3,
                   label="UPR-high" if g == "UPR" else "Reactive")
        for yi, (_, row) in zip(yy, q.iterrows()):
            ax.text(1.04 + 0.42 * k, yi + 0.17 * (1 - 2 * k) * 0, f"{row.male}/{row.male + row.female}, {pfmt(row.p_fisher)}", fontsize=5,
                    va="center", color=PCOL[g] if row.p_fisher < 0.05 else MUTED, fontweight="bold" if row.p_fisher < 0.05 else "normal",
                    transform=ax.get_yaxis_transform())
        ax.text(1.04 + 0.42 * k, len(SCHEMES) - 0.3, "UPR-high" if g == "UPR" else "Reactive", fontsize=5.5, color=PCOL[g],
                transform=ax.get_yaxis_transform(), va="bottom")
    ax.set_yticks(y); ax.set_yticklabels([LAB.get(s, s.split("_")[0]) for s in SCHEMES], fontsize=6)
    ax.set_xlim(0.3, 1.02); ax.set_ylim(-0.7, len(SCHEMES) - 0.3); ax.set_xlabel("Male fraction of PD samples in the group")
    ax.text(ref - 0.01, len(SCHEMES) - 0.4, f"all PD samples ({ref:.0%})", fontsize=5, color=MUTED, ha="right", va="top")
    ax.set_title("Classification schemes: males / samples in group, Fisher's exact p", fontsize=6.5, loc="left", pad=10)


def own_pd():
    o = pd.read_csv(RESULTS / "20_amyloid" / "donor_amyloid.csv")
    return o[o.condition == "PD"]


def panel_b(axes, o):
    rng = np.random.default_rng(0)
    for ax, ct in zip(axes, ["astro", "micro"]):
        col = f"{ct}_UPR_score"; d = o.dropna(subset=[col])
        for i, s in enumerate(["M", "F"]):
            q = d[d.sex == s]
            ax.boxplot(q[col], positions=[i], widths=0.5, showfliers=False, medianprops=dict(color=INK, lw=0.8),
                       boxprops=dict(color=MUTED, lw=0.5), whiskerprops=dict(color=MUTED, lw=0.5), capprops=dict(color=MUTED, lw=0.5))
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(q)), q[col], s=8, lw=0.2, edgecolor=INK, zorder=3,
                       color=[GROUP_COLORS.get(g, GROUP_COLORS["Other"]) for g in q.donor_group.fillna("Other")])
        a, b = d.loc[d.sex == "M", col], d.loc[d.sex == "F", col]
        ax.set_xticks([0, 1]); ax.set_xticklabels([f"Male\n(n = {len(a)})", f"Female\n(n = {len(b)})"], fontsize=6)
        ax.set_title(f"{'Astrocytes' if ct == 'astro' else 'Microglia'}\n{pfmt(stats.mannwhitneyu(a, b).pvalue)}", fontsize=6.5)
    axes[0].set_ylabel("Donor UPR score (PD donors)")


def panel_c(ax, o):
    S = pd.read_csv(OUT / "sex_scores.csv")
    S = S[(S.subset == "PD donors") & S.score.isin(["score_upr", "score_reactive"])]
    rows = []
    for ct, k in [("Astrocytes", "astro"), ("Microglia", "micro")]:
        for g, sc in [("UPR", "UPR"), ("Reactive", "Reactive")]:
            col = f"{k}_{sc}_score"; d = o.dropna(subset=[col])
            a, b = d.loc[d.sex == "M", col], d.loc[d.sex == "F", col]
            sd = np.sqrt(((len(a) - 1) * a.var() + (len(b) - 1) * b.var()) / (len(a) + len(b) - 2))
            rows.append(dict(dataset="This study", celltype=ct, program=g, d=(a.mean() - b.mean()) / sd,
                             p=stats.mannwhitneyu(a, b).pvalue, n_m=len(a), n_f=len(b)))
    for _, r in S.iterrows():
        rows.append(dict(dataset=r.dataset.split(" (")[0], celltype=r.celltype, program="UPR" if r.score == "score_upr" else "Reactive",
                         d=r.cohen_d, p=r.p_mwu, n_m=r.n_male, n_f=r.n_female))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "sex_effect_sizes_pd.csv", index=False)
    ds = ["This study"] + [e.split(" (")[0] for e in EXT]
    lab, y = [], 0
    for ct in ["Astrocytes", "Microglia"]:
        for dname in ds:
            q = R[(R.dataset == dname) & (R.celltype == ct)]
            if q.empty:
                continue
            for _, r in q.iterrows():
                yy = -y + (0.15 if r.program == "UPR" else -0.15)
                ax.scatter(r.d, yy, marker="D", s=14, color=PCOL[r.program], edgecolor=INK, lw=0.3, zorder=3)
                if r.p < 0.05:
                    ax.text(r.d, yy + 0.05, "*", ha="center", va="bottom", fontsize=7)
            n = q.iloc[0]
            lab.append((-y, f"{ct[:5]}.  {dname} ({int(n.n_m)} M / {int(n.n_f)} F)"))
            y += 1
        y += 0.5
    ax.axvline(0, color=MUTED, lw=0.6, ls="--")
    ax.set_yticks([l[0] for l in lab]); ax.set_yticklabels([l[1] for l in lab], fontsize=5.5)
    ax.set_xlabel("Cohen's d, male − female (PD donors)")
    ax.scatter([], [], marker="D", s=14, color=PCOL["UPR"], edgecolor=INK, lw=0.3, label="UPR score")
    ax.scatter([], [], marker="D", s=14, color=PCOL["Reactive"], edgecolor=INK, lw=0.3, label="Reactive score")
    ax.legend(frameon=False, fontsize=5.5, loc="upper left", handletextpad=0.2)
    ax.set_title("Donor scores by sex across cohorts (*: Mann–Whitney p < 0.05)", fontsize=6.5, loc="left")
    print(R.round(3).to_string(), flush=True)


if __name__ == "__main__":
    FIG.mkdir(parents=True, exist_ok=True)
    r = by_scheme(); o = own_pd()
    print(r.round(3).to_string(), flush=True)
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.0, 0.75, 0.42, 0.42], height_ratios=[1, 1.05], wspace=0.6, hspace=0.45)
    ax_a = fig.add_subplot(gs[0, 0]); ax_b = [fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[0, 3])]
    ax_c = fig.add_subplot(gs[1, 1:])
    panel_a(ax_a, r); panel_b(ax_b, o); panel_c(ax_c, o)
    save_figure(fig, FIG / "F45_sex_upr")
