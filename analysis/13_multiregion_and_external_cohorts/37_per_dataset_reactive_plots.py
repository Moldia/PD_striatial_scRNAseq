"""Per-dataset views of why Reactive is not PD-associated outside our cohort.
Fig F  one row per dataset: donor-level astrocyte Reactive (m22), microglia Reactive (m5), and, for contrast, astrocyte UPR (m1) and microglia UPR (m9);
       control vs PD, dashed line = control 90th percentile; text = Cohen d, Mann-Whitney p, % of PD donors above that line.
Fig G  the same for each region of the three multi-region cohorts (this study, Menon, Fullard), Reactive only.
Fig H  this study by brain bank: Reactive and UPR scores, control vs PD within Harvard, UK Brain Bank, NIH.
Score = pseudobulk module z of script 16 (donor value = mean over the regions that contain both groups; Kamath: nigra only).
Outputs figures/34_integrated/Fig_F_per_dataset_reactive, Fig_G_per_region_reactive, Fig_H_bank_this_study (pdf, png)"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, INK, MUTED, GRID
apply_style(**{"font__size": 6.5, "axes__spines.top": False, "axes__spines.right": False})
IN = RESULTS / "16_module_consistency"
DS = [("this_study_striatum", "This study"), ("xu2023_putamen", "Xu"), ("menon2026", "Menon"), ("fullard2024_multiregion", "Fullard"), ("smajic2022_midbrain", "Smajić"),
      ("kamath2022_sn", "Kamath"), ("wang2024_sn", "Wang"), ("martirosyan2024_sn", "Martirosyan"), ("zhu2024_pfc", "Zhu")]
PAN = [("Astrocytes", "Reactive alt (m22)", "Astrocytes · Reactive (m22)", "#9c4a8f"), ("Microglia", "Reactive (m5)", "Microglia · Reactive (m5)", "#9c4a8f"),
       ("Astrocytes", "UPR (m1)", "Astrocytes · UPR (m1)", "#2b8a67"), ("Microglia", "UPR (m9)", "Microglia · UPR (m9)", "#2b8a67")]
CC = {"Control": "#1ec167", "PD": "#ffd652"}
rng = np.random.default_rng(0)
U = {d: pd.read_csv(IN / f"{d}__unit_scores.csv").assign(donor=lambda x: x.unit.str.split("|").str[0]) for d, _ in DS}
def eff(a, b):
    n1, n2 = len(a), len(b); sd = np.sqrt(((n1 - 1) * a.var() + (n2 - 1) * b.var()) / (n1 + n2 - 2)); return (a.mean() - b.mean()) / sd, stats.mannwhitneyu(a, b).pvalue
def strip(ax, c, p, col):
    for k, (v, lab) in enumerate([(c, "Control"), (p, "PD")]):
        x = k + rng.uniform(-0.17, 0.17, len(v)); ax.scatter(x, v, s=7, color=CC[lab], edgecolor="#555", lw=0.25, zorder=3, alpha=0.9)
        ax.hlines(np.median(v), k - 0.3, k + 0.3, color=INK, lw=1.1, zorder=4)
        ax.boxplot([v], positions=[k], widths=0.5, showfliers=False, showcaps=False, patch_artist=False, boxprops=dict(color="#999", lw=0.6), whiskerprops=dict(color="#999", lw=0.6), medianprops=dict(lw=0))
    ax.axhline(np.quantile(c, 0.9), color=col, ls=(0, (3, 2)), lw=0.9, zorder=2)
    d, pv = eff(p, c); tail = (p > np.quantile(c, 0.9)).mean()
    ax.text(0.5, 0.97, f"d = {d:+.2f}, p = {pv:.2g}\n{tail:.0%} of PD > control p90", transform=ax.transAxes, ha="center", va="top", fontsize=5.4, color=INK)
    ax.set_xlim(-0.6, 1.6); ax.set_xticks([0, 1]); ax.set_xticklabels([f"ctrl\nn={len(c)}", f"PD\nn={len(p)}"], fontsize=5.5); ax.tick_params(axis="y", labelsize=5.5, length=2)
    lo, hi = min(c.min(), p.min()), max(c.max(), p.max()); ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.45 * (hi - lo))
def donor_level(d, ct, mod, regions=None):
    u = U[d]; x = u[(u.celltype == ct) & (u.module == mod)]
    ok = [r for r, h in x.groupby("region") if (h.condition == "PD").sum() >= 3 and (h.condition == "Control").sum() >= 3]
    x = x[x.region.isin(ok if regions is None else regions)]
    return x.groupby("donor").agg(s=("score_z", "mean"), c=("condition", "first")).reset_index()
# Fig F
fig, axs = plt.subplots(len(DS), 4, figsize=(8.2, 1.52 * len(DS)), gridspec_kw=dict(wspace=0.32, hspace=0.62, left=0.1, right=0.995, top=0.955, bottom=0.04))
for i, (d, nm) in enumerate(DS):
    for j, (ct, mod, title, col) in enumerate(PAN):
        ax = axs[i, j]; x = donor_level(d, ct, mod)
        if i == 0: ax.set_title(title, fontsize=6.8, color=col, fontweight="bold", loc="left", pad=8)
        c, p = x[x.c == "Control"].s, x[x.c == "PD"].s
        if len(c) < 3 or len(p) < 3: ax.axis("off"); continue
        strip(ax, c, p, col)
        if j == 0: ax.set_ylabel(f"{nm}\nscore (z)", fontsize=6.3, fontweight="bold")
        else: ax.set_ylabel("score (z)", fontsize=5.5, color=MUTED)
fig.text(0.1, 0.005, "Each point is a donor (mean over regions with both groups). Dashed line: 90th percentile of control donors. Reactive panels (purple) are the claim; UPR panels (green) are the contrast that does reproduce.", fontsize=5.8, color=MUTED)
save_figure(fig, FIGURES / "34_integrated" / "Fig_F_per_dataset_reactive")
# Fig G
ROWS = []
for d, nm in [("this_study_striatum", "This study"), ("menon2026", "Menon"), ("fullard2024_multiregion", "Fullard")]:
    for r in sorted(U[d].region.unique()): ROWS.append((d, nm, r))
SH = {"dorsal motor nucleus of vagus nerve": "DMNX", "medial globus pallidus": "GPi", "prefrontal cortex": "PFC", "primary motor cortex": "M1 cortex", "primary visual cortex": "V1 cortex", "PUT": "Putamen", "SN": "Substantia nigra", "CING": "Cingulate", "MTG": "Middle temporal gyrus"}
fig, axs = plt.subplots(len(ROWS), 2, figsize=(4.6, 1.5 * len(ROWS)), gridspec_kw=dict(wspace=0.35, hspace=0.7, left=0.2, right=0.99, top=0.965, bottom=0.03))
for i, (d, nm, r) in enumerate(ROWS):
    for j, (ct, mod, title, col) in enumerate(PAN[:2]):
        ax = axs[i, j]; x = donor_level(d, ct, mod, regions=[r])
        if i == 0: ax.set_title(title, fontsize=6.8, color=col, fontweight="bold", loc="left", pad=8)
        c, p = x[x.c == "Control"].s, x[x.c == "PD"].s
        if len(c) < 3 or len(p) < 3: ax.axis("off"); continue
        strip(ax, c, p, col)
        if j == 0: ax.set_ylabel(f"{nm}\n{SH.get(r, r)}", fontsize=6.2, fontweight="bold")
save_figure(fig, FIGURES / "34_integrated" / "Fig_G_per_region_reactive")
# Fig H
m = pd.read_csv(RESULTS / "20_amyloid" / "donor_amyloid.csv"); m["donor"] = m.Subject.astype(str)
fig, axs = plt.subplots(1, 4, figsize=(8.2, 2.5), gridspec_kw=dict(wspace=0.38, left=0.06, right=0.995, top=0.8, bottom=0.2))
BK = ["Harvard", "UK-BB", "NIH"]
for ax, (ct, mod, title, col) in zip(axs, PAN):
    x = donor_level("this_study_striatum", ct, mod).merge(m[["donor", "origin"]], on="donor")
    ax.set_title(title, fontsize=6.8, color=col, fontweight="bold", loc="left")
    for k, b in enumerate(BK):
        for lab, off in [("Control", -0.17), ("PD", 0.17)]:
            v = x[(x.origin == b) & (x.c == lab)].s
            if len(v):
                ax.scatter(k + off + rng.uniform(-0.08, 0.08, len(v)), v, s=9, color=CC[lab], edgecolor="#555", lw=0.25, zorder=3)
                ax.hlines(v.median(), k + off - 0.14, k + off + 0.14, color=INK, lw=1.1, zorder=4)
        hc, hp = x[(x.origin == b) & (x.c == "Control")].s, x[(x.origin == b) & (x.c == "PD")].s
        if len(hc) >= 3 and len(hp) >= 3:
            d, pv = eff(hp, hc); ax.text(k, ax.get_ylim()[1], f"d={d:+.2f}", ha="center", va="bottom", fontsize=5.3, color=INK, clip_on=False)
    ax.set_xticks(range(3)); ax.set_xticklabels([f"{b}\n({int(((x.origin == b) & (x.c == 'Control')).sum())} ctrl, {int(((x.origin == b) & (x.c == 'PD')).sum())} PD)" for b in BK], fontsize=5.4)
    ax.set_ylabel("score (z)", fontsize=6); ax.tick_params(axis="y", labelsize=5.5, length=2)
fig.text(0.06, 0.93, "This study by brain bank (donor level; d = PD minus control within bank where ≥ 3 donors per group)", fontsize=7, fontweight="bold")
h = [plt.Line2D([], [], marker="o", ls="", color=CC[k], markeredgecolor="#555", label=k) for k in CC]
fig.legend(handles=h, loc="lower right", ncol=2, frameon=False, fontsize=6)
save_figure(fig, FIGURES / "34_integrated" / "Fig_H_bank_this_study")
