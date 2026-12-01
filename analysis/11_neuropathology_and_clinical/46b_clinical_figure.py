"""46b. Response Figure 30: clinical severity and the UPR / Reactive programs (R2, clinical meaning of the donor groups).

A. Spearman correlation (Menon et al. 2026, 80 PD donors) of the donor-level UPR and Reactive scores of astrocytes and microglia in putamen,
   substantia nigra, cingulate and temporal cortex with last MMSE, motor UPDRS (off medication), disease duration and dementia (script 46).
B, C. The two striatal associations closest to nominal significance: microglial UPR score vs MMSE and astrocytic Reactive score vs UPDRS (putamen).
D. Cognitive status in the two other cohorts that record it: UPR scores of PD donors with and without dementia (Wang et al. 2024, substantia nigra)
   and of PD and Lewy body dementia donors (Kamath et al. 2022, substantia nigra); script 29.
Outputs figures/46_menon_clinical/F47_clinical_meaning.{pdf,png}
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
from common import RESULTS, FIGURES  # noqa: E402
from style import apply_style, save_figure, GROUP_COLORS, INK, MUTED, CMAP_DIV  # noqa: E402

FIG = FIGURES / "46_menon_clinical"
REG = ["PUT", "SN", "CING", "MTG"]
REGN = {"PUT": "Putamen", "SN": "Subst. nigra", "CING": "Cingulate", "MTG": "Temporal"}
VARS = [("mmse", "Last MMSE"), ("updrs_off", "UPDRS (off)"), ("dx_years", "Duration"), ("dementia", "Dementia")]
COLS = [(ct, sc) for sc in ["score_upr", "score_reactive"] for ct in ["Astrocytes", "Microglia"]]
SCN = {"score_upr": "UPR", "score_reactive": "Reactive"}


def panel_letter(ax, s):
    ax.text(-0.14, 1.08, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def heat(ax, R):
    rows = [(v, r) for v, _ in VARS for r in REG]
    M = np.full((len(rows), len(COLS)), np.nan); P = np.full_like(M, np.nan)
    for i, (v, r) in enumerate(rows):
        for j, (ct, sc) in enumerate(COLS):
            q = R[(R.variable == v) & (R.region == r) & (R.celltype == ct) & (R.score == sc)]
            if len(q):
                M[i, j] = q.rho.iloc[0]; P[i, j] = q.p.iloc[0]
    im = ax.imshow(M, cmap=CMAP_DIV, vmin=-0.5, vmax=0.5, aspect="auto")
    for i in range(len(rows)):
        for j in range(len(COLS)):
            if P[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=8, color=INK)
    ax.set_xticks(range(len(COLS)))
    ax.set_xticklabels([f"{ct[:5]}. {SCN[sc]}" for ct, sc in COLS], rotation=45, ha="right", fontsize=6.5)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([REGN[r] for _, r in rows], fontsize=6.5)
    for k, (_, lab) in enumerate(VARS):
        ax.text(-0.5, k * 4 + 1.5, lab, transform=ax.get_yaxis_transform(), rotation=90, ha="center", va="center", fontsize=7)
        if k:
            ax.axhline(k * 4 - 0.5, color="white", lw=2)
    ax.axvline(1.5, color="white", lw=2)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = plt.colorbar(im, ax=ax, orientation="horizontal", fraction=0.04, pad=0.12, aspect=18); cb.set_label("Spearman ρ (* nominal p < 0.05)", fontsize=6.5); cb.ax.tick_params(labelsize=6.5)
    ax.set_title("Menon et al., PD donors", fontsize=7.5, loc="left")


def scatter(ax, u, meta, var, score, ct, xl, yl):
    d = u[(u.region == "PUT") & (u.given_celltype == ct)].merge(meta[["donor", var]], on="donor").dropna(subset=[var, score])
    ax.scatter(d[var], d[score], s=9, color=GROUP_COLORS["UPR"] if score == "score_upr" else GROUP_COLORS["Reactive"], edgecolors=INK, linewidths=0.3)
    r, p = stats.spearmanr(d[var], d[score])
    b = np.polyfit(d[var], d[score], 1); xs = np.linspace(d[var].min(), d[var].max(), 20)
    ax.plot(xs, np.polyval(b, xs), color=INK, lw=0.8)
    ax.set_xlabel(xl, fontsize=7); ax.set_ylabel(yl, fontsize=7)
    ax.set_ylim(top=d[score].max() + 0.3 * (d[score].max() - d[score].min()))
    ax.text(0.97, 0.99, f"ρ = {r:.2f}, p = {p:.2f}, n = {len(d)}", transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)


def dementia_panel(ax):
    C = RESULTS / "29_copathology"
    w = pd.read_csv(C / "wang2024_unit_scores.csv"); k = pd.read_csv(C / "kamath2022_unit_scores.csv")
    sets = [("Wang\nPD", w[(w.group == "PD (no dementia)")], "Wang\nPDD", w[w.group == "PD dementia"]),
            ("Kamath\nPD", k[k.group == "PD"], "Kamath\nLBD", k[k.group == "LBD (dementia)"])]
    pos, lab = [], []
    x = 0
    rng = np.random.default_rng(3)
    for ct, col in [("Astrocytes", "#A8D8C3"), ("Microglia", "#9AA7E8")]:
        for a_lab, a, b_lab, b in sets:
            for dd, lbl, fill in [(a, a_lab, "white"), (b, b_lab, col)]:
                v = dd[dd.given_celltype == ct].score_upr.values
                ax.scatter(x + rng.uniform(-0.15, 0.15, len(v)), v, s=8, facecolor=fill, edgecolors=INK, linewidths=0.4)
                ax.hlines(np.median(v), x - 0.25, x + 0.25, color=INK, lw=1)
                pos.append(x); lab.append(lbl); x += 1
            p = stats.mannwhitneyu(a[a.given_celltype == ct].score_upr, b[b.given_celltype == ct].score_upr).pvalue
            ax.text(x - 1.5, ax.get_ylim()[1] if False else 0.36, f"p = {p:.2f}", ha="center", fontsize=6)
            x += 0.6
    ax.set_xticks(pos); ax.set_xticklabels(lab, fontsize=6)
    ax.set_ylabel("UPR score (donor mean)", fontsize=7)
    ax.text(0.25, -0.30, "Astrocytes", transform=ax.transAxes, ha="center", fontsize=7)
    ax.text(0.75, -0.30, "Microglia", transform=ax.transAxes, ha="center", fontsize=7)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)


def main():
    apply_style()
    R = pd.read_csv(RESULTS / "46_menon_clinical" / "clinical_tests.csv")
    u = pd.read_csv(RESULTS / "30_menon2026" / "unit_scores.csv"); u = u[u.pd == 1]
    m = pd.read_csv(RESULTS / "30_menon2026" / "donor_metadata.csv").rename(columns={"BannerID": "donor"})
    meta = pd.DataFrame({"donor": m.donor, "mmse": pd.to_numeric(m.last_mmse_test_score, errors="coerce"),
                         "updrs_off": pd.to_numeric(m.motor_updrs_score_off, errors="coerce")})
    fig = plt.figure(figsize=(7.4, 5.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.2, 1, 1], hspace=0.6, wspace=0.6)
    ax = fig.add_subplot(gs[:, 0]); heat(ax, R); panel_letter(ax, "A")
    ax = fig.add_subplot(gs[0, 1]); scatter(ax, u, meta, "mmse", "score_upr", "Microglia", "Last MMSE", "Microglial UPR score"); panel_letter(ax, "B")
    ax.set_title("Putamen", fontsize=7.5, loc="left")
    ax = fig.add_subplot(gs[0, 2]); scatter(ax, u, meta, "updrs_off", "score_reactive", "Astrocytes", "Motor UPDRS (off)", "Astrocytic Reactive score"); panel_letter(ax, "C")
    ax.set_title("Putamen", fontsize=7.5, loc="left")
    ax = fig.add_subplot(gs[1, 1:]); dementia_panel(ax); panel_letter(ax, "D")
    ax.set_title("Substantia nigra, cognitive status", fontsize=7.5, loc="left")
    save_figure(fig, FIG / "F47_clinical_meaning")


if __name__ == "__main__":
    main()
