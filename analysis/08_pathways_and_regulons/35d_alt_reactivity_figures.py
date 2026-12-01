"""Fig D: PD effect (donor-level d) of alternative reactivity and stress gene sets in each cohort; Fig E: does a gene set's strength as a marker of Reactive (or UPR) donors
in our cohort predict its PD effect in the eight external datasets?
Outputs figures/34_integrated/Fig_D_alt_reactivity_heatmap.pdf|png, Fig_E_marker_strength_vs_external_PD.pdf|png"""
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
from style import apply_style, save_figure, INK, MUTED, GRID, CMAP_DIV
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})
E_ = pd.read_csv(RESULTS / "35_alt_reactivity" / "geneset_effects.csv"); P = pd.read_csv(RESULTS / "35_alt_reactivity" / "geneset_pooled.csv")
COLS = ["This study", "Xu", "Menon", "Fullard", "Smajić", "Kamath", "Wang", "Martirosyan", "Zhu"]
FAM = {"hotspot": "#7a7a7a", "donor_group": "#c0392b", "state": "#9c4a8f", "hallmark": "#2f6f9e", "curated": "#e08a1e"}
SEL = {"Astrocytes": ["Hotspot m22", "Hotspot m3", "AR2 markers", "Reactive-donor DEGs (up)", "Curated: pan-reactive astrocyte", "Curated: A1-like (neurotoxic) astrocyte",
                      "Curated: complement and antigen presentation (astro)", "Hallmark: TNF-alpha Signaling via NF-kB", "Hallmark: Inflammatory Response", "Hallmark: IL-6/JAK/STAT3 Signaling",
                      "Hallmark: Interferon Gamma Response", "Hallmark: Interferon Alpha Response", "Hallmark: Complement", "Hotspot m30", "Hotspot m14", "Hotspot m12", "Hotspot m4",
                      "Hallmark: Reactive Oxygen Species Pathway", "Hallmark: Hypoxia", "Hallmark: Unfolded Protein Response", "Hotspot m1", "UPR-donor DEGs (up)"],
       "Microglia": ["Hotspot m5", "Hotspot m8", "Hotspot m15", "M1 markers", "Reactive-donor DEGs (up)", "Curated: pro-inflammatory microglia", "Curated: disease-associated microglia (DAM)",
                     "Curated: interferon-response microglia", "Curated: antigen presentation (microglia)", "Hallmark: TNF-alpha Signaling via NF-kB", "Hallmark: Inflammatory Response",
                     "Hallmark: IL-6/JAK/STAT3 Signaling", "Hallmark: Interferon Gamma Response", "Hallmark: Interferon Alpha Response", "Hallmark: Complement",
                     "Hallmark: Reactive Oxygen Species Pathway", "Hallmark: Hypoxia", "Hallmark: Unfolded Protein Response", "Hotspot m9", "UPR-donor DEGs (up)"]}
SEP = {"Astrocytes": [7, 13, 17], "Microglia": [4, 9, 15]}      # group boundaries (rows) for white separators
def lab(s): return s.replace("Hallmark: ", "").replace("Curated: ", "").replace(" (up)", "").replace("Hotspot ", "Hotspot ")
fig, axs = plt.subplots(1, 2, figsize=(9.6, 6.4), gridspec_kw=dict(wspace=0.62, left=0.2, right=0.93, top=0.9, bottom=0.12))
for ax, ct in zip(axs, ["Astrocytes", "Microglia"]):
    sets = SEL[ct]; M = np.full((len(sets), len(COLS) + 1), np.nan); S = [[""] * (len(COLS) + 1) for _ in sets]
    for i, g in enumerate(sets):
        for j, c in enumerate(COLS):
            r = E_[(E_.celltype == ct) & (E_.geneset == g) & (E_.name == c)]
            if len(r): M[i, j] = r.d.iloc[0]; S[i][j] = "*" if r.p.iloc[0] < 0.05 else ""
        r = P[(P.celltype == ct) & (P.geneset == g)]
        if len(r): M[i, -1] = r.d_ext.iloc[0]; S[i][-1] = "*" if r.p_ext.iloc[0] < 0.05 else ""
    im = ax.imshow(M, cmap=CMAP_DIV, vmin=-1.2, vmax=1.2, aspect="auto")
    for i in range(len(sets)):
        for j in range(len(COLS) + 1):
            if not np.isnan(M[i, j]): ax.text(j, i, f"{M[i, j]:.1f}{S[i][j]}", ha="center", va="center", fontsize=5.6, color=INK)
    ax.set_xticks(range(len(COLS) + 1)); ax.set_xticklabels(COLS + ["External pool"], rotation=50, ha="right", fontsize=6)
    ax.axvline(0.5, color="white", lw=3); ax.axvline(len(COLS) - 0.5, color="white", lw=3)
    for y in SEP[ct]: ax.axhline(y - 0.5, color="white", lw=3)
    ax.set_yticks(range(len(sets))); ax.set_yticklabels([lab(s) for s in sets], fontsize=6.2)
    for tl, g in zip(ax.get_yticklabels(), sets):
        fam = P[(P.celltype == ct) & (P.geneset == g)].family.iloc[0]; tl.set_color(FAM[fam])
    ax.set_title(ct, loc="left", fontsize=8, fontweight="bold")
cb = fig.colorbar(im, ax=axs, fraction=0.018, pad=0.02); cb.set_label("PD − control (Cohen d)", fontsize=6.5); cb.ax.tick_params(labelsize=6)
h = [plt.Line2D([], [], marker="s", ls="", color=c, label=l) for l, c in [("Hotspot module", FAM["hotspot"]), ("Reactive/UPR-donor DEGs", FAM["donor_group"]), ("State markers", FAM["state"]), ("Hallmark", FAM["hallmark"]), ("Curated literature", FAM["curated"])]]
fig.legend(handles=h, loc="lower center", ncol=5, frameon=False, fontsize=6.5, bbox_to_anchor=(0.5, 0.0))
fig.suptitle("Alternative reactivity and stress gene sets: PD effect in each cohort (* Mann–Whitney p < 0.05; external pool: random effects, * p < 0.05)", fontsize=7.5, y=0.985)
save_figure(fig, FIGURES / "34_integrated" / "Fig_D_alt_reactivity_heatmap")

fig, axs = plt.subplots(2, 2, figsize=(7.6, 6.2), gridspec_kw=dict(wspace=0.3, hspace=0.42, left=0.09, right=0.98, top=0.93, bottom=0.08))
NOTE = {"Reactive-donor DEGs (up)", "M1 markers", "AR2 markers", "Hotspot m5", "Hotspot m22", "Hotspot m3", "UPR-donor DEGs (up)", "Hotspot m1", "Hotspot m9", "Hotspot m30",
        "Hallmark: Reactive Oxygen Species Pathway", "Curated: interferon-response microglia", "Hotspot m21", "Curated: pan-reactive astrocyte", "Hotspot m24", "Hotspot m4", "Hotspot m17", "Hotspot m6"}
for r_, (kind, xcol, xl) in enumerate([("Reactive", "ours_d_Reactive_vs_Other", "marks Reactive donors in our cohort (d, Reactive vs other units)"),
                                        ("UPR", "ours_d_UPR_vs_Other", "marks UPR donors in our cohort (d, UPR vs other units)")]):
    for c_, ct in enumerate(["Astrocytes", "Microglia"]):
        ax = axs[r_, c_]; g = P[P.celltype == ct].dropna(subset=[xcol])
        ax.axhline(0, color=GRID, lw=0.8); ax.axvline(0, color=GRID, lw=0.8)
        for fam, col in FAM.items():
            q = g[g.family == fam]; ax.scatter(q[xcol], q.d_ext, s=14, color=col, alpha=0.85, edgecolor="white", lw=0.3, label=fam)
        for _, q in g.iterrows():
            if q.geneset in NOTE: ax.annotate(lab(q.geneset).replace("Reactive Oxygen Species Pathway", "ROS"), (q[xcol], q.d_ext), fontsize=5, xytext=(2, 2), textcoords="offset points", color=INK)
        rho, p = stats.spearmanr(g[xcol], g.d_ext)
        ax.set_title(f"{ct}: Spearman ρ = {rho:.2f} (p = {p:.3f}), {len(g)} sets", fontsize=7, loc="left", color=("#9c4a8f" if kind == "Reactive" else "#2b8a67"), fontweight="bold")
        ax.set_xlabel(xl, fontsize=6); ax.set_ylabel("PD effect in external pool (d)", fontsize=6.5); ax.tick_params(labelsize=6)
axs[0, 0].legend(frameon=False, fontsize=5.5, loc="upper left", title="gene-set family", title_fontsize=5.5)
save_figure(fig, FIGURES / "34_integrated" / "Fig_E_marker_strength_vs_external_PD")
