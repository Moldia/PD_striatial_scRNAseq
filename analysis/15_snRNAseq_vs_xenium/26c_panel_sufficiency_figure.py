"""Reviewer 1, comment 6: figure F32 (Xenium panel sufficiency) from the outputs of 26a (snRNA-seq) and 26b (Xenium).

 a macro F1 of subpopulation classifiers per population, all genes vs panel vs 20 expression-matched random gene sets,
   nuclei or donors held out; b per-subpopulation F1 (nuclei held out); c recovery of per-sample subpopulation fractions
   in held-out donors (Spearman), panel vs all genes; d program-module scores from panel genes only (AUROC for the
   target subpopulation; sample-level correlation with the full module); e fraction of the top-50 markers of each
   subpopulation on the panel; f Xenium label transfer (integration + kNN), confusion with the independent Xenium
   annotation; g per-sample fractions after transfer vs the Xenium annotation and vs snRNA-seq in the same donor x region.
Outputs figures/26_panel_sufficiency/F32_panel_sufficiency.{pdf,png}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, GROUP_COLORS, CMAP_SEQ, INK, MUTED, heatmap

IN = RESULTS / "26_panel_sufficiency"; FIG = FIGURES / "26_panel_sufficiency"; FIG.mkdir(parents=True, exist_ok=True)
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
POPS = ["Astrocytes", "Microglia"]
ORDER = {"Astrocytes": ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"], "Microglia": ["MH", "MH_HSP", "DAM", "M1"]}
C_ALL, C_PAN, C_RND = "#4d4d4d", "#2166ac", "#bdbdbd"


def main():
    C = pd.read_csv(IN / "snrna_classifier_cv.csv")
    F = pd.read_csv(IN / "snrna_frequency_recovery.csv")
    M = pd.read_csv(IN / "snrna_module_scores_panel.csv")
    K = pd.read_csv(IN / "snrna_marker_coverage.csv")
    XC = pd.read_csv(IN / "xenium_transfer_confusion.csv")
    XF = pd.read_csv(IN / "xenium_transfer_frequency.csv")
    XM = pd.read_csv(IN / "xenium_transfer_metrics.csv")

    fig = plt.figure(figsize=(17, 15))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.1], hspace=0.75, wspace=0.75)

    # a macro F1
    ax = fig.add_subplot(gs[0, 0])
    x0 = 0
    ticks, labs = [], []
    for pop in POPS:
        for sch, nm in [("cells", "nuclei\nheld out"), ("donors", "donors\nheld out")]:
            d = C[(C.population == pop) & (C.scheme == sch)]
            r = d[d.kind == "random"].macro_f1
            ax.boxplot(r, positions=[x0], widths=0.5, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor=C_RND, lw=0.6), medianprops=dict(color=INK), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
            ax.scatter([x0 - 0.05], d[d.kind == "all genes"].macro_f1, color=C_ALL, s=30, zorder=3, marker="D")
            ax.scatter([x0 + 0.05], d[d.kind == "Xenium panel"].macro_f1, color=C_PAN, s=36, zorder=3)
            ticks.append(x0); labs.append(f"{pop[:5]}.\n{nm}")
            x0 += 1
        x0 += 0.5
    ax.set_xticks(ticks, labs, fontsize=6.5); ax.set_ylabel("macro F1 (snRNA-seq, 5-fold CV)"); ax.set_ylim(0, 1)
    ax.scatter([], [], color=C_ALL, marker="D", label="all genes"); ax.scatter([], [], color=C_PAN, label="Xenium panel")
    ax.fill_between([], [], color=C_RND, label="random gene sets (20)"); ax.legend(fontsize=6.5, loc="lower left", frameon=False)
    ax.set_title("a  Subpopulation classifiers in snRNA-seq", fontsize=8.5, loc="left")

    # b per-subpopulation F1 (nuclei held out)
    for k, pop in enumerate(POPS):
        ax = fig.add_subplot(gs[0, 1 + k])
        d = C[(C.population == pop) & (C.scheme == "cells")]
        cl = ORDER[pop]
        for i, c in enumerate(cl):
            r = d[d.kind == "random"][f"f1_{c}"]
            ax.plot([i, i], [r.min(), r.max()], color=C_RND, lw=5, solid_capstyle="butt")
            ax.scatter(i - 0.12, d[d.kind == "all genes"][f"f1_{c}"], color=C_ALL, marker="D", s=24, zorder=3)
            ax.scatter(i + 0.12, d[d.kind == "Xenium panel"][f"f1_{c}"], color=C_PAN, s=28, zorder=3)
        ax.set_xticks(range(len(cl)), cl, rotation=30, ha="right"); ax.set_ylim(0, 1); ax.set_ylabel("F1 (nuclei held out)")
        ax.set_title(("b  " if k == 0 else "") + f"Per subpopulation, {pop.lower()}\n(grey bar: range of 20 random gene sets)", fontsize=8.5, loc="left")

    # c frequency recovery
    ax = fig.add_subplot(gs[0, 3])
    rows = [(p, c) for p in POPS for c in ORDER[p]]
    y = np.arange(len(rows))
    for off, gsn, col in [(-0.18, "all genes", C_ALL), (0.18, "Xenium panel", C_PAN)]:
        v = [F[(F.population == p) & (F.subpopulation == c) & (F.gene_set == gsn)].spearman.squeeze() for p, c in rows]
        ax.barh(y + off, v, height=0.34, color=col, label=gsn)
    ax.set_yticks(y, [c for _, c in rows], fontsize=7); ax.invert_yaxis(); ax.axvline(0, color=MUTED, lw=0.6)
    ax.set_xlim(-0.2, 1); ax.set_xlabel("Spearman ρ, predicted vs annotated fraction")
    ax.legend(fontsize=6.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    ax.set_title("c  Per-sample fractions in held-out donors", fontsize=8.5, loc="left")

    # d modules
    ax = fig.add_subplot(gs[1, 0])
    y = np.arange(len(M))
    ax.barh(y - 0.18, M.auroc_full, height=0.34, color=C_ALL, label="all module genes")
    ax.barh(y + 0.18, M.auroc_panel, height=0.34, color=C_PAN, label="panel genes only")
    ax.set_yticks(y, [f"{r.population[:5]}. {r.module} → {r.target}\n{r.n_in_panel}/{r.n_genes} genes on panel; sample ρ = {r.rho_samples:.2f}" for r in M.itertuples()], fontsize=6.5); ax.invert_yaxis()
    ax.set_xlim(0.5, 1.0); ax.axvline(0.5, color=MUTED, lw=0.6); ax.set_xlabel("AUROC for the target subpopulation")
    ax.legend(fontsize=6.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)
    ax.set_title("d  Program-module scores from panel genes", fontsize=8.5, loc="left")

    # e marker coverage
    ax = fig.add_subplot(gs[1, 1])
    Kp = K.set_index(["population", "subpopulation"])
    v = [Kp.loc[r].frac_in_panel if r in Kp.index else np.nan for r in rows]
    ax.barh(np.arange(len(rows)), v, color=C_PAN, height=0.6)
    ax.axvline(K.expected_frac.iloc[0], color=INK, ls="--", lw=0.8)
    ax.text(K.expected_frac.iloc[0] + 0.01, len(rows) - 0.4, "expected by chance", fontsize=6.5)
    ax.set_yticks(np.arange(len(rows)), [c for _, c in rows], fontsize=7); ax.invert_yaxis()
    ax.set_xlabel("fraction of top-50 markers on the panel")
    ax.set_title("e  Subpopulation markers on the panel", fontsize=8.5, loc="left")

    # f confusion (integration + kNN)
    for k, pop in enumerate(POPS):
        ax = fig.add_subplot(gs[1, 2 + k])
        d = XC[(XC.population == pop) & (XC.method == "integration_knn")].set_index("xenium_annotation")
        cl = [c for c in ORDER[pop] if c in d.index]
        mtx = d.loc[cl, cl].astype(float).values
        im = heatmap(ax, mtx, cmap=CMAP_SEQ, vmin=0, vmax=1, aspect="equal")
        for i in range(len(cl)):
            for j in range(len(cl)):
                ax.text(j, i, f"{mtx[i, j]:.2f}", ha="center", va="center", fontsize=6, color="white" if mtx[i, j] > 0.5 else INK)
        ax.set_xticks(range(len(cl)), cl, rotation=30, ha="right"); ax.set_yticks(range(len(cl)), cl)
        ax.set_xlabel("transferred from snRNA-seq"); ax.set_ylabel("Xenium annotation")
        m = XM[(XM.population == pop) & (XM.method == "integration_knn")].iloc[0]
        ax.set_title(("f  " if k == 0 else "") + f"Xenium {pop.lower()}: integration + kNN transfer\nbalanced accuracy {m.balanced_acc:.2f} (chance {m.chance:.2f})", fontsize=8.5, loc="left")
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="fraction of Xenium-annotated cells")

    # g per-sample fractions after transfer
    ax = fig.add_subplot(gs[2, :])
    y = np.arange(len(rows)); w = 0.2
    for off, (meth, col, nm) in zip([-1.5 * w, -0.5 * w, 0.5 * w],
                                    [("classifier", "#92c5de", "classifier transfer"), ("integration_knn", C_PAN, "integration + kNN transfer"), (None, C_ALL, "Xenium annotation")]):
        if meth:
            v = [XF[(XF.population == p) & (XF.subpopulation == c) & (XF.method == meth)].rho_vs_snrna.squeeze() for p, c in rows]
        else:
            v = [XF[(XF.population == p) & (XF.subpopulation == c) & (XF.method == "integration_knn")].rho_xenium_annotation_vs_snrna.squeeze() for p, c in rows]
        ax.bar(y + off, v, width=w, color=col, label=f"{nm} vs snRNA-seq (same donor × region)")
    v = [XF[(XF.population == p) & (XF.subpopulation == c) & (XF.method == "integration_knn")].rho_vs_xenium_annotation.squeeze() for p, c in rows]
    ax.bar(y + 1.5 * w, v, width=w, color="none", edgecolor=C_PAN, hatch="////", lw=0.8, label="integration + kNN vs Xenium annotation (same cells)")
    ax.set_xticks(y, [f"{c}\n({p[:5]}.)" for p, c in rows]); ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_ylabel("Spearman ρ across samples"); ax.set_ylim(-0.4, 1)
    ax.legend(fontsize=7, frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.16))
    ax.set_title("g  Per-sample subpopulation fractions in Xenium after transfer from snRNA-seq (n = 40 Xenium samples; 39–40 matched to snRNA-seq)", fontsize=8.5, loc="left")
    save_figure(fig, FIG / "F32_panel_sufficiency")
    print("done", flush=True)


if __name__ == "__main__":
    main()
