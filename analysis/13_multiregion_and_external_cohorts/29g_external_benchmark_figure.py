"""Reviewer 1, comment 11: figure F37 (our states in independent datasets without published subtypes; 29e, 29f).

 f fraction of the nuclei of each independently derived cluster (Leiden) assigned to each of our states, in the
   Menon et al. 2026 putamen (astrocytes, microglia), Xu et al. 2023 putamen and Smajić et al. 2022 midbrain;
 g per-donor fraction of nuclei assigned to AR1, AR2, MH-HSP and M1 (and DAM) in PD and control donors of the Menon
   putamen cohort, with the fraction of PD donors above the 90th percentile of controls (binomial test vs 10%).
Outputs figures/29_annotation_benchmark/F37_external_benchmark.{pdf,png}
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
from style import apply_style, save_figure, CONDITION_COLORS, CMAP_SEQ, INK, MUTED, heatmap

IN = RESULTS / "29_annotation_benchmark" / "external"; FIG = FIGURES / "29_annotation_benchmark"
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
ORDER = {"Astrocytes": ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"], "Microglia": ["MH", "MH_HSP", "DAM", "M1"]}
DS = [("menon2026_putamen", "Menon et al. 2026, putamen"), ("xu2023_putamen", "Xu et al. 2023, putamen"), ("smajic2022_midbrain", "Smajić et al. 2022, midbrain")]


def main():
    fig = plt.figure(figsize=(18, 13))
    gs = fig.add_gridspec(2, 6, height_ratios=[1.25, 1], hspace=0.55, wspace=0.7)
    k = 0
    for ds, lab in DS:
        T = pd.read_csv(IN / f"{ds}_transfer.csv")
        C = pd.read_csv(IN / f"{ds}_clusters.csv")
        for pop in ["Astrocytes", "Microglia"]:
            ax = fig.add_subplot(gs[0, k]); k += 1
            t = T[T.population == pop].pivot(index="ext_cluster", columns="our_state", values="fraction").reindex(columns=ORDER[pop]).fillna(0)
            t = t.loc[t.idxmax(axis=1).map({c: i for i, c in enumerate(ORDER[pop])}).sort_values(kind="stable").index]
            n = C[C.population == pop].set_index("ext_cluster").n
            heatmap(ax, t.values, cmap=CMAP_SEQ, vmin=0, vmax=1)
            for i in range(t.shape[0]):
                for j in range(t.shape[1]):
                    v = t.values[i, j]
                    if v >= 0.3:
                        ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.5, color="white" if v > 0.6 else INK)
            ax.set_yticks(range(t.shape[0]), [f"{c} (n={int(n[c]):,})" for c in t.index], fontsize=5.5)
            ax.set_xticks(range(t.shape[1]), ORDER[pop], rotation=45, ha="right", fontsize=6.5)
            ax.set_title(("f  " if k == 1 else "") + f"{lab}\n{pop.lower()}: own clusters → our states", fontsize=7.5, loc="left")
    U = pd.read_csv(IN / "upper_tail.csv")
    rng = np.random.default_rng(0)
    for j, (pop, s) in enumerate([("Astrocytes", "AR1"), ("Astrocytes", "AR2"), ("Microglia", "MH_HSP"), ("Microglia", "M1"), ("Microglia", "DAM")]):
        ax = fig.add_subplot(gs[1, j])
        f = pd.read_csv(IN / f"menon2026_putamen_{pop}_donor_fractions.csv", index_col=0)
        for i, cond in enumerate(["Control", "PD"]):
            y = f.loc[f.condition == cond, s]
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(y)), y, s=10, color=CONDITION_COLORS[cond], edgecolor="white", lw=0.3, zorder=3)
            ax.hlines(y.median(), i - 0.3, i + 0.3, color=INK, lw=1.2, zorder=4)
        u = U[(U.dataset == "menon2026_putamen") & (U.state == s)].iloc[0]
        ax.axhline(u.control_q90, color=MUTED, ls="--", lw=0.6)
        ax.set_xticks([0, 1], [f"Control\n(n={int(u.n_Control)})", f"PD\n(n={int(u.n_PD)})"]); ax.set_xlim(-0.6, 1.6)
        ax.set_ylabel("fraction of nuclei (per donor)" if j == 0 else "")
        ax.set_title(("g  " if j == 0 else "") + f"{s} (Menon putamen)\nPD > control q90: {u.frac_PD_above_q90:.0%} (p = {u.p_binom:.1g})", fontsize=7.5, loc="left")
    save_figure(fig, FIG / "F37_external_benchmark")
    print("done", flush=True)


if __name__ == "__main__":
    main()
