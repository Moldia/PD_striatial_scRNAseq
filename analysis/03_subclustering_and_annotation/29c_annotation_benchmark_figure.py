"""Reviewer 1, comment 11: figure F35 (annotation quality and benchmark of astrocyte and microglia subpopulations).

 a silhouette of the major cell classes (29d) and per nucleus by subpopulation, in the stored embedding of the original
   analysis, with n nuclei (29a);
 b stability across subsampling: best Jaccard index of each annotated subpopulation with the Leiden clusters of 20 random
   80% subsamples (mean ± s.d.; Hennig thresholds 0.6 and 0.75) and adjusted Rand index (29a);
 c reproducibility across donors: F1 of a classifier trained on other donors (all genes, donors held out; step 26a) and
   fraction of donors carrying the subpopulation (>= 10 nuclei) in PD and control donors (29a);
 d label transfer from the Martirosyan et al. PD substantia nigra atlas to our nuclei (fraction of each subpopulation
   assigned to each reference subtype; reference subtypes annotated with their top markers) (29b);
 e our subpopulation signatures scored in the reference subtypes (z across reference subtypes) (29b).
Outputs figures/29_annotation_benchmark/F35_annotation_benchmark.{pdf,png}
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
from style import apply_style, save_figure, CONDITION_COLORS, SUBTYPE_COLORS, CMAP_SEQ, CMAP_DIV, INK, MUTED, heatmap

IN = RESULTS / "29_annotation_benchmark"; FIG = FIGURES / "29_annotation_benchmark"; FIG.mkdir(parents=True, exist_ok=True)
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
ORDER = {"Astrocytes": ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"], "Microglia": ["MH", "MH_HSP", "DAM", "M1"]}
POPS = ["Astrocytes", "Microglia"]


def col(c):
    return SUBTYPE_COLORS.get(c, SUBTYPE_COLORS.get(c.replace("_", "-"), "#999999"))


def ref_label(M, pop, lab, n=3):
    mk = M.get(lab, [])
    return f"{lab.replace('astrocytes', 'astro').replace('microglia', 'micro')} ({', '.join(mk[:n])})"


def main():
    sil = pd.read_csv(IN / "silhouette_per_nucleus.csv.gz")
    st = pd.read_csv(IN / "stability_bootstrap.csv")
    pres = pd.read_csv(IN / "donor_presence.csv")
    cv = pd.read_csv(RESULTS / "26_panel_sufficiency" / "snrna_classifier_cv.csv")
    tr = pd.read_csv(IN / "ref_label_transfer.csv")
    sg = pd.read_csv(IN / "ref_signature_correspondence.csv")
    mk = {pop: pd.read_csv(IN / f"ref_markers_Martirosyan_{pop}.csv").to_dict("list") for pop in POPS}
    mk = {pop: {k: [g for g in v if isinstance(g, str)] for k, v in d.items()} for pop, d in mk.items()}

    fig = plt.figure(figsize=(17, 15))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.2], hspace=0.75, wspace=0.55)
    row0 = gs[0, :].subgridspec(1, 5, width_ratios=[0.8, 1.1, 0.8, 1.0, 0.75], wspace=0.55)
    cls = pd.read_csv(IN / "silhouette_major_classes.csv", index_col=0).sort_values("mean")
    ax = fig.add_subplot(row0[0, 0])
    ax.barh(range(len(cls)), cls["mean"], color="#bdbdbd", edgecolor=INK, lw=0.4)
    for i, (k_, r) in enumerate(cls.iterrows()):
        ax.text(r["mean"] + 0.01, i, f"{r['mean']:.2f}", va="center", fontsize=6)
    ax.set_yticks(range(len(cls)), [{"PM": "Perivascular macrophages", "EpCs": "Ependymal cells"}.get(c, c) for c in cls.index], fontsize=6.5)
    ax.set_xlabel("mean silhouette"); ax.set_xlim(0, 0.7)
    ax.set_title("a  Major cell classes (reference)", fontsize=8.5, loc="left")
    for k, pop in enumerate(POPS):
        cl = ORDER[pop]
        # a silhouette
        ax = fig.add_subplot(row0[0, 1 + k])
        data = [sil[(sil.population == pop) & (sil.subpopulation == c)].silhouette.values for c in cl]
        vp = ax.violinplot(data, showextrema=False, widths=0.8)
        for b, c in zip(vp["bodies"], cl):
            b.set_facecolor(col(c)); b.set_edgecolor(INK); b.set_linewidth(0.4); b.set_alpha(0.9)
        ax.boxplot(data, widths=0.15, showfliers=False, medianprops=dict(color=INK), boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
        ax.axhline(0, color=MUTED, ls="--", lw=0.6)
        n = pres[pres.population == pop].set_index("subpopulation").n_nuclei
        ax.set_xticks(range(1, len(cl) + 1), [f"{c}\n(n={int(n[c]):,})" for c in cl], fontsize=6, rotation=35, ha="right")
        ax.set_ylabel("silhouette"); ax.set_ylim(-0.6, 0.8)
        means = sil[sil.population == pop].groupby("subpopulation").silhouette.mean()
        ax.set_title(f"{pop}: separation (mean {sil[sil.population == pop].silhouette.mean():.3f})", fontsize=8.5, loc="left")
        # b stability
        ax = fig.add_subplot(row0[0, 3 + k])
        s = st[st.population == pop]
        m = [s[f"jaccard_{c}"].mean() for c in cl]; sd = [s[f"jaccard_{c}"].std() for c in cl]
        ax.bar(range(len(cl)), m, yerr=sd, color=[col(c) for c in cl], edgecolor=INK, lw=0.4, capsize=2)
        for y, lab in [(0.75, "stable"), (0.6, "pattern")]:
            ax.axhline(y, color=MUTED, ls="--", lw=0.6); ax.text(len(cl) - 0.5, y + 0.01, lab, fontsize=6, ha="right", color=MUTED)
        ax.set_xticks(range(len(cl)), cl, fontsize=7); ax.set_ylim(0, 1); ax.set_ylabel("best Jaccard with new clusters")
        ax.set_title(("b  " if k == 0 else "") + f"{pop}: stability, 20 × 80% subsamples\nARI with annotation {s.ari.mean():.2f} ± {s.ari.std():.2f} (Leiden res. {s.resolution.iloc[0]})", fontsize=8.5, loc="left")
        # c donors
        ax = fig.add_subplot(gs[1, k])
        f1 = cv[(cv.population == pop) & (cv.kind == "all genes") & (cv.scheme == "donors")]
        p = pres[pres.population == pop].set_index("subpopulation")
        x = np.arange(len(cl))
        ax.bar(x - 0.27, [f1[f"f1_{c}"].iloc[0] if f"f1_{c}" in f1 else np.nan for c in cl], 0.27, color="#4d4d4d", label="F1 in held-out donors")
        ax.bar(x, p.loc[cl, "frac_PD"], 0.27, color=CONDITION_COLORS["PD"], label="PD donors with ≥ 10 nuclei")
        ax.bar(x + 0.27, p.loc[cl, "frac_Control"], 0.27, color=CONDITION_COLORS["Control"], label="control donors with ≥ 10 nuclei")
        ax.set_xticks(x, cl, fontsize=7); ax.set_ylim(0, 1.05); ax.set_ylabel("F1 / fraction of donors")
        if k == 0:
            ax.legend(fontsize=6.5, frameon=False, loc="upper center", bbox_to_anchor=(1.1, -0.12), ncol=3)
        ax.set_title(("c  " if k == 0 else "") + f"{pop}: reproducibility across donors", fontsize=8.5, loc="left")
        # d label transfer (Martirosyan)
        ax = fig.add_subplot(gs[1, 2 + k])
        t = tr[(tr.population == pop) & (tr.reference == "Martirosyan")].pivot(index="subpopulation", columns="ref_label", values="fraction").reindex(index=cl).fillna(0)
        im = heatmap(ax, t.values, cmap=CMAP_SEQ, vmin=0, vmax=1)
        for i in range(t.shape[0]):
            for j in range(t.shape[1]):
                ax.text(j, i, f"{t.values[i, j]:.2f}", ha="center", va="center", fontsize=6, color="white" if t.values[i, j] > 0.5 else INK)
        ax.set_yticks(range(len(cl)), cl); ax.set_xticks(range(t.shape[1]), [ref_label(mk[pop], pop, c) for c in t.columns], rotation=40, ha="right", fontsize=6)
        ax.set_title(("d  " if k == 0 else "") + f"{pop}: label transfer from the PD nigra atlas\n(Martirosyan et al.; fraction of nuclei)", fontsize=8.5, loc="left")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        # e our signatures in the reference
        ax = fig.add_subplot(gs[2, 2 * k:2 * k + 2])
        z = sg[(sg.population == pop) & (sg.reference == "Martirosyan") & (sg.direction == "our_signature_in_reference")]
        Z = z.pivot(index="signature", columns="group", values="z").reindex(index=[c for c in cl if c in set(z.signature)])
        im = heatmap(ax, Z.values, cmap=CMAP_DIV, vmin=-2, vmax=2)
        ax.set_yticks(range(Z.shape[0]), [f"{c} signature" for c in Z.index]); ax.set_xticks(range(Z.shape[1]), [ref_label(mk[pop], pop, c) for c in Z.columns], rotation=35, ha="right", fontsize=6.5)
        fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="z (mean score across reference subtypes)")
        ax.set_title(("e  " if k == 0 else "") + f"{pop}: our subpopulation signatures (top 50 markers) in the reference subtypes", fontsize=8.5, loc="left")
    save_figure(fig, FIG / "F35_annotation_benchmark")
    print("done", flush=True)


if __name__ == "__main__":
    main()
