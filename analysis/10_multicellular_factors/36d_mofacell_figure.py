"""Figure of the MOFAcell analysis (36b-c) for the R1.15 answer; assembled as the first panels of the merged Response
Figure on multicellular programs (25_assemble_response_figures.py).

a  variance explained (R2, %) per view and factor
b  factor scores vs donor programs: rank-biserial correlation (2 x AUC - 1) for PD vs control, UPR-high vs other and
   Reactive vs other samples, Spearman rho with the program scores and subpopulation fractions; asterisks q < 0.05
c  covariates: -log10 q per factor
d  Reactive (Factor 2) vs UPR (Factor 3) score of every sample, coloured by donor group
e, f  number of genes shared by the 100 genes most associated with the factor in each pair of views (UPR, Reactive)
g  gene-factor correlations in astrocytes vs microglia (UPR and Reactive factors), shared top genes labelled
h  Hallmark NES of the gene-factor correlations per view (sets with FDR < 0.05 in >= 2 views)
i  gene-level (top-gene overlap) against pathway-level (NES correlation) sharing for every pair of glial views
Output figures/36_mofacell/F39_mofacell.{pdf,png}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, heatmap, CMAP_DIV, CMAP_SEQ, GROUP_COLORS

IN = RESULTS / "36_mofacell"
FIG = FIGURES / "36_mofacell"
FIG.mkdir(parents=True, exist_ok=True)
VIEWS = ["Astrocytes", "Microglia", "OPCs", "Oligodendrocytes", "Vascular", "PM", "Fibroblasts"]
SHORT = {"Astrocytes": "Astro", "Microglia": "Micro", "OPCs": "OPC", "Oligodendrocytes": "Oligo", "Vascular": "Vasc",
         "PM": "PM", "Fibroblasts": "Fibro"}
PF = {"UPR": "Factor3", "Reactive": "Factor2"}
PCOL = {"UPR": GROUP_COLORS["UPR"], "Reactive": GROUP_COLORS["Reactive"]}
DESIGN = ["PD vs control", "UPR vs other samples", "Reactive vs other samples"]
PROG = ["Astro UPR score", "Micro UPR score", "AR1 fraction", "MH_HSP fraction", "Astro Reactive score",
        "Micro Reactive score", "AR2 fraction", "M1 fraction", "DAM fraction"]
COV = ["brain bank", "male vs female", "putamen vs caudate", "age", "PMI", "astrocyte nuclei"]


def title(ax, s):
    ax.set_title(s, loc="left", fontsize=8)


def main():
    R2 = pd.read_csv(IN / "variance_explained.csv", index_col=0).reindex(VIEWS)
    A = pd.read_csv(IN / "factor_associations.csv")
    F = pd.read_csv(IN / "factor_scores.csv", index_col=0)
    u = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    S = pd.read_csv(IN / "factor_sharing.csv")
    GC = pd.read_csv(IN / "factor_gene_correlations.csv.gz")
    G = pd.read_csv(IN / "factor_gsea.csv")
    GS = pd.read_csv(IN / "factor_gsea_sharing.csv")
    facs = [f"Factor{i}" for i in range(1, 11)]
    flab = [f"F{i}" for i in range(1, 11)]

    apply_style()
    fig = plt.figure(figsize=(21, 9.2))
    gs = GridSpec(2, 25, figure=fig, hspace=0.55, wspace=1.6, height_ratios=[1, 1.05])
    # a: variance explained
    ax = fig.add_subplot(gs[0, 0:5])
    im = heatmap(ax, R2[facs].values, cmap=CMAP_SEQ, vmin=0, vmax=35)
    for i in range(R2.shape[0]):
        for j in range(10):
            v = R2[facs].values[i, j]
            if v >= 5:
                ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6, color="w" if v > 20 else "k")
    ax.set_yticks(range(len(VIEWS)), [SHORT[v] for v in VIEWS], fontsize=7)
    ax.set_xticks(range(10), flab, fontsize=6.5, rotation=90)
    title(ax, "a  Variance explained (R², %)")
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.ax.tick_params(labelsize=6)
    # b: programs
    ax = fig.add_subplot(gs[0, 6:12])
    cols = DESIGN + PROG
    M = np.full((10, len(cols)), np.nan); Q = np.ones_like(M)
    for i, f in enumerate(facs):
        for j, c in enumerate(cols):
            r = A[(A.factor == f) & (A.test == c)].iloc[0]
            M[i, j] = 2 * r.stat - 1 if r.kind == "AUC" else r.stat
            Q[i, j] = r.q
    im = heatmap(ax, M, cmap=CMAP_DIV, vmin=-1, vmax=1)
    for i in range(10):
        for j in range(len(cols)):
            if Q[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=8)
    ax.axvline(2.5, color="k", lw=0.8)
    ax.set_yticks(range(10), flab, fontsize=6.5)
    ax.set_xticks(range(len(cols)), ["PD vs ctrl", "UPR-high vs other", "Reactive vs other"] +
                  [c.replace("_", "-") for c in PROG], rotation=60, ha="right", fontsize=6.5)
    title(ax, "b  Factors vs donor programs")
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.ax.tick_params(labelsize=6)
    cb.set_label("rank-biserial r / Spearman ρ", fontsize=6.5)
    # c: covariates
    ax = fig.add_subplot(gs[0, 13:16])
    C = np.array([[-np.log10(A[(A.factor == f) & (A.test == c)].q.iloc[0]) for c in COV] for f in facs])
    im = heatmap(ax, C, cmap=CMAP_SEQ, vmin=0, vmax=3)
    for i in range(10):
        for j in range(len(COV)):
            if C[i, j] > -np.log10(0.05):
                ax.text(j, i, "*", ha="center", va="center", fontsize=8, color="w" if C[i, j] > 2 else "k")
    ax.set_yticks(range(10), flab, fontsize=6.5)
    ax.set_xticks(range(len(COV)), ["brain bank", "sex", "region", "age", "PMI", "n astro"], rotation=60,
                  ha="right", fontsize=6.5)
    title(ax, "c  Covariates")
    cb = fig.colorbar(im, ax=ax, fraction=0.08, pad=0.04); cb.ax.tick_params(labelsize=6)
    cb.set_label("−log10 q", fontsize=6.5)
    # d: F2 vs F3
    ax = fig.add_subplot(gs[0, 18:24])
    d = F.join(u[["final_group"]], how="left")
    d["final_group"] = d.final_group.where(d.final_group.isin(["UPR", "Reactive", "Other"]), "Other")
    d.loc[d.Condition == "Control", "final_group"] = d.loc[d.Condition == "Control", "final_group"].where(
        d.loc[d.Condition == "Control", "final_group"] != "Other", "Control")
    order = [("Control", "#d9d9d9", "Control"), ("Other", GROUP_COLORS["Other"], "PD, Homeostatic"),
             ("Reactive", GROUP_COLORS["Reactive"], "Reactive"), ("UPR", GROUP_COLORS["UPR"], "UPR-high")]
    for k, c, lab in order:
        x = d[d.final_group == k]
        ax.scatter(x[PF["Reactive"]], x[PF["UPR"]], s=16, color=c, edgecolor="k", lw=0.3, label=f"{lab} ({len(x)})")
    ax.set_xlabel("Factor 2 (Reactive)"); ax.set_ylabel("Factor 3 (UPR)")
    ax.legend(frameon=False, fontsize=6.5, loc="upper right")
    title(ax, "d  Samples on the two program factors")
    # e, f: top-gene overlap matrices
    for k, prog in enumerate(["UPR", "Reactive"]):
        ax = fig.add_subplot(gs[1, k * 4:k * 4 + 4])
        s = S[S.factor == PF[prog]]
        M = np.full((len(VIEWS), len(VIEWS)), np.nan)
        for _, r in s.iterrows():
            i, j = VIEWS.index(r.view1), VIEWS.index(r.view2)
            M[max(i, j), min(i, j)] = r.top_shared
        im = heatmap(ax, M, cmap=CMAP_SEQ, vmin=0, vmax=60)
        for i in range(len(VIEWS)):
            for j in range(i):
                ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=6, color="w" if M[i, j] > 40 else "k")
        ax.set_xticks(range(len(VIEWS)), [SHORT[v] for v in VIEWS], rotation=60, ha="right", fontsize=6.5)
        ax.set_yticks(range(len(VIEWS)), [SHORT[v] for v in VIEWS], fontsize=6.5)
        ax.set_xlim(-0.5, len(VIEWS) - 1.5); ax.set_ylim(len(VIEWS) - 0.5, 0.5)
        exp = s.top_expected.median()
        title(ax, f"{'ef'[k]}  {prog} factor: shared top-100 genes\n(~{exp:.1f} expected)")
    # g: astro vs micro gene-factor correlations
    for k, prog in enumerate(["UPR", "Reactive"]):
        ax = fig.add_subplot(gs[1, 9 + k * 3:12 + k * 3])
        x = GC[GC.factor == PF[prog]].pivot_table(index="gene", columns="view", values="rho")[["Astrocytes", "Microglia"]].dropna()
        ax.scatter(x.Astrocytes, x.Microglia, s=2, color="#bdbdbd", rasterized=True)
        ta, tm = x.Astrocytes.nlargest(100).index, x.Microglia.nlargest(100).index
        sh = ta.intersection(tm)
        ax.scatter(x.loc[sh, "Astrocytes"], x.loc[sh, "Microglia"], s=8, color=PCOL[prog], edgecolor="k", lw=0.2)
        lab = x.loc[sh].sum(axis=1).nlargest(5).index
        for n, gname in enumerate(lab):
            ax.annotate(gname, (x.loc[gname, "Astrocytes"], x.loc[gname, "Microglia"]), xytext=(-0.45, 0.9 - 0.11 * n),
                        textcoords="data", fontsize=5.5, style="italic", arrowprops=dict(arrowstyle="-", lw=0.3, color="k"))
        ax.set_xlim(-0.55, 0.75); ax.set_ylim(-0.9, 1.0)
        if k == 1:
            ax.set_yticklabels([])
        ax.axhline(0, color="#e0e0e0", lw=0.5, zorder=0); ax.axvline(0, color="#e0e0e0", lw=0.5, zorder=0)
        ax.set_xlabel("Astrocytes, ρ"); ax.set_ylabel("Microglia, ρ" if k == 0 else "")
        rho = S[(S.factor == PF[prog]) & (S.view1 == "Astrocytes") & (S.view2 == "Microglia")].rho_gene_cor.iloc[0]
        title(ax, ("g  " if k == 0 else "") + f"{prog}: ρ = {rho:.2f}\n{len(sh)} shared top genes")
    # h: Hallmark NES per view
    ax = fig.add_subplot(gs[1, 17:20])
    gv = G[G.view.isin(["Astrocytes", "Microglia", "OPCs", "Vascular"])]
    sig = gv[gv.fdr < 0.05].groupby(["program", "term"]).size()
    keep = sig[sig >= 2].index.get_level_values("term").unique()
    t = gv[gv.term.isin(keep)].groupby("term").NES.mean().sort_values(ascending=False)
    terms = [(None, x) for x in t.index[:16]]
    vv = ["Astrocytes", "Microglia", "OPCs", "Vascular"]
    cols = [(p, v) for p in ["UPR", "Reactive"] for v in vv]
    M = np.array([[gv[(gv.program == p) & (gv.view == v) & (gv.term == t)].NES.iloc[0]
                   if len(gv[(gv.program == p) & (gv.view == v) & (gv.term == t)]) else np.nan for p, v in cols]
                  for _, t in terms])
    Q = np.array([[gv[(gv.program == p) & (gv.view == v) & (gv.term == t)].fdr.iloc[0]
                   if len(gv[(gv.program == p) & (gv.view == v) & (gv.term == t)]) else 1 for p, v in cols]
                  for _, t in terms])
    im = heatmap(ax, M, cmap=CMAP_DIV, vmin=-3, vmax=3)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if Q[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=7)
    ax.axvline(3.5, color="k", lw=0.8)
    ax.set_yticks(range(len(terms)), [t for _, t in terms], fontsize=6)
    ax.set_xticks(range(len(cols)), [SHORT[v] for _, v in cols], rotation=60, ha="right", fontsize=6.5)
    ax.text(1.5, -0.9, "UPR", ha="center", fontsize=7, color=PCOL["UPR"])
    ax.text(5.5, -0.9, "Reactive", ha="center", fontsize=7, color=PCOL["Reactive"])
    title(ax, "h  Hallmark pathways\n")
    cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.03); cb.ax.tick_params(labelsize=6); cb.set_label("NES", fontsize=6.5)
    # i: paired comparison over pairs of views (oligodendrocytes excluded: no factor-associated genes)
    glia = ["Astrocytes", "Microglia", "OPCs", "Vascular", "PM", "Fibroblasts"]
    pairs = S[(S.factor == "Factor3") & S.view1.isin(glia) & S.view2.isin(glia)][["view1", "view2"]].values.tolist()
    def val(prog, v1, v2, what):
        if what == "genes":
            return S[(S.factor == PF[prog]) & (S.view1 == v1) & (S.view2 == v2)].top_shared.iloc[0]
        g = GS[(GS.program == prog) & (((GS.view1 == v1) & (GS.view2 == v2)) | ((GS.view1 == v2) & (GS.view2 == v1)))]
        return g.rho_nes.iloc[0]
    for k, (what, lab) in enumerate([("genes", "shared top-100 genes"), ("pathways", "ρ of Hallmark NES")]):
        ax = fig.add_subplot([gs[1, 21:23], gs[1, 23:25]][k])
        V = np.array([[val(p, v1, v2, what) for p in ["UPR", "Reactive"]] for v1, v2 in pairs])
        for (v1, v2), r in zip(pairs, V):
            am = {v1, v2} == {"Astrocytes", "Microglia"}
            ax.plot([0, 1], r, color="k" if am else "#c8c8c8", lw=1.2 if am else 0.6, zorder=2 if am else 1)
        for j, p in enumerate(["UPR", "Reactive"]):
            ax.scatter(np.full(len(V), j), V[:, j], s=14, color=PCOL[p], edgecolor="k", lw=0.3, zorder=3)
        pw = stats.wilcoxon(V[:, 0], V[:, 1]).pvalue
        ax.set_xticks([0, 1], ["UPR", "Reactive"], fontsize=7); ax.set_xlim(-0.4, 1.4)
        ax.set_ylabel(lab)
        if k == 1:
            ax.yaxis.tick_right(); ax.yaxis.set_label_position("right")
        title(ax, ("i  " if k == 0 else "") + f"{'Genes' if k == 0 else 'Pathways'}\nWilcoxon p = {pw:.2g}")
    fig.text(0.985, 0.02, "i: 15 pairs of views (Astro, Micro, OPC, Vasc, PM, Fibro); black, astrocytes–microglia",
             ha="right", fontsize=6.5)
    save_figure(fig, FIG / "F39_mofacell")


if __name__ == "__main__":
    main()
