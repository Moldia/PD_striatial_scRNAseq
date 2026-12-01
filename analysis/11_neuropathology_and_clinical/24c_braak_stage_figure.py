"""Reviewer 1, comment 4: figure F31 (LB Braak stage contrasts) from the outputs of steps 24 and 24b.

 a donor groups in PD Braak 3 vs 4-5; b glial composition contrasts (donor-level CLR); c donor values of the
 stage-associated subpopulations, with the PD Braak 2 donor and the control with incidental LB marked; d number of genes
 changed between PD Braak 4-5 and 3 (limma-voom, observed vs expected by chance); e top genes per cell type (24d);
 f GSEA prerank of Hallmark sets and program modules (24d); g donor-level UPR and Reactive scores by stage (24).
Outputs figures/24_braak_stage/F31_braak_stage_contrasts.{pdf,png}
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
from common import RESULTS, FIGURES, bh
from style import apply_style, save_figure, GROUP_COLORS, CONDITION_COLORS, CMAP_DIV, INK, MUTED, heatmap

IN = RESULTS / "24_braak_stage"; FIG = FIGURES / "24_braak_stage"; FIG.mkdir(parents=True, exist_ok=True)
MOD = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/modules_sc")
MODULES = {"Astrocytes": {"UPR (m1)": "astrocytes/module1.csv", "Reactive (m22)": "astrocytes/module22.csv"},
           "Microglia": {"UPR (m9)": "microglia/module9.csv", "Reactive (m5)": "microglia/module5.csv"}}
KEY = ["A0", "AR1", "AR2", "MH", "MH_HSP", "M1", "DAM", "MOL-A", "MOL-F", "PDAO-1", "PDAO-2", "OPCs-A", "PDAOPCs"]
STRIP = [("Astrocytes", "A0"), ("Microglia", "MH"), ("Oligodendrocytes", "PDAO-2"), ("Oligodendrocytes", "MOL-F")]
CTS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})


def read_module(f):
    d = pd.read_csv(MOD / f)
    col = [c for c in d.columns if c.lower() in ("gene", "genes", "gene_name")]
    return set(d[col[0]] if col else d.iloc[:, 0])


def main():
    st = pd.read_csv(IN / "donor_stage.csv", index_col=0)
    ct = pd.read_csv(IN / "donor_group_by_stage.csv", index_col=0)
    R = pd.read_csv(IN / "composition_stage_contrasts.csv")
    D = pd.read_csv(IN / "donor_clr_composition.csv", index_col=0)
    L = {c: pd.read_csv(IN / "limma" / f"{c}__braak45_vs_3_limma.csv") for c in CTS}

    cam = pd.concat([pd.read_csv(IN / "limma" / f"{c}__braak45_vs_3_camera.csv") for c in ["Astrocytes", "Microglia"]])
    own = {"Astrocytes": ["astro_UPR_m1", "astro_Reactive_m22"], "Microglia": ["micro_UPR_m9", "micro_Reactive_m5"]}
    cam = cam[[st_ in own[c] for st_, c in zip(cam.set, cam.celltype)]].reset_index(drop=True)
    sc = pd.read_csv(IN / "donor_program_scores.csv", index_col=0)
    sct = pd.read_csv(IN / "program_scores_stage_tests.csv")

    top = pd.read_csv(IN / "braak45_vs_3_top_genes.csv")
    G = pd.read_csv(IN / "braak45_vs_3_gsea_prerank.csv")
    UP, DOWN = "#b2182b", "#2166ac"
    so = ["Control (LB 0)", "Control (incidental LB)", "PD Braak ≤2", "PD Braak 3", "PD Braak 4–5"]
    short = ["Ctrl\nLB 0", "Ctrl\ninc. LB", "PD\nB2", "PD\nB3", "PD\nB4–5"]
    rng = np.random.default_rng(0)

    def strip(ax, d, col):
        for i, o in enumerate(so):
            y = d.loc[d.stage_group == o, col].dropna()
            c = CONDITION_COLORS["Control"] if o.startswith("Control") else CONDITION_COLORS["PD"]
            single = len(y) <= 1
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(y)), y, s=26 if single else 14, color=c,
                       edgecolor=INK if single else "white", lw=0.8 if single else 0.3, zorder=3)
            if len(y) >= 3:
                ax.hlines(y.median(), i - 0.3, i + 0.3, color=INK, lw=1.2, zorder=4)
        ax.set_xticks(range(len(so)), short, fontsize=6.5); ax.set_xlim(-0.6, len(so) - 0.4)

    def label(axes, text):
        pos = axes[0].get_position()
        fig.text(pos.x0 - 0.03, pos.y1 + 0.028, text, fontsize=8.5)

    fig = plt.figure(figsize=(17, 18))
    gs = fig.add_gridspec(4, 3, width_ratios=[0.75, 1.15, 1.45], height_ratios=[1, 1, 1.05, 1], wspace=0.45, hspace=0.75)

    # a donor groups
    ax = fig.add_subplot(gs[0, 0])
    bottom = np.zeros(len(ct))
    for gname, lab in [("Other", "Homeostatic"), ("Reactive", "Reactive"), ("UPR", "UPR")]:
        ax.bar(range(len(ct)), ct[gname], bottom=bottom, color=GROUP_COLORS[gname], label=lab, width=0.6, edgecolor="white", lw=0.5)
        bottom += ct[gname].values
    ax.set_xticks(range(len(ct)), [s.replace("PD ", "") for s in ct.index]); ax.set_ylabel("PD donors")
    p_f = stats.fisher_exact(np.array([ct[["Reactive", "UPR"]].sum(axis=1).values, ct["Other"].values]).T)[1]
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, frameon=False)
    ax.set_title(f"a  Donor groups\nFisher (program vs Homeostatic) p = {p_f:.2f}", fontsize=8.5, loc="left")

    # b composition
    ax = fig.add_subplot(gs[0, 1:])
    cs = ["PD Braak 4–5 vs PD Braak 3", "PD Braak 3 vs Control (LB 0)", "PD Braak 4–5 vs Control (LB 0)"]
    R2 = R[R.subpopulation.isin(KEY)]
    piv = lambda v: R2.pivot_table(index="subpopulation", columns="contrast", values=v).reindex(index=KEY, columns=cs).T.values
    V, Q, P = piv("clr_diff"), piv("q_bh"), piv("p_mwu")
    im = heatmap(ax, V, cmap=CMAP_DIV, vmin=-1.5, vmax=1.5)
    for i in range(len(cs)):
        for j in range(len(KEY)):
            if pd.notna(P[i, j]) and P[i, j] < 0.05:
                ax.text(j, i, "**" if Q[i, j] < 0.05 else "*", ha="center", va="center", fontsize=9, color=INK)
    ax.set_xticks(range(len(KEY)), KEY, rotation=45, ha="right"); ax.set_yticks(range(len(cs)), cs, fontsize=7)
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01); cb.set_label("mean CLR difference")
    ax.set_title("b  Glial composition between stages (donor level)\n* p < 0.05; ** FDR < 0.05 (Mann–Whitney U, BH within contrast)", fontsize=8.5, loc="left")

    # c stage-associated subpopulations
    sub = gs[1, 0:2].subgridspec(1, len(STRIP), wspace=0.45)
    axs = []
    for k, (pop, s) in enumerate(STRIP):
        ax = fig.add_subplot(sub[0, k]); axs.append(ax)
        strip(ax, D, f"{pop}|{s}")
        ax.set_ylabel("CLR (donor mean)" if k == 0 else ""); ax.set_title(s, fontsize=8)
    label(axs, "c  Stage-associated subpopulations per donor (single donors outlined)")

    # d number of genes
    ax = fig.add_subplot(gs[1, 2])
    obs = [L[c]["P.Value"].lt(0.001).sum() for c in CTS]
    exp = [0.001 * len(L[c]) for c in CTS]
    fdr = [L[c]["adj.P.Val"].lt(0.1).sum() for c in CTS]
    x = np.arange(len(CTS))
    ax.bar(x - 0.18, obs, 0.36, color="#4d4d4d", label="observed")
    ax.bar(x + 0.18, exp, 0.36, color="#d9d9d9", label="expected by chance")
    for i in range(len(CTS)):
        ax.text(i, max(obs[i], exp[i]) * 1.03 + 2, f"{fdr[i]} at FDR < 0.1", ha="center", fontsize=6.5)
    ax.set_xticks(x, CTS); ax.set_ylabel("genes with p < 0.001"); ax.set_ylim(0, max(obs) * 1.2)
    ax.legend(fontsize=7, loc="upper left")
    ax.set_title("d  Genes changed between PD Braak 4–5 and 3\n(limma-voom, donor-blocked)", fontsize=8.5, loc="left")

    # e top genes per cell type
    sub = gs[2, 0:2].subgridspec(1, len(CTS), wspace=0.9)
    axs = []
    for k, c in enumerate(CTS):
        ax = fig.add_subplot(sub[0, k]); axs.append(ax)
        t = top[top.celltype == c]
        sel = pd.concat([t[t.logFC > 0].head(6), t[t.logFC < 0].head(6)]).sort_values("logFC")
        ax.barh(range(len(sel)), sel.logFC, color=[UP if v > 0 else DOWN for v in sel.logFC], height=0.65)
        ax.set_yticks(range(len(sel)), [g + (" †" if isinstance(m, str) and m else "") for g, m in zip(sel.gene, sel.program_module)], fontsize=7)
        ax.axvline(0, color=MUTED, lw=0.6); ax.set_xlabel("log2FC (B4–5 vs B3)")
        ax.set_title(f"{c}\n({(t.logFC > 0).sum()} up, {(t.logFC < 0).sum()} down)", fontsize=8)
    label(axs, "e  Top genes per cell type (p < 0.001; six most significant per direction; † program-module gene)")

    # f pathways
    ax = fig.add_subplot(gs[2:, 2])
    sig = G[G.fdr < 0.05].term.unique()
    H = G[G.term.isin(sig)].pivot_table(index="term", columns="celltype", values="NES").reindex(columns=CTS)
    Qg = G[G.term.isin(sig)].pivot_table(index="term", columns="celltype", values="fdr").reindex(index=H.index, columns=CTS)
    mods = [t_ for t_ in H.index if t_.startswith("MODULE")]
    hall = H.drop(mods).mean(axis=1).sort_values(ascending=False).index.tolist()
    order_t = sorted(mods) + hall
    H, Qg = H.loc[order_t], Qg.loc[order_t]
    im = heatmap(ax, H.values, cmap=CMAP_DIV, vmin=-2.5, vmax=2.5)
    for i in range(H.shape[0]):
        for j in range(H.shape[1]):
            if pd.notna(Qg.values[i, j]) and Qg.values[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=9, color=INK)
    ax.axhline(len(mods) - 0.5, color=INK, lw=0.8)
    ax.set_yticks(range(len(order_t)), [t_.replace("HALLMARK ", "").replace("MODULE ", "module: ").replace("Epithelial Mesenchymal Transition", "EMT") for t_ in order_t], fontsize=7)
    ax.set_xticks(range(len(CTS)), CTS, rotation=30, ha="right")
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("NES (red: higher at Braak 4–5)")
    ax.set_title("f  Pathways and program modules, PD Braak 4–5 vs 3\n(GSEA prerank on limma t; sets with FDR < 0.05 in ≥ 1 cell type; * FDR < 0.05)", fontsize=8.5, loc="left")

    # g program scores
    sub = gs[3, 0:2].subgridspec(1, 4, wspace=0.45)
    axs = []; k = 0
    for pop in ["Astrocytes", "Microglia"]:
        for s_, nm in [("score_upr", "UPR score"), ("score_reactive", "Reactive score")]:
            ax = fig.add_subplot(sub[0, k]); axs.append(ax); k += 1
            strip(ax, sc[(sc.population == pop) & (~sc.excluding_UPR_samples)], s_)
            t = sct[(sct.population == pop) & (~sct.excluding_UPR_samples) & (sct.score == s_)].set_index("contrast").p_mwu
            ax.set_title(f"{pop} {nm}\nB4–5 vs B3 p = {t['PD Braak 4–5 vs PD Braak 3']:.2f}; vs Ctrl p = {t['PD Braak 4–5 vs Control (LB 0)']:.2f}", fontsize=7)
            ax.set_ylabel("donor mean score" if k == 1 else "")
    label(axs, "g  Program scores per donor (Mann–Whitney U)")
    save_figure(fig, FIG / "F31_braak_stage_contrasts")
    print("done", flush=True)


if __name__ == "__main__":
    main()
