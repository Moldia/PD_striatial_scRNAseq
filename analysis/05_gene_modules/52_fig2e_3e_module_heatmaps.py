"""52. F36 (Hotspot modules x subpopulations, step 02b) redrawn in the layout of the published Fig. 2E / 3E.

Published panels: Research Square preprint rs-9520754/v1, Fig. 2E (astrocytes) and 3E (microglia). Modules, their subtype
grouping, order, lead genes and "biological properties" labels are transcribed from those panels (spelling errors corrected:
"Reactie", "Manteinance", "Neruogenic", duplicated SLC38A1, "NECIN3" -> NECTIN3). Heatmap colour = step-02b mean score_genes
module score per subpopulation, z-scored across subpopulations (results/02_cell_scores/hotspot_modules_by_subpopulation.csv),
drawn in the revision style (RdYlBu_r, clipped to ±2; subtype strip on top, modules cited in the text in bold).
Also written: results/52_fig2e_3e_modules/modules_shown.csv, with the published subtype of each module next to the
subpopulation where its step-02b score is highest and the one-versus-rest AUROC there.
Outputs figures/52_fig2e_3e_modules/F2E_module_heatmap_astrocytes, F3E_module_heatmap_microglia.
"""
import sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES  # noqa: E402
from style import apply_style, save_figure, heatmap, SUBTYPE_COLORS, CMAP_DIV  # noqa: E402

OUT = RESULTS / "52_fig2e_3e_modules"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "52_fig2e_3e_modules"; FIG.mkdir(parents=True, exist_ok=True)
LABEL = {"MH_HSP": "MH-HSP", "WMAs": "WMA", "ARPs": "ARP", "SVZCs": "SVZC"}   # manuscript spelling
# population -> (columns, [(subtype, module, lead genes, biological properties)], figure stem); as published
PANELS = {
    "Astrocytes": (["A0", "AR1", "AR2", "WMAs", "ARPs", "SVZCs"], [
        ("A0", 5, "SLC7A10, HES5, HES4, WIF1, GABRA4", "Synaptic Support & Homeostatic Astrocyte Identity"),
        ("A0", 6, "SLC1A2, NRXN1, NLGN4X, SPARCL1, SLC4A4", "Neurotransmitter Clearance & Perisynaptic Adhesion"),
        ("AR1", 1, "HSPA1A, HSP90AA1, CRYAB, DDIT3, HSPD1", "Proteostasis Stress (UPR) & Oxidative Defense"),
        ("AR1", 14, "ANGPT2, MMP24, SLC13A4, PROCR, SELENOM", "Neurovascular Remodeling & Anti-Regenerative WNT Signaling"),
        ("AR2", 3, "HILPDA, ANGPTL4, CEBPD, JUNB, CEBPB", "Hypoxic Metabolic Adaptation & Reactive Astrogliosis"),
        ("AR2", 4, "MT-genes, FTL, FTH1, RPS/RPL, NDUF/COX, APOE", "Metal Detox & High-Demand Mitochondrial Metabolism"),
        ("AR2", 22, "IRF1, IRF7, CCND2, FN1, IL13RA1", "Interferon Response & Scar Formation"),
        ("WMAs", 8, "SLC14A1, NTRK2, FKBP5, PDK4, CDH20, CNTN1", "White Matter Ion Regulation & Trophic Support"),
        ("ARPs", 7, "PRRX1, COL27A1, IL1R1, C3, CD44, GLIS3", "Inflammatory Priming & Fibrotic Commitment in Astrocyte Progenitors"),
        ("ARPs", 10, "TCF7L1, TNC, SLC38A1, DAAM2, NFASC", "WNT Signaling & Progenitor Niche Maintenance"),
        ("ARPs", 13, "PFKFB3, BMPR2, F3", "Glycolysis"),
        ("SVZCs", 11, "DCLK1, ROBO2, SPARC, ELN, KITLG", "SVZ Niche Architecture & Neuroblast Migration"),
        ("SVZCs", 19, "SOX11, KIT, NR4A2, SFRP2, SEMA3D, DSCAML1", "SVZ Neurogenic Commitment & Fate Specification"),
        ("SVZCs", 29, "PER1, CRY1, NR4A1, NR4A3, DUSP1, IER2, ID1, KLF4", "Immediate Early Gene Activation & Stem Cell Priming"),
    ], "F2E_module_heatmap_astrocytes"),
    "Microglia": (["MH", "MH_HSP", "M1", "DAM"], [
        ("MH", 4, "P2RY12, CX3CR1, GPR137C, NAV3, DOCK4, SRGAP3, IGF1", "Homeostatic Surveillance & Cytoskeletal Remodelling"),
        ("MH", 12, "GRIA1-3, GRM5, NRXN1, NLGN1, RYR2, ANK3", "Synaptic Surveillance & Neurotransmitter Sensing"),
        ("MH", 17, "PIGL, TET1, MTERF1, COPG2", "Microglial Identity Maintenance & Metabolic Homeostasis"),
        ("MH_HSP", 9, "HSPA1A, HSPA1B, HSP90AA1, DNAJB1, BAG3, HSPH1", "HSF1-mediated Proteostasis"),
        ("MH_HSP", 21, "FKBP5, PDK4, CPT1A, PRDM1, SERPINE1, BNIP3L", "Glucocorticoid Signaling & Immunometabolic Checkpoint Module"),
        ("M1", 5, "IL1B, SPP1, OSM, SLC2A3, NFKBIZ, RUNX1, EGR1", "Pro-Inflammatory Cytokine Production & Glycolytic Shift"),
        ("M1", 8, "CD14, FCGR3A, OPRM1, ANGPT2, CFTR, ECM2, COL6A6", "Vascular-Interfacing Inflammatory Microglia"),
        ("M1", 15, "SLC2A5, IRF8, IKZF2, BIN1, NECTIN3", "Transcriptional Priming, Endocytosis & Lineage Identity"),
        ("DAM", 1, "APOE, C1QC, RPLs, RPSs, HSPA5, HSP90B1, DDIT3", "Oxidative Phosphorylation & Proteostatic Stress"),
        ("DAM", 14, "CTSD, CTSL, GPNMB, MERTK, CD9, PPARG, MGLL", "Phago-Lysosomal Processing & Lipid Metabolism"),
    ], "F3E_module_heatmap_microglia"),
}
CITED = {"Astrocytes": {1: "UPR", 22: "Reactive"}, "Microglia": {9: "UPR", 5: "Reactive"}}   # modules used in the text


def draw(pop, cols, rows, Z, stem):
    nr, nc = len(rows), len(cols)
    h = 0.24 * nr + 1.3
    fig = plt.figure(figsize=(7.6, h))
    ax = fig.add_axes([0.17, 0.9 / h, 0.042 * nc, (h - 1.4) / h])
    qm = heatmap(ax, Z.values, cmap=CMAP_DIV, vmin=-2, vmax=2)
    ax.set_xticks(range(nc)); ax.set_xticklabels([LABEL.get(c, c) for c in cols], rotation=90, fontsize=7)
    cited = CITED[pop]
    ax.set_yticks(range(nr))
    ax.set_yticklabels([f"Module {m}" + (f" ({cited[m]})" if m in cited else "") for _, m, _, _ in rows], fontsize=6.5)
    for t, (_, m, _, _) in zip(ax.get_yticklabels(), rows):
        if m in cited:
            t.set_fontweight("bold")
    ax.tick_params(length=0)
    for j, c in enumerate(cols):   # subpopulation colour strip on top
        ax.add_patch(plt.Rectangle((j - 0.5, -1.15), 1, 0.55, color=SUBTYPE_COLORS[c], clip_on=False, lw=0))
    ax.set_ylim(nr - 0.5, -0.5)
    for i in range(1, nr):         # white separators between subtype groups
        if rows[i][0] != rows[i - 1][0]:
            ax.axhline(i - 0.5, color="white", lw=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)

    def col(x_pt, y, txt, **kw):   # text columns, offsets in points from the heatmap's right edge
        ax.annotate(txt, xy=(1, y), xycoords=("axes fraction", "data"), xytext=(x_pt, 0), textcoords="offset points",
                    va="center", annotation_clip=False, **kw)
    X_GENES, X_FUN = 6, 205
    col(X_GENES, -0.85, "Lead genes", fontsize=7, fontweight="bold")
    col(X_FUN, -0.85, "Biological properties", fontsize=7, fontweight="bold")
    for i, (_, _, genes, fun) in enumerate(rows):
        col(X_GENES, i, genes, fontsize=6, fontstyle="italic")
        col(X_FUN, i, fun, fontsize=6)
    ax.set_title(f"{pop}: subtype-enriched Hotspot modules", fontsize=8, loc="left", pad=16)
    cax = fig.add_axes([0.17, 0.25 / h, 0.16, 0.12 / h])
    cb = fig.colorbar(qm, cax=cax, orientation="horizontal"); cb.ax.tick_params(labelsize=6)
    cb.set_label("Mean module score (z across subtypes)", fontsize=6)
    save_figure(fig, FIG / stem)
    plt.close(fig)


def main():
    apply_style()
    D = pd.read_csv(RESULTS / "02_cell_scores" / "hotspot_modules_by_subpopulation.csv")
    tab = []
    for pop, (cols, rows, stem) in PANELS.items():
        d = D[D.population == pop]
        mods = [r[1] for r in rows]
        Z = d.pivot(index="module", columns="subpopulation", values="z").reindex(index=mods, columns=cols)
        draw(pop, cols, rows, Z, stem)
        best = d.loc[d.groupby("module").z.idxmax()].set_index("module")
        auc = d.set_index(["module", "subpopulation"]).auroc
        for sub, m, genes, fun in rows:
            tab.append(dict(population=pop, module=m, published_subtype=sub, auroc_published_subtype=auc[(m, sub)],
                            top_subtype_02b=best.loc[m, "subpopulation"], auroc_top_subtype=best.loc[m, "auroc"],
                            lead_genes=genes, biological_properties=fun))
    T = pd.DataFrame(tab)
    T.to_csv(OUT / "modules_shown.csv", index=False)
    print(T[T.published_subtype != T.top_subtype_02b][["population", "module", "published_subtype", "auroc_published_subtype",
                                                        "top_subtype_02b", "auroc_top_subtype"]].to_string(index=False))


if __name__ == "__main__":
    main()
