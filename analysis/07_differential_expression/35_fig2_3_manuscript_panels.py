"""35. Manuscript panels Fig. 2F-G (middle), 2H, 3F-G (middle) and 3H rebuilt on donor-level DEGs (R1.9).

Inputs: results/34_fig2_3_overlap/deg_marker_overlap_*.csv (step 34: MAST with donor x region random effect), MAST tables of
step 05 (effect sizes), complete_glia_with_patient_groups.h5ad (expression for the dot plots).
Panels (editable PDF text, manuscript palettes), figures/35_fig2_3_panels/:
  F2FG_overlap_<Cell>_<Region>   (middle panel of Fig. 2F/2G and 3F/3G): number of marker genes of every subpopulation that are
                                 up (right) or down (left) in PD vs control (grey), UPR-high vs other (green), Reactive vs other (magenta)
  F2H_dotplot_astrocytes, F3H_dotplot_microglia: dot plots (size = fraction of cells expressing, colour = mean log-normalised
                                 expression) of the donor-level DEGs that are markers of AR1/AR2 (astrocytes) or MH-HSP/M1/DAM (microglia);
                                 genes = the 6 with the largest mean effect among those shared by putamen and caudate, plus genes cited in the text
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, GLIA_H5AD, glia_counts  # noqa: E402
from style import apply_style, save_figure, GROUP_COLORS, INK, MUTED, CMAP_SEQ  # noqa: E402

IN = RESULTS / "34_fig2_3_overlap"
DE = RESULTS / "05_de" / "out"
FIG = FIGURES / "35_fig2_3_panels"; FIG.mkdir(parents=True, exist_ok=True)
STATES = {"Astrocytes": ["A0", "AR1", "AR2", "WMAs", "ARPs"], "Microglia": ["MH", "MH-HSP", "M1", "DAM", "PM"]}
CONTRASTS = [("PD_vs_Control", "PD vs control", "#444444"), ("UPR_vs_Other", "UPR-high vs other", GROUP_COLORS["UPR"]),
             ("Reactive_vs_Other", "Reactive vs other", GROUP_COLORS["Reactive"])]
# (cell type, state, contrast, genes cited in the text that must appear if they are DEGs)
DOT = {"Astrocytes": [("AR1", "UPR_vs_Other", ["DNAJB1", "HSP90AA1", "SOD1", "PARK7"]), ("AR2", "Reactive_vs_Other", ["FN1", "HILPDA"])],
       "Microglia": [("MH-HSP", "UPR_vs_Other", ["HSPA1A", "HSP90AA1", "DNAJB1", "BAG3"]), ("M1", "Reactive_vs_Other", ["IL1B", "NFKBIZ", "SLC1A5", "GARS", "WARS"]),
                     ("DAM", "UPR_vs_Other", ["HSPA8", "DNAJB6", "STIP1", "CCT3"])]}
SUBPOP_OBS = {"MH-HSP": "MH_HSP"}


def overlap_panels(R):
    for ct, sts in STATES.items():
        for region in ["Putamen", "Caudate"]:
            fig, ax = plt.subplots(figsize=(3.6, 3.1))
            h = 0.26
            y = np.arange(len(sts))
            for j, (comp, lab, col) in enumerate(CONTRASTS):
                d = R[(R["celltype"] == ct) & (R["region"] == region) & (R["contrast"] == comp)].set_index("state").reindex(sts)
                off = (j - 1) * h
                ax.barh(y + off, d["up_overlap"].values, height=h, color=col, edgecolor=INK, linewidth=0.3, label=lab)
                ax.barh(y + off, -d["down_overlap"].values, height=h, color=col, edgecolor=INK, linewidth=0.3, alpha=0.45)
            ax.axvline(0, color=INK, lw=0.6)
            ax.set_yticks(y); ax.set_yticklabels(sts); ax.invert_yaxis()
            ax.set_xlabel("Overlapping marker genes (down ← | → up)", fontsize=7)
            ax.set_title(f"{ct}, {region}", fontsize=8, loc="left")
            ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, handlelength=1, columnspacing=0.8)
            for s in ["top", "right"]:
                ax.spines[s].set_visible(False)
            fig.tight_layout()
            save_figure(fig, FIG / f"F2FG_overlap_{ct}_{region}")
            plt.close(fig)


def gene_sets(G):
    out = {}
    for ct, items in DOT.items():
        for st, comp, cited in items:
            sub = G[(G["celltype"] == ct) & (G["state"] == st) & (G["contrast"] == comp)].set_index("region")
            a = set(sub.loc["Putamen", "up_overlap_genes"].split(", ")) - {""}
            b = set(sub.loc["Caudate", "up_overlap_genes"].split(", ")) - {""}
            both = a & b
            lf = pd.concat([pd.read_csv(DE / f"{ct}_{r}__{comp}__MAST_RE.csv").set_index("primerid")["logFC"] for r in ["Putamen", "Caudate"]], axis=1).mean(axis=1)
            top = [g for g in lf.reindex(sorted(both)).dropna().sort_values(ascending=False).index if not g.startswith(("AC0", "AL", "AP0", "LINC"))][:6]
            extra = [g for g in cited if (g in a or g in b) and g not in top]
            out[(ct, st)] = top + extra
    return out


def dotplots(gs):
    obs_all = ad.read_h5ad(GLIA_H5AD, backed="r")
    for ct, fname, panel in [("Astrocytes", "F2H_dotplot_astrocytes", "2H"), ("Microglia", "F3H_dotplot_microglia", "3H")]:
        sub = obs_all[obs_all.obs["population"] == ct].to_memory()
        sub.X = glia_counts(sub)   # counts rebuilt from X for oligodendrocytes, astrocytes, EpCs (layers["counts"] is wrong for them; step 38)
        sc.pp.normalize_total(sub, target_sum=1e4); sc.pp.log1p(sub)
        names = [s for s in STATES[ct] if s != "PM"]     # PM cells are a separate population in the snRNA object
        cols = [SUBPOP_OBS.get(s, s) for s in names]
        sub = sub[sub.obs["subpopulations"].isin(cols)]
        genes, grp = [], []
        for (c, st), g in gs.items():
            if c == ct:
                for x in g:
                    if x not in genes:
                        genes.append(x); grp.append(st)
        genes = [g for g in genes if g in sub.var_names]
        X = sub[:, genes].X
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        lab = sub.obs["subpopulations"].astype(str).values
        fig, ax = plt.subplots(figsize=(2.6 + 0.4 * len(cols), 0.22 * len(genes) + 1.2))
        mean = np.vstack([X[lab == c].mean(axis=0) for c in cols]).T
        frac = np.vstack([(X[lab == c] > 0).mean(axis=0) for c in cols]).T
        xx, yy = np.meshgrid(np.arange(len(cols)), np.arange(len(genes)))
        z = (mean - mean.min(axis=1, keepdims=True)) / np.maximum(mean.max(axis=1, keepdims=True) - mean.min(axis=1, keepdims=True), 1e-9)
        sca = ax.scatter(xx.ravel(), yy.ravel(), s=frac.ravel() * 110 + 2, c=z.ravel(), cmap=CMAP_SEQ, vmin=0, vmax=1, edgecolors=INK, linewidths=0.3)
        ax.set_xticks(range(len(cols))); ax.set_xticklabels(names, rotation=45, ha="right")
        ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontstyle="italic", fontsize=7)
        ax.invert_yaxis(); ax.set_xlim(-0.6, len(cols) - 0.4)
        prev = None
        for i, g in enumerate(grp[:len(genes)]):
            if g != prev and prev is not None:
                ax.axhline(i - 0.5, color=MUTED, lw=0.5, ls="--")
            prev = g
        ax.set_title(f"Fig. {panel}: donor-level DEGs that are markers of "
                     + ", ".join(f"{st} ({'UPR-high' if comp.startswith('UPR') else 'Reactive'})" for st, comp, _ in DOT[ct]), fontsize=6.5, loc="left")
        cb = fig.colorbar(sca, ax=ax, fraction=0.05, pad=0.03); cb.set_label("mean expression\n(scaled per gene)", fontsize=6)
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
        fig.tight_layout()
        save_figure(fig, FIG / fname)
        pd.DataFrame({"gene": genes, "state_group": grp[:len(genes)]}).to_csv(FIG / f"{fname}_genes.csv", index=False)
        plt.close(fig)


def main():
    apply_style()
    R = pd.read_csv(IN / "deg_marker_overlap_counts.csv")
    G = pd.read_csv(IN / "deg_marker_overlap_genes.csv").fillna("")
    overlap_panels(R)
    dotplots(gene_sets(G))


if __name__ == "__main__":
    main()
