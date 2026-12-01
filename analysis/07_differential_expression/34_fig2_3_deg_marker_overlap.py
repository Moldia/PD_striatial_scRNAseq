"""34. Fig. 2F-G (middle), 2H, 3F-G (middle) and 3H redone with donor-level DEGs (R1.9).

Original (Astrocytes_DEA_scanpy_Region.ipynb, Microglia_DEA_scanpy_Region.ipynb): PD-vs-control DEGs per region from a
cell-level Wilcoxon test (|log2FC| > 0.5, FDR < 0.05) were overlapped with the marker genes of every subpopulation (marker
sheets of Extended Data Tables 3 and 6, rows with weighted expression of the subpopulation > 0.5) and shown as diverging
bars (PD-up right, PD-down left); the overlapping genes of AR1/AR2 and M1 were listed (Fig. 2H, 3H).
Here the DEG sets come from the MAST models with a donor x region random effect (05; primary) with the same thresholds,
for PD vs control and, because the donor-level PD-vs-control signal is weak, also for UPR-high and Reactive donors vs other
donors. edgeR pseudobulk is shown as a check in the table output.
Outputs: results/34_fig2_3_overlap/*.csv, figures/34_fig2_3_overlap/F35_deg_marker_overlap.{pdf,png}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, REV  # noqa: E402
from style import apply_style, save_figure, GROUP_COLORS, CONDITION_COLORS, INK, MUTED  # noqa: E402

OUT = RESULTS / "34_fig2_3_overlap"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "34_fig2_3_overlap"
DE = RESULTS / "05_de" / "out"
EDT = REV / "deliverables" / "source" / "Extended_Data_Tables_original.xlsx"
LFC, FDR = 0.5, 0.05
STATES = {"Astrocytes": ["A0", "AR1", "AR2", "WMAs", "ARPs"], "Microglia": ["MH", "MH-HSP", "M1", "DAM", "PM"]}
SHEET = {("Astrocytes", s): f"Extended_Data_Table_3_{s}_mark" for s in STATES["Astrocytes"]}
SHEET.update({("Microglia", s): f"Extended_Data_Table_6_{s}_marker" for s in STATES["Microglia"]})
CONTRASTS = [("PD_vs_Control", "PD vs control", "#444444"), ("UPR_vs_Other", "UPR-high vs other", GROUP_COLORS["UPR"]),
             ("Reactive_vs_Other", "Reactive vs other", GROUP_COLORS["Reactive"])]


def sheet_for(xls, ct, st):
    cands = [n for n in xls.sheet_names if n.startswith(SHEET[(ct, st)][:-1]) or n.startswith(SHEET[(ct, st)])]
    # truncated sheet names of the original workbook (31 characters)
    cands = [n for n in xls.sheet_names if n.startswith(f"Extended_Data_Table_{3 if ct == 'Astrocytes' else 6}_{st}_")]
    return cands[0]


def markers():
    xls = pd.ExcelFile(EDT)
    out = {}
    for ct, sts in STATES.items():
        for st in sts:
            d = pd.read_excel(xls, sheet_name=sheet_for(xls, ct, st))
            col = [c for c in d.columns if c.startswith("weighted_expr_") and c.replace("weighted_expr_", "").replace("-", "_").startswith(st.replace("-", "_")[:4])]
            col = [c for c in d.columns if c in (f"weighted_expr_{st}", f"weighted_expr_{st.replace('-', '_')}")][0]
            out[(ct, st)] = set(d.loc[d[col] > 0.5, "names"].astype(str))
    return out


def degs(ct, region, comp):
    f = DE / f"{ct}_{region}__{comp}__MAST_RE.csv"
    if not f.exists():
        return None
    d = pd.read_csv(f)
    up = set(d.loc[(d["padj"] < FDR) & (d["logFC"] > LFC), "primerid"])
    dn = set(d.loc[(d["padj"] < FDR) & (d["logFC"] < -LFC), "primerid"])
    return up, dn


def main():
    apply_style()
    mk = markers()
    rows, genes = [], []
    for ct, sts in STATES.items():
        for region in ["Putamen", "Caudate"]:
            for comp, lab, col in CONTRASTS:
                r = degs(ct, region, comp)
                if r is None:
                    continue
                up, dn = r
                for st in sts:
                    m = mk[(ct, st)]
                    rows.append(dict(celltype=ct, region=region, contrast=comp, state=st, n_markers=len(m), n_up_DEGs=len(up), n_down_DEGs=len(dn),
                                     up_overlap=len(up & m), down_overlap=len(dn & m)))
                    genes.append(dict(celltype=ct, region=region, contrast=comp, state=st, up_overlap_genes=", ".join(sorted(up & m)),
                                      down_overlap_genes=", ".join(sorted(dn & m))))
    R = pd.DataFrame(rows); G = pd.DataFrame(genes)
    R.to_csv(OUT / "deg_marker_overlap_counts.csv", index=False); G.to_csv(OUT / "deg_marker_overlap_genes.csv", index=False)
    print(R.pivot_table(index=["celltype", "region", "state"], columns="contrast", values=["up_overlap", "down_overlap"]).to_string())

    fig, axs = plt.subplots(4, 3, figsize=(9.5, 9.5), sharex="col")
    for i, (ct, region) in enumerate([(c, r) for c in STATES for r in ["Putamen", "Caudate"]]):
        for j, (comp, lab, col) in enumerate(CONTRASTS):
            ax = axs[i, j]
            d = R[(R["celltype"] == ct) & (R["region"] == region) & (R["contrast"] == comp)].set_index("state").reindex(STATES[ct])
            y = np.arange(len(d))
            ax.barh(y, -d["down_overlap"].values, color="#BBBBBB", edgecolor=INK, linewidth=0.4, label="down")
            ax.barh(y, d["up_overlap"].values, color=col, edgecolor=INK, linewidth=0.4, label="up")
            ax.axvline(0, color=INK, lw=0.6)
            ax.set_yticks(y); ax.set_yticklabels(d.index if j == 0 else [])
            ax.invert_yaxis()
            ax.set_title(f"{ct[:5]}. {region[:2]}., {lab}" if i % 2 == 0 or j == 0 else lab, fontsize=7, loc="left")
            if i == 3:
                ax.set_xlabel("Overlapping marker genes", fontsize=7)
            for s in ["top", "right"]:
                ax.spines[s].set_visible(False)
            ax.tick_params(labelsize=7)
            if len(d):
                n = d.iloc[0]
                ax.text(0.98, 0.97, f"DEGs: {int(n['n_up_DEGs'])} up, {int(n['n_down_DEGs'])} down", transform=ax.transAxes, ha="right", va="top", fontsize=5.5, color=MUTED)
        axs[i, 0].set_ylabel(f"{ct}\n{region}", fontsize=7)
    fig.suptitle("Overlap of donor-level DEGs (MAST, donor random effect; FDR < 0.05, |log2FC| > 0.5) with subpopulation markers", fontsize=8, x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save_figure(fig, FIG / "F35_deg_marker_overlap")


if __name__ == "__main__":
    main()
