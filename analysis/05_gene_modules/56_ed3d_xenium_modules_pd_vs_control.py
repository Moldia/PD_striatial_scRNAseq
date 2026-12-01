"""ED3D: Xenium Hotspot module scores, PD vs control per cell type, tested per donor instead of per cell.

The old panel ("Differential Module Z-Scores (PD vs CTRL), p_adj < 0.05, 90th percentile > 0.1") tested every module in
every cell type (level_2) on the per-cell scores of all PD against all control cells, which treats ~2.3 million cells as
independent. Here, for each cell type and module (adata.obsm["module_scores"], Hotspot calculate_module_scores):
  - the module score is averaged per replicate (donor x region; replicates with >= MIN_CELLS cells of the type), then per
    donor (mean of caudate and putamen);
  - PD and control donors are compared with a two-sided Mann-Whitney U test, BH-corrected across all tested pairs;
  - colour = standardised difference of the donor means, (mean PD - mean control) / pooled SD, clipped to +-2;
  - the old activity filter is kept: a pair is tested only where the 90th percentile of the per-cell score in that cell
    type is > 0.1 (module active there); other cells are left blank.
Rows in the order of the old panel; "Low quality" and "Missegmented" cells are not shown (segmentation classes, not cell
types). The old per-cell test (Mann-Whitney on cells) is written to the CSV for the response only.
Outputs results/56_ed3d/{replicate_celltype_module_means,celltype_module_activity,module_tests}.csv,
figures/56_ed3d/F62_ed3d_xenium_modules_pd_vs_control (PDF + PNG). `--plot` redraws from the CSVs.
"""
import re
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
from style import apply_style, save_figure, heatmap, CMAP_DIV, INK, MUTED

DATA = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas")
H5AD = DATA / "adata_annotated_modules_domains_with_straital_compartment.h5ad"
OUT = RESULTS / "56_ed3d"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "56_ed3d"; FIG.mkdir(parents=True, exist_ok=True)
FS = 6
MIN_CELLS = 20
ACTIVE = 0.1
VLIM = 2.0
COND = {"PD": "PD", "CTRL": "Control", "Control": "Control"}
DROP = ["Low quality", "Missegmented"]
ROWS = ["m10_UPR", "m16_ReactiveAstro", "m4_MSN", "m8_macroph_inflamm", "m5_endothelial", "m14_D1MSN", "ms18_immune2",
        "ms17_ECMAstro", "m13_INT1", "ms21_Miscellaneous", "ms19_INT3", "m12_NK", "m9_Tcells", "m2_immune1",
        "m7_pericytes", "m1_oligo_maturation", "m15_INT2", "m6_OPC", "m11_VLMC", "m3_astrocyte"]   # old panel order


def compute():
    import anndata as ad
    a = ad.read_h5ad(H5AD, backed="r")
    S = pd.DataFrame(np.asarray(a.obsm["module_scores"]), columns=[str(c).replace("mscore_", "")
                                                                    for c in a.obsm["module_scores"].columns])
    mods = list(S.columns)
    o = a.obs
    S["replicate"] = o["replicate"].astype(str).values
    S["donor"] = o["sample"].astype(str).values
    S["condition"] = o["group"].astype(str).map(COND).values
    S["celltype"] = o["level_2"].astype(str).values
    print(S.shape, S.condition.value_counts().to_dict(), flush=True)
    act = S.groupby("celltype")[mods].quantile(0.9)
    act.to_csv(OUT / "celltype_module_activity.csv")
    rows = []   # old analysis: per-cell Mann-Whitney within each cell type (CSV only)
    for ct, x in S.groupby("celltype"):
        for m in mods:
            a_, b_ = x.loc[x.condition == "PD", m], x.loc[x.condition == "Control", m]
            if len(a_) and len(b_):
                rows.append(dict(celltype=ct, module=m, n_cells_pd=len(a_), n_cells_ctrl=len(b_),
                                 p_per_cell=stats.mannwhitneyu(a_, b_).pvalue))
    pd.DataFrame(rows).to_csv(OUT / "per_cell_tests.csv", index=False)
    rep = S.groupby(["celltype", "replicate", "donor", "condition"], observed=True)[mods].mean()
    rep["n_cells"] = S.groupby(["celltype", "replicate", "donor", "condition"], observed=True).size()
    rep.reset_index().to_csv(OUT / "replicate_celltype_module_means.csv", index=False)


def tests():
    rep = pd.read_csv(OUT / "replicate_celltype_module_means.csv", dtype={"donor": str})
    act = pd.read_csv(OUT / "celltype_module_activity.csv", index_col=0)
    cell = pd.read_csv(OUT / "per_cell_tests.csv")
    rep = rep[rep.n_cells >= MIN_CELLS]
    mods = [c for c in act.columns]
    don = rep.groupby(["celltype", "donor", "condition"])[mods].mean().reset_index()
    rows = []
    for ct, x in don.groupby("celltype"):
        for m in mods:
            pdv, ctv = x.loc[x.condition == "PD", m].dropna(), x.loc[x.condition == "Control", m].dropna()
            r = dict(celltype=ct, module=m, active_p90=act.loc[ct, m], n_pd_donors=len(pdv), n_ctrl_donors=len(ctv))
            if act.loc[ct, m] > ACTIVE and len(pdv) >= 3 and len(ctv) >= 3:
                sd = np.sqrt(((len(pdv) - 1) * pdv.var() + (len(ctv) - 1) * ctv.var()) / (len(pdv) + len(ctv) - 2))
                u = stats.mannwhitneyu(pdv, ctv)
                r.update(mean_pd=pdv.mean(), mean_ctrl=ctv.mean(), std_diff=(pdv.mean() - ctv.mean()) / sd,
                         auroc_pd=u.statistic / (len(pdv) * len(ctv)), p_donor=u.pvalue)
            rows.append(r)
    T = pd.DataFrame(rows)
    tested = T.p_donor.notna()
    T.loc[tested, "q_donor"] = bh(T.loc[tested, "p_donor"].values)
    T = T.merge(cell, on=["celltype", "module"], how="left")
    T.loc[tested, "q_per_cell"] = bh(T.loc[tested, "p_per_cell"].fillna(1).values)
    T.to_csv(OUT / "module_tests.csv", index=False)
    t = T[tested]
    print(f"tested pairs: {tested.sum()}; per-cell q<0.05: {(t.q_per_cell < 0.05).sum()}; donor q<0.05: "
          f"{(t.q_donor < 0.05).sum()}; donor p<0.05: {(t.p_donor < 0.05).sum()}", flush=True)
    print(t.sort_values("p_donor").head(10)[["celltype", "module", "n_pd_donors", "n_ctrl_donors", "std_diff",
                                              "p_donor", "q_donor", "q_per_cell"]].round(4).to_string(index=False))
    return T


def draw(T):
    cts = sorted(c for c in T.celltype.unique() if c not in DROP)
    rows = [m for m in ROWS if m in set(T.module)] + sorted(set(T.module) - set(ROWS))
    D = T.pivot(index="module", columns="celltype", values="std_diff").reindex(index=rows, columns=cts)
    Q = T.pivot(index="module", columns="celltype", values="q_donor").reindex(index=rows, columns=cts)
    P = T.pivot(index="module", columns="celltype", values="p_donor").reindex(index=rows, columns=cts)
    fig = plt.figure(figsize=(4.6, 3.9))
    ax = fig.add_axes([0.27, 0.22, 0.56, 0.7])
    cm = plt.get_cmap(CMAP_DIV).copy(); cm.set_bad("white")
    qm = heatmap(ax, np.ma.masked_invalid(D.clip(-VLIM, VLIM).values), cmap=cm, vmin=-VLIM, vmax=VLIM)
    for i in range(len(rows)):
        for j in range(len(cts)):
            if np.isnan(D.values[i, j]):
                continue
            if Q.values[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", fontsize=FS + 1, color=INK)
            elif P.values[i, j] < 0.05:
                ax.text(j, i, "·", ha="center", va="center", fontsize=FS + 1, color=INK)
    nd = T.groupby("celltype")[["n_pd_donors", "n_ctrl_donors"]].max()
    full = (nd.n_pd_donors.max(), nd.n_ctrl_donors.max())
    xl = [c if tuple(nd.loc[c]) == full else f"{c} ({nd.loc[c, 'n_pd_donors']}/{nd.loc[c, 'n_ctrl_donors']})" for c in cts]
    ax.set_xticks(range(len(cts)), xl, rotation=45, ha="right", fontsize=FS)
    ax.set_yticks(range(len(rows)), [re.sub(r"^ms?(\d+)_", r"m\1 ", r).replace("_", " ") for r in rows], fontsize=FS)
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(len(cts) + 1) - 0.5, minor=True); ax.set_yticks(np.arange(len(rows) + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="#ececec", lw=0.4); ax.tick_params(which="minor", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("Cell type", fontsize=FS + 1); ax.set_ylabel("Xenium Hotspot module", fontsize=FS + 1)
    ax.set_title("Module score, PD vs control donors", fontsize=FS + 1, loc="left")
    cax = fig.add_axes([0.86, 0.55, 0.025, 0.37])
    cb = fig.colorbar(qm, cax=cax); cb.ax.tick_params(labelsize=FS - 0.5, length=2)
    cb.set_label("Standardised difference\n(PD − control donor means)", fontsize=FS)
    n_pd, n_c = int(T.n_pd_donors.max()), int(T.n_ctrl_donors.max())
    fig.text(0.85, 0.46, f"{n_pd} PD, {n_c} control donors\n(fewer where shown as PD/ctrl)\nMann–Whitney U on donor\nmeans, BH across tested\n"
             f"pairs: * q < 0.05,\n· p < 0.05 (q ≥ 0.05)\nblank: module not active\n(90th pct ≤ {ACTIVE})",
             fontsize=FS - 0.5, color=MUTED, va="top")
    save_figure(fig, FIG / "F62_ed3d_xenium_modules_pd_vs_control")
    plt.close(fig)


def main():
    apply_style()
    if "--plot" not in sys.argv:
        compute()
    draw(tests())


if __name__ == "__main__":
    main()
