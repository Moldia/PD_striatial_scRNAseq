"""32c. Response Figure 26 (R1.17): vascular and immune alterations in PD.

A  snRNA-seq: fraction of vascular cells, fibroblasts, perivascular macrophages and lymphocytes among all glial and
   non-neuronal nuclei of each donor x region unit, PD vs control.
B  Xenium: fraction of endothelial cells + pericytes, macrophages and lymphocytes per replicate, PD vs control.
C  Xenium: distance of astrocyte and microglia states to the nearest endothelial cell or pericyte in the striatal grey matter.
D  Xenium: fraction of macrophages and lymphocytes within 20 um of a vessel, PD vs control.
E  Number of genes differentially expressed (donor-level DESeq2, FDR < 0.05) in vascular and immune cell types.
F  Hallmark gene sets enriched in the UPR-high and Reactive donor groups in vascular and immune cell types.
G  Correlation of the donor-group expression changes of vascular and immune cell types with those of astrocytes and microglia.
Inputs: results/32_vascular_immune/*, results/30_astro_microglia_unbiased/donor_group_stouffer_z.csv, Glia_OBS_1125_v2.csv.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, load_cell_obs  # noqa: E402
from style import apply_style, save_figure, heatmap, CONDITION_COLORS, SUBTYPE_COLORS, CMAP_DIV, INK, MUTED  # noqa: E402

IN = RESULTS / "32_vascular_immune"
FIG = FIGURES / "32_vascular_immune"
RESP = FIGURES / "response_figures"
REG_ALPHA = {"Putamen": 1.0, "Caudate": 0.55}


def letter(ax, s, x=-0.2, y=1.08):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")


def box_pd_ctrl(ax, df, value, title, ylab, pcol=None):
    """boxes for PD / control, putamen and caudate side by side; p values from Mann-Whitney per region."""
    pos, k = [], 0
    for region in ["Putamen", "Caudate"]:
        d = df[df["region"] == region]
        data = [d.loc[d["condition"] == c, value].dropna().values for c in ["Control", "PD"]]
        for j, (c, v) in enumerate(zip(["Control", "PD"], data)):
            x = k * 3 + j
            bp = ax.boxplot([v], positions=[x], widths=0.7, patch_artist=True, showfliers=False)
            for b in bp["boxes"]:
                b.set(facecolor=CONDITION_COLORS[c], edgecolor=INK, linewidth=0.6, alpha=0.9)
            for kk in ["whiskers", "caps", "medians"]:
                for l in bp[kk]:
                    l.set(color=INK, linewidth=0.6)
            ax.scatter(x + np.random.default_rng(0).uniform(-0.2, 0.2, len(v)), v, s=4, c=INK, alpha=0.5, linewidths=0, zorder=3)
        if min(len(data[0]), len(data[1])) >= 3:
            p = stats.mannwhitneyu(data[0], data[1]).pvalue
            ax.text(k * 3 + 0.5, ax.get_ylim()[1], f"p = {p:.3f}", ha="center", va="bottom", fontsize=6)
        k += 1
    ax.set_xticks([0.5, 3.5]); ax.set_xticklabels(["Putamen", "Caudate"])
    ax.set_title(title, fontsize=8, loc="left", pad=10); ax.set_ylabel(ylab, fontsize=7)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)


def main():
    apply_style()
    obs = load_cell_obs()
    cnt = pd.crosstab(obs["unit"], obs["population"])
    cnt = cnt[cnt.sum(axis=1) >= 500]
    frac = cnt.div(cnt.sum(axis=1), axis=0)
    um = obs.drop_duplicates("unit").set_index("unit")[["Region", "Condition"]].rename(columns={"Region": "region", "Condition": "condition"})
    sn = frac.join(um)
    xf = pd.read_csv(IN / "xenium_vascular_immune_fractions.csv")
    xf["Vessel"] = xf["Endothelial"] + xf["Pericytes"]
    xd = pd.read_csv(IN / "xenium_distance_to_vessel_by_replicate.csv")
    xr = pd.read_csv(IN / "xenium_state_vs_homeostatic_distance.csv")
    USE_MAST = (IN / "mast_de_summary.csv").exists()
    P = "mast_" if USE_MAST else ""
    ds = pd.read_csv(IN / (P + "de_summary.csv")).rename(columns={"n_deg_fdr05": "n_deg_padj05"}) if USE_MAST else pd.read_csv(IN / "de_summary.csv")

    fig = plt.figure(figsize=(11.5, 14))
    gs = GridSpec(4, 12, figure=fig, hspace=0.75, wspace=2.6, left=0.07, right=0.97, top=0.96, bottom=0.07)
    # A
    for k, (pop, title) in enumerate([("Vascular", "Vascular cells"), ("Fibroblasts", "Fibroblasts"), ("PM", "Perivascular macrophages"), ("Lymphocytes", "Lymphocytes")]):
        ax = fig.add_subplot(gs[0, k * 3:(k + 1) * 3])
        box_pd_ctrl(ax, sn, pop, title, "Fraction of nuclei")
        if k == 0:
            letter(ax, "A")
    # B
    for k, (col, title) in enumerate([("Vessel", "Endothelial cells + pericytes"), ("Macrophages", "Macrophages"), ("Lymphocytes", "Lymphocytes")]):
        ax = fig.add_subplot(gs[1, k * 4:(k + 1) * 4])
        box_pd_ctrl(ax, xf, col, title, "Fraction of cells (Xenium)")
        if k == 0:
            letter(ax, "B")
    # D
    for k, nm in enumerate(["Macrophages", "Lymphocytes"]):
        ax = fig.add_subplot(gs[2, k * 3:(k + 1) * 3])
        box_pd_ctrl(ax, xd[xd["population"] == nm], "frac_perivascular", f"{nm} within 20 µm\nof a vessel", "Fraction")
        if k == 0:
            letter(ax, "D")
    # C
    axC = fig.add_subplot(gs[2, 8:12]); letter(axC, "C", x=-0.25)
    order = [("Astrocytes", "A0"), ("Astrocytes", "AR1"), ("Astrocytes", "AR2"), ("Microglia", "MH"), ("Microglia", "MH_HSP"), ("Microglia", "M1"), ("Microglia", "DAM")]
    for i, (pop, st) in enumerate(order):
        v = xd[(xd["population"] == pop) & (xd["state"] == st)]["median_um"].dropna()
        axC.boxplot([v], positions=[i], widths=0.6, vert=False, showfliers=False, patch_artist=True,
                    boxprops=dict(facecolor=SUBTYPE_COLORS[st], edgecolor=INK, linewidth=0.6),
                    medianprops=dict(color=INK, linewidth=0.8), whiskerprops=dict(color=INK, linewidth=0.6), capprops=dict(color=INK, linewidth=0.6))
        r = xr[(xr["population"] == pop) & (xr["state"] == st)]
        if len(r):
            axC.text(1.02, i, f"q={r['q_bh'].iloc[0]:.3f}", transform=axC.get_yaxis_transform(), fontsize=5.5, va="center")
    axC.set_yticks(range(len(order))); axC.set_yticklabels([o[1] for o in order]); axC.invert_yaxis()
    axC.set_xlabel("Median distance to nearest vessel cell (µm)", fontsize=7)
    for s in ["top", "right"]:
        axC.spines[s].set_visible(False)
    # E
    axE = fig.add_subplot(gs[3, 0:4]); letter(axE, "E", x=-0.25)
    ok = ds[(ds["region"] == "combined")] if USE_MAST else ds[(ds["region"] == "combined") & (ds["status"] == "ok")]
    cts = ["Vascular", "Endothelial", "Pericytes", "Fibroblasts", "PM"]
    comps = [("PD_vs_Control", "PD vs control", CONDITION_COLORS["PD"]), ("UPR_vs_Other", "UPR-high vs other", "#429d78"), ("Reactive_vs_Other", "Reactive vs other", "#ae54a0")]
    w = 0.26
    for j, (comp, lab, col) in enumerate(comps):
        vals = [ok[(ok["celltype"] == c) & (ok["comparison"] == comp)]["n_deg_padj05"].sum() for c in cts]
        axE.bar(np.arange(len(cts)) + (j - 1) * w, vals, width=w, color=col, label=lab)
    axE.set_xticks(range(len(cts))); axE.set_xticklabels(cts, rotation=30, ha="right")
    axE.set_ylabel(("MAST" if USE_MAST else "DESeq2") + ": DEGs (FDR < 0.05, regions combined)", fontsize=7); axE.legend(fontsize=6, frameon=False)
    for s in ["top", "right"]:
        axE.spines[s].set_visible(False)
    # F
    axF = fig.add_subplot(gs[3, 5:9]); letter(axF, "F", x=-0.35)
    cols, mats, sigs = [], [], []
    for ct in ["Vascular", "Endothelial", "Pericytes", "Fibroblasts", "PM"]:
        for comp, short in [("UPR_vs_Other", "UPR"), ("Reactive_vs_Other", "Reactive")]:
            f = IN / f"{P}gsea_{ct}_{comp}.csv"
            if f.exists():
                g = pd.read_csv(f)
                g = g[g["library"] == "MSigDB_Hallmark_2020"].set_index("Term")
                cols.append(f"{ct} {short}")
                mats.append(g["NES"]); sigs.append(g["FDR q-val"])
    if mats:
        M, S = pd.concat(mats, axis=1, keys=cols), pd.concat(sigs, axis=1, keys=cols)
        keep = (S < 0.05).any(axis=1)
        M = M[keep]; S = S[keep]
        M = M.loc[M.abs().max(axis=1).sort_values(ascending=False).index[:22]]
        M = M.loc[M.mean(axis=1).sort_values().index]
        qm = heatmap(axF, M.values, cmap=CMAP_DIV, vmin=-3, vmax=3)
        axF.set_xticks(range(M.shape[1])); axF.set_xticklabels(M.columns, rotation=60, ha="right", fontsize=6)
        axF.set_yticks(range(M.shape[0])); axF.set_yticklabels(M.index, fontsize=6)
        for i, t in enumerate(M.index):
            for j, c in enumerate(M.columns):
                if S.loc[t, c] < 0.05:
                    axF.text(j, i, "•", ha="center", va="center", fontsize=7)
        fig.colorbar(qm, ax=axF, fraction=0.04, pad=0.03).set_label("NES (• FDR < 0.05)", fontsize=7)
    # G
    axG = fig.add_subplot(gs[3, 10:12]); letter(axG, "G", x=-0.6)
    z = pd.read_csv(IN / (P + ("stouffer_z.csv" if USE_MAST else "de_stouffer_z.csv")), index_col=0)
    dg = pd.read_csv(RESULTS / "30_astro_microglia_unbiased" / "donor_group_stouffer_z.csv", index_col=0)
    rows = [c for c in ["Vascular", "Endothelial", "Pericytes", "Fibroblasts", "PM"]]
    colsG = ["astro__UPR_vs_Other", "micro__UPR_vs_Other", "astro__Reactive_vs_Other", "micro__Reactive_vs_Other"]
    R = np.full((len(rows), 4), np.nan)
    for i, r in enumerate(rows):
        for j, c in enumerate(colsG):
            comp = c.split("__")[1]
            key = f"{r}__{comp}"
            if key in z:
                a, b = z[key].dropna(), dg[c].dropna()
                gi = a.index.intersection(b.index)
                R[i, j] = stats.spearmanr(a[gi], b[gi])[0]
    q = heatmap(axG, R, cmap=CMAP_DIV, vmin=-0.5, vmax=0.5)
    axG.set_xticks(range(4)); axG.set_xticklabels(["Astro UPR", "Micro UPR", "Astro React.", "Micro React."], rotation=60, ha="right", fontsize=6)
    axG.set_yticks(range(len(rows))); axG.set_yticklabels(rows, fontsize=6)
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            if not np.isnan(R[i, j]):
                axG.text(j, i, f"{R[i, j]:.2f}", ha="center", va="center", fontsize=6, color="white" if abs(R[i, j]) > 0.33 else INK)
    fig.colorbar(q, ax=axG, fraction=0.06, pad=0.04).set_label("Spearman ρ", fontsize=7)
    save_figure(fig, FIG / "Response_Figure_26_vascular_immune")
    save_figure(fig, RESP / "Response_Figure_26_vascular_immune")
    plt.close(fig)


if __name__ == "__main__":
    main()
