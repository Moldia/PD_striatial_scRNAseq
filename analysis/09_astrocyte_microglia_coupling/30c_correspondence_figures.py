"""30c. Response Figures 23 and 24 (R1.15): unbiased astrocyte-microglia correspondence, gene level and pathway level.

Response Figure 23 : ranked-list comparison (correlation matrices, top-gene overlap, RRHO, program-level donor-group contrasts)
Response Figure 24 : pre-ranked GSEA of the same rankings (GO biological process, Reactome, KEGG, MSigDB Hallmark)
Inputs: results/30_astro_microglia_unbiased/*  (scripts 30a, 30b)
"""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES  # noqa: E402
from style import apply_style, save_figure, heatmap, SUBTYPE_COLORS, CMAP_DIV, CMAP_SEQ, INK, MUTED, GROUP_COLORS  # noqa: E402

IN = RESULTS / "30_astro_microglia_unbiased"
FIG = FIGURES / "30_astro_microglia_unbiased"
RESP = FIGURES / "response_figures"
KEY = [("AR1", "MH_HSP"), ("AR2", "M1"), ("AR1", "M1"), ("AR2", "MH_HSP")]
ASTRO = ["AR1", "AR2", "ARPs", "SVZCs", "WMAs"]
MICRO = ["MH_HSP", "M1", "DAM"]
LABEL_GENES = {"AR1": ["HSPA1A", "HSPA1B", "DNAJB1", "HSPH1", "HSP90AA1", "CRYAB", "BAG3", "HSPA4L"],
               "AR2": ["CHI3L1", "SOD2", "FN1", "CEBPD", "IRF1", "ANGPTL4", "HILPDA", "APOE"]}


def letter(ax, s, x=-0.14, y=1.06):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")


def corr_heatmap(ax, df, rows, cols, title, vmax=0.5):
    M = df.pivot(index="astro", columns="micro", values="spearman").reindex(index=rows, columns=cols)
    qm = heatmap(ax, M.values, cmap=CMAP_DIV, vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7, color="white" if abs(v) > 0.33 else INK)
    ax.set_title(title, fontsize=8, loc="left")
    ax.set_xlabel("Microglia"); ax.set_ylabel("Astrocytes")
    return qm


def fig23():
    corr = pd.read_csv(IN / "correlation_matrices.csv")
    top = pd.read_csv(IN / "topN_overlap.csv")
    rrho = pd.read_csv(IN / "rrho_summary.csv")
    rl = pd.read_csv(IN / "state_rank_lists.csv.gz")
    rl["ref2"] = rl["reference"].replace({"A0": "homeostatic", "MH": "homeostatic"})
    dgz = pd.read_csv(IN / "donor_group_stouffer_z.csv", index_col=0)
    fig = plt.figure(figsize=(11.5, 10.5))
    gs = GridSpec(3, 12, figure=fig, hspace=0.62, wspace=1.6, left=0.06, right=0.97, top=0.95, bottom=0.08)

    # A, B: correlation matrices
    axA = fig.add_subplot(gs[0, 0:3]); letter(axA, "A")
    cw = corr[(corr["method"] == "wilcoxon") & (corr["reference"] == "homeostatic")]
    qm = corr_heatmap(axA, cw, ASTRO, MICRO, "Each state against its homeostatic state\n(A0 or MH)")
    axB = fig.add_subplot(gs[0, 3:7]); letter(axB, "B")
    cr = corr[(corr["method"] == "wilcoxon") & (corr["reference"] == "rest")]
    corr_heatmap(axB, cr, ["A0"] + ASTRO, ["MH"] + MICRO, "Each state against all the other states\nof its cell type")
    fig.colorbar(qm, ax=axB, fraction=0.05, pad=0.03).set_label("Spearman ρ of the ranked genes", fontsize=7)

    # C: top-200 overlap, -log10 q
    axC = fig.add_subplot(gs[0, 8:12]); letter(axC, "C", x=-0.2)
    t = top[(top["method"] == "wilcoxon") & (top["reference"] == "homeostatic") & (top["direction"] == "up")]
    P = t.pivot(index="astro", columns="micro", values="overlap").reindex(index=ASTRO, columns=MICRO)
    Q = t.pivot(index="astro", columns="micro", values="q").reindex(index=ASTRO, columns=MICRO)
    expected = t["expected"].iloc[0]
    q2 = heatmap(axC, P.values / expected, cmap=CMAP_SEQ, vmin=0, vmax=np.nanmax(P.values / expected))
    axC.set_xticks(range(3)); axC.set_xticklabels(MICRO, rotation=45, ha="right")
    axC.set_yticks(range(len(ASTRO))); axC.set_yticklabels(ASTRO)
    for i in range(P.shape[0]):
        for j in range(P.shape[1]):
            axC.text(j, i, f"{int(P.values[i, j])}" + ("*" if Q.values[i, j] < 0.05 else ""), ha="center", va="center", fontsize=7,
                     color="white" if P.values[i, j] / expected > 0.6 * np.nanmax(P.values / expected) else INK)
    axC.set_title(f"Top {200} up-regulated genes in common\n(expected by chance: {expected:.1f}; * q < 0.05)", fontsize=8, loc="left")
    axC.set_xlabel("Microglia"); axC.set_ylabel("Astrocytes")
    c2 = fig.colorbar(q2, ax=axC, fraction=0.05, pad=0.04); c2.set_label("fold over chance", fontsize=7)

    # D: RRHO for the key pairs
    for k, (sa, sm) in enumerate(KEY):
        ax = fig.add_subplot(gs[1, k * 3:(k + 1) * 3])
        d = np.load(IN / f"rrho_{sa}_{sm}.npz")
        g = d["up_up"]
        im = ax.pcolormesh(g.T, cmap="viridis", vmin=0, vmax=max(60, np.nanmax(g)), shading="flat", rasterized=True)
        row = rrho[(rrho["astro"] == sa) & (rrho["micro"] == sm)].iloc[0]
        ax.set_title(f"{sa} × {sm}\nmax −log10 p: up-up {row['max_up-up']:.0f}, down-down {row['max_down-down']:.0f},\nup-down {row['max_up-down']:.1f}", fontsize=7, loc="left")
        ax.set_xlabel(f"{sa} genes, most up → down", fontsize=7); ax.set_ylabel(f"{sm} genes, most up → down", fontsize=7)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal")
        if k == 0:
            letter(ax, "D")
        if k == 3:
            cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.1); cb.set_label("−log10 p (RRHO, up-up quadrant)", fontsize=7)

    # E: scatter AR1 vs MH_HSP, AR2 vs M1 (Wilcoxon z against homeostatic state)
    W = rl[(rl["method"] == "wilcoxon") & (rl["ref2"] == "homeostatic")].pivot_table(index="gene", columns=["celltype", "state"], values="score")
    for k, (sa, sm) in enumerate([("AR1", "MH_HSP"), ("AR2", "M1")]):
        ax = fig.add_subplot(gs[2, k * 3:(k + 1) * 3])
        x, y = W[("Astrocytes", sa)], W[("Microglia", sm)]
        ok = x.notna() & y.notna()
        ax.scatter(x[ok], y[ok], s=2, c="#9a9a9a", alpha=0.35, linewidths=0, rasterized=True)
        ax.axhline(0, c="#dddddd", lw=0.6, zorder=0); ax.axvline(0, c="#dddddd", lw=0.6, zorder=0)
        rho = stats.spearmanr(x[ok], y[ok])[0]
        for gname in LABEL_GENES[sa]:
            if gname in x.index and ok[gname]:
                ax.scatter(x[gname], y[gname], s=9, c=SUBTYPE_COLORS[sa], edgecolors=INK, linewidths=0.4, zorder=3)
                ax.annotate(gname, (x[gname], y[gname]), fontsize=6, xytext=(2, 2), textcoords="offset points", style="italic")
        ax.set_xlabel(f"{sa} vs A0, Wilcoxon z"); ax.set_ylabel(f"{sm} vs MH, Wilcoxon z")
        ax.set_title(f"ρ = {rho:.2f} over {ok.sum():,} genes", fontsize=8, loc="left")
        letter(ax, "E" if k == 0 else "", x=-0.2)

    # F: program-level correlation matrix; G: scatter UPR and Reactive
    axF = fig.add_subplot(gs[2, 6:8]); letter(axF, "F", x=-0.6)
    comps = ["UPR_vs_Other", "Reactive_vs_Other"]
    M = np.zeros((2, 2))
    for i, ca in enumerate(comps):
        for j, cm in enumerate(comps):
            a, m = dgz[f"astro__{ca}"].dropna(), dgz[f"micro__{cm}"].dropna()
            gi = a.index.intersection(m.index)
            M[i, j] = stats.spearmanr(a[gi], m[gi])[0]
    q3 = heatmap(axF, M, cmap=CMAP_DIV, vmin=-0.5, vmax=0.5)
    names = ["UPR-high", "Reactive"]
    axF.set_xticks([0, 1]); axF.set_xticklabels(names, rotation=45, ha="right"); axF.set_yticks([0, 1]); axF.set_yticklabels(names)
    for i in range(2):
        for j in range(2):
            axF.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=8, color="white" if abs(M[i, j]) > 0.33 else INK)
    axF.set_xlabel("")
    axF.set_title("Donor-level programs\n(rows astrocytes, columns microglia)", fontsize=7, loc="left")
    for k, (comp, col) in enumerate(zip(comps, [GROUP_COLORS["UPR"], GROUP_COLORS["Reactive"]])):
        ax = fig.add_subplot(gs[2, 8 + k * 2:10 + k * 2])
        a, m = dgz[f"astro__{comp}"].dropna(), dgz[f"micro__{comp}"].dropna()
        gi = a.index.intersection(m.index)
        ax.scatter(a[gi], m[gi], s=2, c="#9a9a9a", alpha=0.35, linewidths=0, rasterized=True)
        ax.axhline(0, c="#dddddd", lw=0.6, zorder=0); ax.axvline(0, c="#dddddd", lw=0.6, zorder=0)
        lab = LABEL_GENES["AR1" if k == 0 else "AR2"]
        for gname in lab:
            if gname in gi:
                ax.scatter(a[gname], m[gname], s=9, c=col, edgecolors=INK, linewidths=0.4, zorder=3)
                ax.annotate(gname, (a[gname], m[gname]), fontsize=6, xytext=(2, 2), textcoords="offset points", style="italic")
        ax.set_xlabel("Astrocytes, z"); ax.set_ylabel("Microglia, z")
        ax.set_title(f"{names[k]} vs other donors\nρ = {stats.spearmanr(a[gi], m[gi])[0]:.2f}, {len(gi):,} genes", fontsize=8, loc="left")
        if k == 0:
            letter(ax, "G", x=-0.35)
    save_figure(fig, FIG / "Response_Figure_23_astro_microglia_ranked_gene_lists")
    save_figure(fig, RESP / "Response_Figure_23_astro_microglia_ranked_gene_lists")
    plt.close(fig)


def fig24():
    nes = pd.read_csv(IN / "gsea_nes_matrix_state_vs_homeostatic.csv", index_col=[0, 1])
    conc = pd.read_csv(IN / "gsea_pair_concordance.csv")
    sh = pd.read_csv(IN / "gsea_shared_terms_key_pairs.csv")
    nesd = pd.read_csv(IN / "gsea_nes_matrix_donor_groups.csv", index_col=[0, 1])
    fig = plt.figure(figsize=(11.5, 10.5))
    gs = GridSpec(3, 12, figure=fig, hspace=0.75, wspace=2.0, left=0.06, right=0.97, top=0.95, bottom=0.08)

    # A: Hallmark NES
    axA = fig.add_subplot(gs[0:2, 0:6]); letter(axA, "A", x=-0.3)
    cols = ["Astrocytes:AR1", "Microglia:MH_HSP", "Astrocytes:AR2", "Microglia:M1", "Microglia:DAM"]
    hm = nes.loc["MSigDB_Hallmark_2020", cols]
    gsea = {c: pd.read_csv(IN / f"gsea_{c.split(':')[0]}_{c.split(':')[1]}_vs_homeostatic.csv") for c in cols}
    sig = pd.DataFrame({c: gsea[c][gsea[c]["library"] == "MSigDB_Hallmark_2020"].set_index("Term")["FDR q-val"] for c in cols})
    keep = (sig < 0.05).any(axis=1)
    hm = hm[keep.reindex(hm.index).fillna(False)]
    hm = hm.loc[hm.abs().max(axis=1).sort_values(ascending=False).index[:28]]
    hm = hm.loc[hm.mean(axis=1).sort_values().index]
    qm = heatmap(axA, hm.values, cmap=CMAP_DIV, vmin=-3, vmax=3)
    axA.set_xticks(range(len(cols))); axA.set_xticklabels([c.split(":")[1] for c in cols], rotation=45, ha="right")
    axA.set_yticks(range(len(hm))); axA.set_yticklabels([t.replace(" ", " ") for t in hm.index], fontsize=7)
    for i, term in enumerate(hm.index):
        for j, c in enumerate(cols):
            if sig.loc[term, c] < 0.05:
                axA.text(j, i, "•", ha="center", va="center", fontsize=8, color=INK)
    cb = fig.colorbar(qm, ax=axA, fraction=0.04, pad=0.03); cb.set_label("GSEA NES (• FDR < 0.05)", fontsize=7)
    axA.set_title("MSigDB Hallmark, state against its homeostatic state", fontsize=8, loc="left")

    # B: NES concordance
    axB = fig.add_subplot(gs[0, 7:12]); letter(axB, "B", x=-0.25)
    c = conc[conc["library"] == "all"].pivot(index="astro", columns="micro", values="spearman_nes").reindex(index=ASTRO, columns=MICRO)
    q2 = heatmap(axB, c.values, cmap=CMAP_DIV, vmin=-0.6, vmax=0.6)
    axB.set_xticks(range(3)); axB.set_xticklabels(MICRO, rotation=45, ha="right"); axB.set_yticks(range(len(ASTRO))); axB.set_yticklabels(ASTRO)
    for i in range(c.shape[0]):
        for j in range(c.shape[1]):
            axB.text(j, i, f"{c.values[i, j]:.2f}", ha="center", va="center", fontsize=7, color="white" if abs(c.values[i, j]) > 0.4 else INK)
    axB.set_title("Correlation of NES over all gene sets\n(Hallmark, GO, Reactome, KEGG)", fontsize=8, loc="left")
    fig.colorbar(q2, ax=axB, fraction=0.05, pad=0.04).set_label("Spearman ρ", fontsize=7)

    # C: concordance of significant terms for key pairs
    axC = fig.add_subplot(gs[1, 7:12]); letter(axC, "C", x=-0.25)
    cats = [("shared_up", "Up in both"), ("shared_down", "Down in both"), ("discordant", "Opposite direction"),
            ("only_astro", "Only astrocytes"), ("only_micro", "Only microglia")]
    colors = ["#B2182B", "#2166AC", "#7b3294", "#E0A458", "#8fb8de"]
    pairs = [f"{a}/{m}" for a, m in KEY]
    bottom = np.zeros(len(KEY))
    for (col, lab), colr in zip(cats, colors):
        vals = np.array([sh[(sh["astro"] == a) & (sh["micro"] == m)][col].sum() for a, m in KEY], float)
        axC.bar(range(len(KEY)), vals, bottom=bottom, color=colr, label=lab, width=0.7)
        bottom += vals
    axC.set_xticks(range(len(KEY))); axC.set_xticklabels(pairs, rotation=30, ha="right")
    axC.set_ylabel("Gene sets, FDR < 0.05"); axC.legend(fontsize=6, frameon=False, loc="upper right")
    axC.set_title("Significant gene sets, astrocyte state / microglia state", fontsize=8, loc="left")
    for s in ["top", "right"]:
        axC.spines[s].set_visible(False)

    # D, E: top shared terms for AR1/MH_HSP and AR2/M1
    for k, (sa, sm) in enumerate([("AR1", "MH_HSP"), ("AR2", "M1")]):
        ax = fig.add_subplot(gs[2, 2:6] if k == 0 else gs[2, 8:12]); letter(ax, "DE"[k], x=-1.1)
        d = sh[(sh["astro"] == sa) & (sh["micro"] == sm) & sh["shared_up"] & sh["library"].isin(["GO_Biological_Process_2023", "Reactome_Pathways_2024", "KEGG_2021_Human"])].copy()
        d["m"] = d[["NES_astro", "NES_micro"]].min(axis=1)
        d = d.sort_values("m", ascending=False).head(9).iloc[::-1]
        y = np.arange(len(d))
        ax.barh(y + 0.2, d["NES_astro"], height=0.38, color=SUBTYPE_COLORS[sa], label=sa)
        ax.barh(y - 0.2, d["NES_micro"], height=0.38, color=SUBTYPE_COLORS[sm], label=sm, edgecolor="#bbbbbb", linewidth=0.4)
        ax.set_yticks(y); ax.set_yticklabels([(t if len(t) <= 40 else t[:38] + "…") for t in d["Term"]], fontsize=5.5)
        ax.set_xlabel("NES"); ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
        ax.set_title(f"Gene sets up in both {sa} and {sm}", fontsize=8, loc="left")
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
    save_figure(fig, FIG / "Response_Figure_24_astro_microglia_pathways")
    save_figure(fig, RESP / "Response_Figure_24_astro_microglia_pathways")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    FIG.mkdir(parents=True, exist_ok=True)
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "23"):
        fig23()
    if which in ("all", "24"):
        fig24()
