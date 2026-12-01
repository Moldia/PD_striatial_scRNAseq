"""31c. Response Figure 25 (R1.16): expanded cell-cell communication analysis.

A-C  number of high-confidence interactions (LIANA specificity and magnitude rank < 0.05) between the nine cell populations,
     PD, control and the difference (equal cell caps per subpopulation).
D-F  the same for the PD-associated states and their neighbours in UPR-high, Reactive and other donors (subpopulation level).
G    interactions between AR2 and M1 with the correct rank direction (lower rank = more specific), compared with the
     interactions shown in the previous version of Extended Data Fig. 7.
H    donor-level re-scoring (per donor x region unit, 31b): interactions that differ between donor groups.
Inputs: results/31_cell_communication/*  (31a, 31b), results/03_classification, Glia_OBS (population of each subpopulation)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, load_cell_obs  # noqa: E402
from style import apply_style, save_figure, heatmap, SUBTYPE_COLORS, POPULATION_COLORS, CMAP_DIV, CMAP_SEQ, INK, MUTED, GROUP_COLORS  # noqa: E402

IN = RESULTS / "31_cell_communication"
FIG = FIGURES / "31_cell_communication"
RESP = FIGURES / "response_figures"
SPEC, MAG = 0.05, 0.05
POPS = ["Astrocytes", "Microglia", "PM", "Oligodendrocytes", "OPCs", "Vascular", "Fibroblasts", "EpCs", "Lymphocytes"]
KEY_STATES = ["A0", "AR1", "AR2", "MH", "MH_HSP", "M1", "DAM", "PM", "PDAO-1", "PDAO-2", "PDAO-3", "PDAOPCs", "Endothelial", "Pericytes", "Fibroblasts"]
ORIGINAL_PAIRS = [("C3", "CD81"), ("HMGB1", "TLR4"), ("APOE", "ABCA1"), ("PSAP", "LRP1"), ("PSAP", "SORT1"), ("SEMA4D", "PLXNB1"), ("CNTN1", "NOTCH1")]


def letter(ax, s, x=-0.25, y=1.08):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")


def sig(d):
    return d[(d["specificity_rank"] < SPEC) & (d["magnitude_rank"] < MAG)]


def count_matrix(d, mapping, rows, cols):
    s = sig(d).copy()
    s["sp"], s["tp"] = s["source"].map(mapping), s["target"].map(mapping)
    return pd.crosstab(s["sp"], s["tp"]).reindex(index=rows, columns=cols, fill_value=0)


def draw_counts(ax, M, title, cmap=CMAP_SEQ, vmin=None, vmax=None, fs=6, rot=60):
    qm = heatmap(ax, M.values, cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=rot, ha="right", fontsize=fs)
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=fs)
    top = np.nanmax(np.abs(M.values)) if M.size else 1
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            if v != 0:
                ax.text(j, i, f"{int(v)}", ha="center", va="center", fontsize=5.5, color="white" if abs(v) > 0.55 * top else INK)
    ax.set_title(title, fontsize=8, loc="left")
    ax.set_xlabel("Receiver", fontsize=7); ax.set_ylabel("Sender", fontsize=7)
    return qm


def main():
    apply_style()
    obs = load_cell_obs()
    mapping = obs.drop_duplicates("subpopulations").set_index("subpopulations")["population"].to_dict()
    runs = {r: pd.read_csv(IN / f"liana_{r}.csv.gz") for r in ["PD", "Control", "group_UPR", "group_Reactive", "group_Other"]}
    allf = IN / "liana_all.csv.gz"
    if allf.exists():
        runs["all"] = pd.read_csv(allf)

    fig = plt.figure(figsize=(11.5, 11.5))
    gs = GridSpec(3, 12, figure=fig, hspace=0.7, wspace=3.4, left=0.08, right=0.97, top=0.95, bottom=0.07)
    mats = {r: count_matrix(runs[r], mapping, POPS, POPS) for r in ["PD", "Control"]}
    vmax = max(m.values.max() for m in mats.values())
    for k, (r, t) in enumerate([("PD", "PD donors"), ("Control", "Control donors")]):
        ax = fig.add_subplot(gs[0, k * 4:(k + 1) * 4]); qm = draw_counts(ax, mats[r], f"High-confidence interactions, {t}", vmin=0, vmax=vmax)
        if k == 0:
            letter(ax, "A")
    ax = fig.add_subplot(gs[0, 8:12]); letter(ax, "C")
    diff = mats["PD"] - mats["Control"]
    draw_counts(ax, diff, "PD − control (difference in count)", cmap=CMAP_DIV, vmin=-np.abs(diff.values).max(), vmax=np.abs(diff.values).max())
    ax.set_title("PD − control (difference in count)", fontsize=8, loc="left")
    # panel B label sits on the control map
    fig.axes[1].text(-0.25, 1.08, "B", transform=fig.axes[1].transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")

    # D-F key states per donor group
    mats2 = {}
    for r in ["group_UPR", "group_Reactive", "group_Other"]:
        s = sig(runs[r]).copy()
        mats2[r] = pd.crosstab(s["source"], s["target"]).reindex(index=KEY_STATES, columns=KEY_STATES, fill_value=0)
    v2 = max(m.values.max() for m in mats2.values())
    for k, (r, t) in enumerate([("group_UPR", "UPR-high donors"), ("group_Reactive", "Reactive donors"), ("group_Other", "Other donors")]):
        ax = fig.add_subplot(gs[1, k * 4:(k + 1) * 4])
        draw_counts(ax, mats2[r], f"Interactions between key states, {t}", vmin=0, vmax=v2, fs=5.5)
        if k == 0:
            letter(ax, "D")
        else:
            letter(ax, "EF"[k - 1])

    # G: AR2 <-> M1 with the correct rank direction
    axG = fig.add_subplot(gs[2, 0:6]); letter(axG, "G", x=-0.45)
    base = runs["PD"]
    pair = base[((base["source"] == "AR2") & (base["target"] == "M1")) | ((base["source"] == "M1") & (base["target"] == "AR2"))].copy()
    pair["lr"] = pair["ligand_complex"] + " → " + pair["receptor_complex"]
    pair["dir"] = pair["source"] + " → " + pair["target"]
    top = pair[(pair["specificity_rank"] < 0.1) & (pair["magnitude_rank"] < 0.2)].sort_values("specificity_rank").head(9)
    orig = pair[pair.apply(lambda r: (r["ligand_complex"], r["receptor_complex"]) in ORIGINAL_PAIRS, axis=1)].copy()
    orig = orig.sort_values("specificity_rank").drop_duplicates(["ligand_complex", "receptor_complex"]).head(7)
    top["set"], orig["set"] = "High-confidence (specificity < 0.1, magnitude < 0.2)", "Shown in the previous Extended Data Fig. 7"
    D = pd.concat([top, orig]).drop_duplicates(["source", "target", "ligand_complex", "receptor_complex"])
    D["y"] = np.arange(len(D))[::-1]
    sc_ = axG.scatter(D["specificity_rank"], D["y"], s=18 + 60 * (1 - D["magnitude_rank"]), c=D["lrscore"], cmap="viridis", vmin=0.8, vmax=1.0,
                      edgecolors=INK, linewidths=0.4, zorder=3)
    axG.axvline(0.05, color=MUTED, lw=0.6, ls="--")
    axG.set_yticks(D["y"]); axG.set_yticklabels([f"{r['lr']}  ({r['dir']})" for _, r in D.iterrows()], fontsize=6)
    for _, r in D.iterrows():
        if r["set"].startswith("Shown"):
            axG.get_yticklabels()[int(len(D) - 1 - r["y"])].set_color("#B2182B")
    axG.set_xlabel("LIANA specificity rank (lower = more specific)", fontsize=7)
    axG.set_title("AR2 ↔ M1 interactions (red: pairs of the previous version)", fontsize=8, loc="left")
    cb = fig.colorbar(sc_, ax=axG, fraction=0.04, pad=0.03); cb.set_label("LR score", fontsize=7)
    for s in ["top", "right"]:
        axG.spines[s].set_visible(False)

    # H: donor-level re-scoring
    axH = fig.add_subplot(gs[2, 7:12]); letter(axH, "H", x=-0.3)
    rows = []
    for c, lab, col in [("PD_vs_Control", "PD vs control", CONDITION_COL), ("UPR_vs_Other", "UPR-high vs other", GROUP_COLORS["UPR"]), ("Reactive_vs_Other", "Reactive vs other", GROUP_COLORS["Reactive"])]:
        d = pd.read_csv(IN / f"differential_{c}.csv.gz")
        rows.append((lab, col, int(d["differential"].sum() if "differential" in d else 0), len(d), int((d["differential"] & (d["z_comb"] > 0)).sum()), int((d["differential"] & (d["z_comb"] < 0)).sum())))
    x = np.arange(len(rows))
    axH.bar(x - 0.18, [r[4] for r in rows], width=0.34, color=[r[1] for r in rows], label="higher in first group")
    axH.bar(x + 0.18, [r[5] for r in rows], width=0.34, color=[r[1] for r in rows], alpha=0.45, label="lower in first group")
    axH.set_xticks(x); axH.set_xticklabels([f"{r[0]}\n({r[3]} tested)" for r in rows], fontsize=7)
    axH.set_ylabel("Interactions with q < 0.05\n(both regions, same direction)", fontsize=7)
    axH.legend(handles=[], fontsize=6, frameon=False, title="solid: higher in first group\nlight: lower in first group", title_fontsize=6, loc="upper left")
    axH.set_title("Donor-level re-scoring of the prioritised interactions", fontsize=8, loc="left")
    for s in ["top", "right"]:
        axH.spines[s].set_visible(False)
    save_figure(fig, FIG / "Response_Figure_25_cell_communication")
    save_figure(fig, RESP / "Response_Figure_25_cell_communication")
    plt.close(fig)


CONDITION_COL = "#ffd652"

if __name__ == "__main__":
    main()
