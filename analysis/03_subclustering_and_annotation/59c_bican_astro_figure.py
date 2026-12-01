"""Reviewer 1, comment 11 (extension): figure comparing our astrocyte subpopulations with the BICAN human basal ganglia
astrocytes (Fu et al. 2026, Cell; HMBA consensus taxonomy). Inputs from 59b.

 a BICAN human astrocyte clusters (>= 100 nuclei): dissected region of origin (fraction of nuclei) and the reconstructed
   anatomical subgroup (striatal grey matter, extra-striatal grey matter, white matter, ImAstro);
 b label transfer from the BICAN dorsal-striatum clusters to our nuclei, summed by subgroup (fraction of each
   subpopulation);
 c label transfer from the BICAN clusters of dorsal striatum (caudate and putamen dissections) to our nuclei;
 d our subpopulation signatures (top 50 markers) scored in the BICAN subgroups (z across subgroups);
 e BICAN subgroup signatures scored in our subpopulations (z across subpopulations).
Outputs figures/59_bican_astro/F59_bican_astro_benchmark.{pdf,png}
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
from style import apply_style, save_figure, CMAP_SEQ, CMAP_DIV, INK, heatmap

IN = RESULTS / "59_bican_astro"; FIG = FIGURES / "59_bican_astro"; FIG.mkdir(parents=True, exist_ok=True)
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
OURS = ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"]
SUBGROUPS = ["STR-GM", "extra-STR-GM", "WM", "ImAstro"]
REGION_GROUPS = [("Dorsal striatum", ["caudate", "putamen"]), ("Nucleus accumbens", ["accumbens"]),
                 ("Globus pallidus / VeP", ["pallid"]), ("STN / SN / VTA", ["subthalamic", "nigra", "tegmental"]),
                 ("Other / unspecified", [""])]


def region_group(r):
    r = r.lower()
    for name, keys in REGION_GROUPS:
        if any(k in r for k in keys):
            return name
    return "Other / unspecified"


def annotate(ax, M, fmt="{:.2f}", thr=0.5):
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                ax.text(j, i, fmt.format(M[i, j]), ha="center", va="center", fontsize=5.5, color="white" if abs(M[i, j]) > thr else INK)


def main():
    feats = pd.read_csv(IN / "bican_cluster_subgroups.csv", index_col=0)
    cr = pd.read_csv(IN / "bican_cluster_by_region.csv", header=[0], index_col=[0, 1])
    tr = pd.read_csv(IN / "bican_label_transfer.csv")
    sg = pd.read_csv(IN / "bican_signature_correspondence.csv")
    mk = {k: [g for g in v if isinstance(g, str)] for k, v in pd.read_csv(IN / "bican_markers_subgroup.csv").to_dict("list").items()}

    feats_all = feats.copy()
    feats = feats[feats.n >= 100]
    feats["order"] = feats.subgroup.map({s: i for i, s in enumerate(SUBGROUPS)})
    feats = feats.sort_values(["order", "frac_striatal"], ascending=[True, False])
    cr = cr.droplevel(1)
    reg = cr.T.groupby(cr.columns.map(region_group)).sum().T
    reg = reg.div(reg.sum(1), axis=0).reindex(index=feats.index, columns=[n for n, _ in REGION_GROUPS]).fillna(0)

    fig = plt.figure(figsize=(17, 14))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 0.8, 1.6], height_ratios=[1.3, 1], hspace=0.55, wspace=0.6)
    # a
    ax = fig.add_subplot(gs[:, 0])
    im = heatmap(ax, reg.values, cmap=CMAP_SEQ, vmin=0, vmax=1)
    annotate(ax, reg.values)
    ax.set_yticks(range(len(reg)), [f"{c}  [{feats.loc[c, 'subgroup']}]  n={int(feats.loc[c, 'n']):,}" for c in reg.index], fontsize=6)
    ax.set_xticks(range(reg.shape[1]), reg.columns, rotation=40, ha="right", fontsize=6.5)
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="fraction of nuclei")
    ax.set_title("a  BICAN human astrocyte clusters:\nregion of dissection and anatomical subgroup", fontsize=8.5, loc="left")
    # b
    ax = fig.add_subplot(gs[0, 1])
    # cluster-level transfer (dorsal-striatum reference) summed by subgroup; a classifier trained directly on the four
    # subgroups is dominated by the small, heterogeneous ImAstro group (top markers DOCK8, APBB1IP) and is not shown
    p = pd.read_csv(IN / "bican_transfer_per_nucleus_cluster_dorsal_striatum.csv.gz", index_col=0)
    p["subgroup"] = feats_all.loc[p.pred, "subgroup"].values
    t = pd.crosstab(p["sub"], p.subgroup, normalize="index").reindex(index=OURS, columns=SUBGROUPS).fillna(0)
    im = heatmap(ax, t.values, cmap=CMAP_SEQ, vmin=0, vmax=1); annotate(ax, t.values)
    ax.set_yticks(range(len(OURS)), OURS)
    ax.set_xticks(range(t.shape[1]), [f"{c} ({', '.join(mk.get(c, [])[:3])})" for c in t.columns], rotation=40, ha="right", fontsize=6)
    fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02)
    ax.set_title("b  Label transfer from the BICAN dorsal-\nstriatum clusters, summed by subgroup", fontsize=8.5, loc="left")
    # c
    ax = fig.add_subplot(gs[0, 2])
    t = tr[tr.level == "cluster_dorsal_striatum"].pivot(index="subpopulation", columns="ref_label", values="fraction").reindex(index=OURS).fillna(0)
    t = t[[c for c in feats.index if c in t.columns]]
    im = heatmap(ax, t.values, cmap=CMAP_SEQ, vmin=0, vmax=1); annotate(ax, t.values)
    ax.set_yticks(range(len(OURS)), OURS)
    ax.set_xticks(range(t.shape[1]), [f"{c} [{feats.loc[c, 'subgroup']}]" for c in t.columns], rotation=45, ha="right", fontsize=6)
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    ax.set_title("c  Label transfer from the BICAN clusters of dorsal striatum (caudate and putamen dissections)", fontsize=8.5, loc="left")
    # d
    ax = fig.add_subplot(gs[1, 1])
    z = sg[(sg.level == "subgroup") & (sg.direction == "our_signature_in_reference")].pivot(index="signature", columns="group", values="z")
    z = z.reindex(index=[c for c in OURS if c in z.index], columns=[s for s in SUBGROUPS if s in z.columns])
    im = heatmap(ax, z.values, cmap=CMAP_DIV, vmin=-2, vmax=2); annotate(ax, z.values, "{:.1f}", 1.5)
    ax.set_yticks(range(z.shape[0]), [f"{c} signature" for c in z.index]); ax.set_xticks(range(z.shape[1]), z.columns, rotation=40, ha="right")
    fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02, label="z")
    ax.set_title("d  Our signatures in the\nBICAN subgroups", fontsize=8.5, loc="left")
    # e
    ax = fig.add_subplot(gs[1, 2])
    z = sg[(sg.level == "subgroup") & (sg.direction == "reference_signature_in_ours")].pivot(index="signature", columns="group", values="z")
    z = z.reindex(index=[s for s in SUBGROUPS if s in z.index], columns=[c for c in OURS if c in z.columns])
    im = heatmap(ax, z.values, cmap=CMAP_DIV, vmin=-2, vmax=2); annotate(ax, z.values, "{:.1f}", 1.5)
    ax.set_yticks(range(z.shape[0]), [f"BICAN {s} signature" for s in z.index]); ax.set_xticks(range(z.shape[1]), z.columns)
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="z across our subpopulations")
    ax.set_title("e  BICAN subgroup signatures (top 50 markers) in our astrocyte subpopulations", fontsize=8.5, loc="left")
    save_figure(fig, FIG / "F59_bican_astro_benchmark")
    print("done", flush=True)


if __name__ == "__main__":
    main()
