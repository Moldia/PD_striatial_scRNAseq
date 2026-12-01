"""Manuscript Fig. 1D redrawn with the LBD Braak stage of the consolidated metadata (v3), in several layouts.

Per cell population: number of subpopulations, number of cells, region split and LBD Braak split, in snRNA-seq
(glial and non-neuronal nuclei, Glia_OBS_1125_v2.csv) and Xenium (the same non-neuronal populations; neurons,
low-quality and missegmented cells left out, so the "All cells" reference is non-neuronal in both technologies). Braak categories: controls (stage 0 or not staged; the control with incidental LB pathology, stage 3,
is kept with the controls and flagged in the legend), PD stage 2-5, PD not staged. The original panel used the legacy
'Braak Stage' column (tau stage for Harvard donors); see CHANGELOG 2026-10-14.
Xenium donors absent from the 56-donor metadata (4 Xenium-only donors) take the 'LBD Braak' of the Xenium obs.
Outputs figures/48_fig1d/F49_fig1d_<variant>.pdf/png and results/48_fig1d/fig1d_tables.csv.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA, load_metadata
from style import apply_style, save_figure, POPULATION_COLORS, CONDITION_COLORS, INK, MUTED, GRID, CMAP_DIV, heatmap

FIGDIR = Path(__file__).resolve().parents[2] / "figures" / "48_fig1d"
OUT = RESULTS / "48_fig1d"; OUT.mkdir(parents=True, exist_ok=True)
XEN_H5AD = DATA / "adata_annotated_modules_domains_with_straital_compartment.h5ad"
XEN_CACHE = Path(__file__).resolve().parents[2] / "scratch" / "xenium_obs_min.parquet"
POPS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs", "Vascular", "PM", "Fibroblasts", "Lymphocytes", "EpCs"]
LABEL = {"PM": "Perivascular macrophages", "EpCs": "Ependymal cells", "Vascular": "Vascular cells",
         "Interneuron": "Interneurons", "Excitatory": "Excitatory neurons", "MSN": "MSNs"}
BRAAK = ["Control", "PD 2", "PD 3", "PD 4", "PD 5", "PD n.s."]
BRAAK_COLORS = {"Control": CONDITION_COLORS["Control"], "PD 2": "#f2f2f2", "PD 3": "#bdbdbd", "PD 4": "#737373",
                "PD 5": "#252525", "PD n.s.": "#ffffff"}
REGIONS = ["Caudate", "Putamen"]
REGION_COLORS = {"Caudate": "#8fb3d9", "Putamen": "#2f5f8f"}


def braak_label(cond, stage):
    if cond == "Control":
        return "Control"
    return "PD n.s." if pd.isna(stage) else f"PD {int(stage)}"


def xenium_obs():
    if XEN_CACHE.exists():
        return pd.read_parquet(XEN_CACHE)
    cols = ["level_2", "level_3", "region", "sample", "LBD Braak", "Disease"]
    with h5py.File(XEN_H5AD) as h:
        d = {}
        for k in cols:
            g = h["obs"][k]
            d[k] = (pd.Categorical.from_codes(g["codes"][:], g["categories"][:].astype(str))
                    if isinstance(g, h5py.Group) else g[:])
    x = pd.DataFrame(d); XEN_CACHE.parent.mkdir(exist_ok=True); x.to_parquet(XEN_CACHE)
    return x


def tables():
    m = load_metadata(); m["Subject ID"] = m["Subject ID"].astype(str)
    meta = m.set_index("Subject ID")[["condition", "lbd_braak"]]
    # snRNA-seq
    o = pd.read_csv(DATA / "Glia_OBS_1125_v2.csv", usecols=["Subject", "Region", "population", "subpopulations"])
    o["Subject"] = o["Subject"].astype(str)
    o = o.join(meta, on="Subject")
    o["braak"] = [braak_label(c, s) for c, s in zip(o.condition, o.lbd_braak)]
    o["pop"], o["sub"], o["reg"] = o["population"], o["subpopulations"], o["Region"]
    # Xenium
    x = xenium_obs()
    x = x[~x["level_2"].astype(str).isin(["Low quality", "Missegmented"])].copy()
    x["pop"] = x["level_2"].astype(str).replace({"Macrophages": "PM"})
    x = x[x["pop"].isin(POPS)].copy()   # non-neuronal populations only
    x["sub"] = x["level_3"].astype(str)
    x["reg"] = x["region"].astype(str).map({"C": "Caudate", "P": "Putamen"})
    x["Subject"] = x["sample"].astype(str)
    own = pd.to_numeric(x["LBD Braak"], errors="coerce")
    cond = x["Subject"].map(meta["condition"]).fillna(x["Disease"].astype(str).str.capitalize().replace({"Pd": "PD"}))
    stage = x["Subject"].map(meta["lbd_braak"]).where(x["Subject"].isin(meta.index), own)
    x["braak"] = [braak_label(c, s) for c, s in zip(cond, stage)]
    rows = []
    for tech, d in [("snRNA-seq", o), ("Xenium", x)]:
        g = d.groupby("pop")
        n = g.size(); nsub = g["sub"].nunique()
        reg = pd.crosstab(d["pop"], d["reg"], normalize="index").reindex(columns=REGIONS, fill_value=0)
        brk = pd.crosstab(d["pop"], d["braak"], normalize="index").reindex(columns=BRAAK, fill_value=0)
        donors = g["Subject"].nunique()
        t = pd.concat([n.rename("n_cells"), nsub.rename("n_sub"), donors.rename("n_donors"),
                       reg.add_prefix("reg_"), brk.add_prefix("braak_")], axis=1)
        t["tech"] = tech
        # whole-dataset reference split (all cells)
        ref = pd.concat([pd.Series(d["reg"].value_counts(normalize=True)).reindex(REGIONS).add_prefix("reg_"),
                         pd.Series(d["braak"].value_counts(normalize=True)).reindex(BRAAK).fillna(0).add_prefix("braak_")])
        ref["n_cells"], ref["tech"] = len(d), tech
        rows += [t.reindex(POPS).reset_index(names="pop"), pd.DataFrame([ref]).assign(pop="All cells")]
    T = pd.concat(rows, ignore_index=True)
    T.to_csv(OUT / "fig1d_tables.csv", index=False)
    return T


def get(T, tech):
    return T[T.tech == tech].set_index("pop")


def popcol(p):
    return POPULATION_COLORS.get(p, "#cccccc")


def stacked_h(ax, y, fr, cols, colors, h=0.72):
    left = np.zeros(len(y))
    for c in cols:
        v = fr[c].fillna(0).values
        ax.barh(y, v, left=left, height=h, color=colors[c.split("_", 1)[1]], edgecolor=INK if "PD n.s." in c else "none",
                linewidth=0.3)
        left += v
    ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "50", "100"])


def tidy(ax, title):
    ax.set_title(title, fontsize=6.5, pad=3)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=5.5, length=2, width=0.5)
    for s in ax.spines.values():
        s.set_linewidth(0.5)


def legend_row(fig, y=-0.02):
    from matplotlib.patches import Patch
    h = [Patch(fc=REGION_COLORS[r], label=r) for r in REGIONS]
    h += [Patch(fc=BRAAK_COLORS[b], ec=INK if b in ("PD n.s.", "PD 2") else "none", lw=0.3,
                label={"PD n.s.": "PD, not staged", "Control": "Control*"}.get(b, b.replace("PD ", "PD, LB Braak ")))
          for b in BRAAK]
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.55, y), ncol=8, fontsize=5.5, frameon=False,
               handlelength=1, columnspacing=1)
    fig.text(0.55, y - 0.105, "*Controls: LB Braak 0 or not staged; one control with incidental LB pathology (stage 3) "
             "is included. Braak: LB Braak stage of the consolidated metadata.", ha="center", fontsize=5, color=MUTED)


def variant_a(T):
    """Original layout: one row per population, seven bar columns (left to right)."""
    s, x = get(T, "snRNA-seq"), get(T, "Xenium")
    y = np.arange(len(POPS))
    fig, axs = plt.subplots(1, 7, figsize=(7.2, 2.2), sharey=True,
                            gridspec_kw=dict(width_ratios=[0.6, 1, 1, 1.4, 1, 1, 1.4], wspace=0.25))
    nsub = s["n_sub"].reindex(POPS).fillna(x["n_sub"].reindex(POPS))
    axs[0].barh(y, nsub, color=[popcol(p) for p in POPS], height=0.72)
    for i, v in enumerate(nsub):
        axs[0].text(v + 0.3, i, f"{int(v)}", va="center", fontsize=5)
    tidy(axs[0], "Sub-\npopulations")
    for ax, d, ttl in [(axs[1], s, "Nuclei"), (axs[4], x, "Cells")]:
        v = d["n_cells"].reindex(POPS)
        ax.barh(y, v.fillna(0), color=[popcol(p) for p in POPS], height=0.72); ax.set_xscale("log"); ax.set_xlim(500, 2e6)
        for i, vv in enumerate(v):
            if pd.notna(vv):
                ax.text(vv * 1.15, i, f"{vv / 1000:,.0f}k" if vv >= 1000 else f"{vv:.0f}", va="center", fontsize=5)
            else:
                ax.text(600, i, "n.a.", va="center", fontsize=5, color=MUTED)
        tidy(ax, ttl)
    for ax, d, ttl in [(axs[2], s, "Region (%)"), (axs[5], x, "Region (%)")]:
        stacked_h(ax, y, d.reindex(POPS), [f"reg_{r}" for r in REGIONS], REGION_COLORS); tidy(ax, ttl)
    for ax, d, ttl in [(axs[3], s, "LB Braak (%)"), (axs[6], x, "LB Braak (%)")]:
        stacked_h(ax, y, d.reindex(POPS), [f"braak_{b}" for b in BRAAK], BRAAK_COLORS); tidy(ax, ttl)
    axs[0].set_yticks(y); axs[0].set_yticklabels([LABEL.get(p, p) for p in POPS]); axs[0].invert_yaxis()
    fig.canvas.draw()
    for a0, a1, lab in [(axs[1], axs[3], "snRNA-seq"), (axs[4], axs[6], "Xenium")]:
        x0, x1, yt = a0.get_position().x0, a1.get_position().x1, a0.get_position().y1 + 0.13
        fig.add_artist(plt.Line2D([x0, x1], [yt, yt], color=INK, lw=0.6, transform=fig.transFigure))
        fig.text((x0 + x1) / 2, yt + 0.015, lab, ha="center", fontsize=7)
    legend_row(fig)
    return fig


def variant_b(T):
    """Transposed: populations on x, metrics as stacked rows; fits a wide, short strip."""
    s, x = get(T, "snRNA-seq"), get(T, "Xenium")
    xx = np.arange(len(POPS))
    fig, axs = plt.subplots(7, 1, figsize=(7.2, 4.2), sharex=True,
                            gridspec_kw=dict(height_ratios=[0.6, 1, 0.55, 0.9, 1, 0.55, 0.9], hspace=0.35))
    nsub = s["n_sub"].reindex(POPS).fillna(x["n_sub"].reindex(POPS))
    axs[0].bar(xx, nsub, color=[popcol(p) for p in POPS], width=0.75)
    for i, v in enumerate(nsub):
        axs[0].text(i, v + 0.3, f"{int(v)}", ha="center", fontsize=5)
    axs[0].set_ylabel("Subpop.", fontsize=5.5)
    for ax, d, lab in [(axs[1], s, "snRNA-seq\nnuclei"), (axs[4], x, "Xenium\ncells")]:
        v = d["n_cells"].reindex(POPS)
        ax.bar(xx, v.fillna(0), color=[popcol(p) for p in POPS], width=0.75); ax.set_yscale("log"); ax.set_ylim(500, 3e6)
        for i, vv in enumerate(v):
            ax.text(i, (vv * 1.2) if pd.notna(vv) else 700, f"{vv / 1000:,.0f}k" if pd.notna(vv) else "n.a.",
                    ha="center", fontsize=5, color=INK if pd.notna(vv) else MUTED)
        ax.set_ylabel(lab, fontsize=5.5)
    for ax, d, cols, colors, lab in [(axs[2], s, [f"reg_{r}" for r in REGIONS], REGION_COLORS, "Region (%)"),
                                     (axs[3], s, [f"braak_{b}" for b in BRAAK], BRAAK_COLORS, "LB Braak (%)"),
                                     (axs[5], x, [f"reg_{r}" for r in REGIONS], REGION_COLORS, "Region (%)"),
                                     (axs[6], x, [f"braak_{b}" for b in BRAAK], BRAAK_COLORS, "LB Braak (%)")]:
        bot = np.zeros(len(POPS)); fr = d.reindex(POPS)
        for c in cols:
            v = fr[c].fillna(0).values
            ax.bar(xx, v, bottom=bot, width=0.75, color=colors[c.split("_", 1)[1]],
                   edgecolor=INK if "PD n.s." in c else "none", linewidth=0.3)
            bot += v
        ax.set_ylim(0, 1); ax.set_yticks([0, 1]); ax.set_yticklabels(["0", "100"]); ax.set_ylabel(lab, fontsize=5.5)
    for ax in axs:
        tidy(ax, "")
    axs[-1].set_xticks(xx); axs[-1].set_xticklabels([LABEL.get(p, p) for p in POPS], rotation=40, ha="right")
    # technology brackets
    for a0, a1, lab in [(axs[1], axs[3], "snRNA-seq"), (axs[4], axs[6], "Xenium")]:
        y0 = a1.get_position().y0; y1 = a0.get_position().y1
        fig.add_artist(plt.Line2D([0.035, 0.035], [y0, y1], color=INK, lw=0.6, transform=fig.transFigure))
        fig.text(0.025, (y0 + y1) / 2, lab, rotation=90, va="center", ha="right", fontsize=6.5)
    legend_row(fig, y=-0.06)
    return fig


def variant_c(T):
    """Compact table: counts as numbers with bars, region and Braak as deviation (log2 ratio) from all cells."""
    s, x = get(T, "snRNA-seq"), get(T, "Xenium")
    fig, axs = plt.subplots(1, 5, figsize=(7.2, 2.1), sharey=True,
                            gridspec_kw=dict(width_ratios=[0.5, 1.6, 1.6, 3.0, 0.1], wspace=0.15))
    y = np.arange(len(POPS))
    nsub = s["n_sub"].reindex(POPS).fillna(x["n_sub"].reindex(POPS))
    axs[0].barh(y, nsub, color=[popcol(p) for p in POPS], height=0.72); tidy(axs[0], "Subpop.")
    for i, v in enumerate(nsub):
        axs[0].text(v + 0.3, i, f"{int(v)}", va="center", fontsize=5)
    # paired counts
    ax = axs[1]
    for d, off, c, lab in [(s, -0.18, "#555555", "snRNA-seq"), (x, 0.18, "#bbbbbb", "Xenium")]:
        v = d["n_cells"].reindex(POPS)
        ax.barh(y + off, v.fillna(0), height=0.34, color=c, label=lab)
    ax.set_xscale("log"); ax.set_xlim(500, 2e6); tidy(ax, "Cells (log)")
    ax.legend(fontsize=5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, handlelength=1)
    # deviation heatmaps
    for ax, cols, ttl in [(axs[2], [f"reg_{r}" for r in REGIONS], "Region"),
                          (axs[3], [f"braak_{b}" for b in BRAAK], "LB Braak"),
                          (axs[4], None, "")]:
        if cols is None:
            break
        M, labs = [], []
        for tech, d in [("sn", s), ("Xe", x)]:
            ref = d.loc["All cells", cols].astype(float)
            r = np.log2((d.reindex(POPS)[cols].astype(float) + 1e-3) / (ref.values + 1e-3))
            r[d.reindex(POPS)["n_cells"].isna().values] = np.nan
            M.append(r.values); labs += [f"{tech} {c.split('_', 1)[1]}" for c in cols]
        M = np.hstack(M)
        qm = heatmap(ax, M, cmap=CMAP_DIV, vmin=-1.5, vmax=1.5)
        ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, rotation=60, ha="right", fontsize=5)
        ax.axvline(len(cols) - 0.5, color="white", lw=1.5); tidy(ax, f"{ttl}: log2 ratio to all cells")
    pos = axs[4].get_position(); axs[4].remove()
    cb = fig.colorbar(qm, cax=fig.add_axes([pos.x0 + 0.01, pos.y0 + pos.height * 0.3, 0.008, pos.height * 0.4]))
    cb.ax.tick_params(labelsize=5); cb.set_label("log2 (fraction / all cells)", fontsize=5)
    axs[0].set_yticks(y); axs[0].set_yticklabels([LABEL.get(p, p) for p in POPS])
    return fig


def variant_d(T):
    """Original layout, snRNA-seq and Xenium interleaved per metric (paired thin bars) to save width."""
    s, x = get(T, "snRNA-seq"), get(T, "Xenium")
    y = np.arange(len(POPS))
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.4), sharey=True,
                            gridspec_kw=dict(width_ratios=[0.6, 1.2, 1.2, 1.6], wspace=0.3))
    nsub = s["n_sub"].reindex(POPS).fillna(x["n_sub"].reindex(POPS))
    axs[0].barh(y, nsub, color=[popcol(p) for p in POPS], height=0.72); tidy(axs[0], "Subpopulations")
    for i, v in enumerate(nsub):
        axs[0].text(v + 0.3, i, f"{int(v)}", va="center", fontsize=5)
    for d, off, a in [(s, -0.19, 1.0), (x, 0.19, 0.45)]:
        v = d["n_cells"].reindex(POPS)
        axs[1].barh(y + off, v.fillna(0), height=0.36, color=[popcol(p) for p in POPS], alpha=a,
                    edgecolor=INK, linewidth=0.2)
        stacked_h(axs[2], y + off, d.reindex(POPS), [f"reg_{r}" for r in REGIONS], REGION_COLORS, h=0.36)
        stacked_h(axs[3], y + off, d.reindex(POPS), [f"braak_{b}" for b in BRAAK], BRAAK_COLORS, h=0.36)
    axs[1].set_xscale("log"); axs[1].set_xlim(500, 2e6)
    tidy(axs[1], "Cells (sn upper, Xenium lower)"); tidy(axs[2], "Region (%)"); tidy(axs[3], "LB Braak (%)")
    for ax in axs[2:]:
        for i, p in enumerate(POPS):
            if pd.isna(s["n_cells"].get(p)):
                ax.text(0.02, i - 0.19, "no snRNA-seq", fontsize=4.5, va="center", color=MUTED)
    axs[0].set_yticks(y); axs[0].set_yticklabels([LABEL.get(p, p) for p in POPS]); axs[0].invert_yaxis()
    legend_row(fig)
    return fig


if __name__ == "__main__":
    apply_style()
    T = tables()
    print(T.round(3).to_string(), flush=True)
    for k, f in [("A_original_layout", variant_a), ("B_transposed", variant_b), ("C_deviation_table", variant_c),
                 ("D_paired_bars", variant_d)]:
        fig = f(T)
        save_figure(fig, FIGDIR / f"F49_fig1d_{k}")
        plt.close(fig)
