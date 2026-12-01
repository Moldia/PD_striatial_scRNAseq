"""Subtype frequencies in the same donors, snRNA-seq vs Xenium: one Spearman bar per subtype instead of the scatter plots
of F06 (Response Figure 9A), and a second Xenium labelling that uses the snRNA-seq definition of each subtype.

Inputs (donor-pooled, caudate + putamen; >= 30 parent cells per donor, as in the original analysis):
 - snRNA-seq and independent Xenium annotation (level_3) fractions: DATA/subtype_proportions_subject_pooled_crossvalidation.csv
   (notebook st_exploration/.../6_1_glia_subtype_crossvalidation_sc_vs_xenium.ipynb).
 - snRNA-seq labels transferred to Xenium cells (classifier trained on snRNA-seq panel genes, step 26b):
   results/26_panel_sufficiency/xenium_transfer_cells.csv.gz (the 60,000-cell per-sample subsample of 26b per
   population). Fractions are computed within the population (all astrocytes or all microglia), like the snRNA-seq side.
Statistic: Spearman rho across donors, 95% CI from 2,000 donor bootstrap resamples (percentile).
Also: what the classifier calls the cells of each Xenium-annotated microglia class (from 26b confusion).
Outputs results/63_xenium_snrna_frequency/*.csv, figures/63_xenium_snrna_frequency/F63_*.{pdf,png}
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
from common import RESULTS, FIGURES, DATA
from style import apply_style, save_figure, SUBTYPE_COLORS, INK, MUTED, GRID

OUT = RESULTS / "63_xenium_snrna_frequency"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "63_xenium_snrna_frequency"; FIG.mkdir(parents=True, exist_ok=True)
SUBS = ["A0", "AR1", "AR2", "MH", "M1", "MH_HSP"]
POP = {"A0": "Astrocytes", "AR1": "Astrocytes", "AR2": "Astrocytes", "MH": "Microglia", "M1": "Microglia", "MH_HSP": "Microglia"}
MIN_CELLS, NBOOT, SEED = 30, 2000, 0
apply_style(**{"font__size": 7, "axes__spines.top": False, "axes__spines.right": False})


def rho_ci(x, y, rng):
    x, y = np.asarray(x), np.asarray(y)
    r = stats.spearmanr(x, y).statistic
    bs = []
    for _ in range(NBOOT):
        i = rng.integers(0, len(x), len(x))
        if np.ptp(x[i]) > 0 and np.ptp(y[i]) > 0:
            bs.append(stats.spearmanr(x[i], y[i]).statistic)
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return r, stats.spearmanr(x, y).pvalue, lo, hi


def main():
    rng = np.random.default_rng(SEED)
    cv = pd.read_csv(DATA / "subtype_proportions_subject_pooled_crossvalidation.csv")
    cv["sample"] = cv["sample"].astype(str)
    cells = pd.read_csv(RESULTS / "26_panel_sufficiency" / "xenium_transfer_cells.csv.gz")
    cells["sample"] = cells.sample_region.str.split("_").str[0]
    rows, frac_rows = [], []
    for s in SUBS:
        c = cells[cells.population == POP[s]]
        n = c.groupby("sample").size()
        tr = (c.classifier == s).groupby(c["sample"]).mean()[n >= MIN_CELLS]
        x = cv[cv.subtype == s].set_index("sample")
        x["proportion_xen_transfer"] = tr.reindex(x.index)
        x = x.dropna(subset=["proportion_sc", "proportion_xen", "proportion_xen_transfer"])
        frac_rows.append(x.assign(subtype=s)[["subtype", "Condition", "proportion_sc", "proportion_xen", "proportion_xen_transfer"]])
        for lab, col in [("Xenium annotation", "proportion_xen"), ("snRNA-seq labels transferred to Xenium", "proportion_xen_transfer")]:
            r, p, lo, hi = rho_ci(x.proportion_sc, x[col], rng)
            rows.append(dict(subtype=s, xenium_labels=lab, n_donors=len(x), spearman_rho=r, p=p, ci_low=lo, ci_high=hi,
                             pearson_r=stats.pearsonr(x.proportion_sc, x[col]).statistic,
                             n_donors_snrna_below_1pct=int((x.proportion_sc < 0.01).sum())))
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "spearman_by_subtype.csv", index=False)
    pd.concat(frac_rows).to_csv(OUT / "donor_fractions.csv")
    print(res.round(3).to_string(), flush=True)

    conf = pd.read_csv(RESULTS / "26_panel_sufficiency" / "xenium_transfer_confusion.csv")
    conf = conf[(conf.population == "Microglia") & (conf.method == "classifier")].set_index("xenium_annotation")[["MH", "M1", "MH_HSP", "DAM"]]
    conf = conf.reindex(["MH", "M1", "MH_HSP", "DAM"])
    conf.to_csv(OUT / "microglia_annotation_vs_transfer.csv")

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=0.45))
    ax = axes[0]
    w = 0.38
    for k, (lab, hatch_col) in enumerate([("Xenium annotation", "#bdbdbd"), ("snRNA-seq labels transferred to Xenium", None)]):
        d = res[res.xenium_labels == lab].set_index("subtype").reindex(SUBS)
        xs = np.arange(len(SUBS)) + (k - 0.5) * w
        cols = [hatch_col or SUBTYPE_COLORS[s] for s in SUBS]
        ax.bar(xs, d.spearman_rho, w, color=cols, edgecolor=INK, lw=0.4, label=lab)
        ax.errorbar(xs, d.spearman_rho, yerr=[d.spearman_rho - d.ci_low, d.ci_high - d.spearman_rho], fmt="none", ecolor=INK, lw=0.6, capsize=1.5)
        for xi, r, hi in zip(xs, d.spearman_rho, d.ci_high):
            ax.text(xi, hi + 0.03, f"{r:.2f}", ha="center", va="bottom", fontsize=5.5, color=INK)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xticks(range(len(SUBS)), SUBS)
    ax.set_ylim(-0.4, 1.2); ax.set_ylabel("Spearman ρ, snRNA-seq vs Xenium\n(donor fractions, 95% bootstrap CI)")
    n = res.groupby("subtype").n_donors.first()
    ax.set_xlabel(f"astrocytes (n = {n['A0']} donors)            microglia (n = {n['MH']} donors)", fontsize=6.5)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc="#bdbdbd", ec=INK, lw=0.4),
                       plt.Rectangle((0, 0), 1, 1, fc=SUBTYPE_COLORS["AR2"], ec=INK, lw=0.4)],
              labels=["independent Xenium annotation", "snRNA-seq labels transferred to Xenium (subtype colour)"],
              fontsize=6, loc="upper left", bbox_to_anchor=(0, -0.22), ncol=1)
    ax.set_title("a", loc="left", fontweight="bold", x=-0.18, y=1.0)

    ax = axes[1]
    left = np.zeros(len(conf))
    for lab in conf.columns:
        ax.barh(range(len(conf)), conf[lab], left=left, color=SUBTYPE_COLORS[lab], edgecolor="white", lw=0.4, label=lab)
        for i, (l, v) in enumerate(zip(left, conf[lab])):
            if v >= 0.12:
                ax.text(l + v / 2, i, f"{v:.2f}", ha="center", va="center", fontsize=5.5, color=INK)
        left += conf[lab].values
    ax.set_yticks(range(len(conf)), conf.index); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xlabel("fraction of Xenium cells")
    ax.set_ylabel("Xenium annotation")
    ax.legend(title="snRNA-seq classifier call", fontsize=5.5, title_fontsize=6, ncol=4, loc="upper left", bbox_to_anchor=(-0.05, -0.22),
              handlelength=1, columnspacing=0.8)
    ax.set_title("b", loc="left", fontweight="bold", x=-0.3, y=1.0)
    save_figure(fig, FIG / "F63_xenium_snrna_frequency_spearman")
    print("done", flush=True)


if __name__ == "__main__":
    main()
