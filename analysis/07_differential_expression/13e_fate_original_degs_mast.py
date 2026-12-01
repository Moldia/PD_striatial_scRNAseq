"""13e. Fate of the PD DEGs of the original Wilcoxon analysis in the MAST models (Response Figure 10B, R1.9).

Same panel as the edgeR version of 13b, with the primary method:
  light grey  fraction with the same direction in the MAST PD-vs-Control model (donor x region random effect, step 05)
  dark grey   fraction with nominal p < 0.05 in that model
  magenta     fraction with FDR < 0.05 in the MAST model PD Reactive units vs controls (V5 of 13d)
The number of original DEGs that reach FDR < 0.05 in the full PD-vs-Control MAST model is reported in the table.
Outputs results/13_pd_vs_control/mast_fate_original_wilcoxon.csv, mast_variant_deg_counts.csv and
figures/13_pd_vs_control/F15b_fate_original_degs_mast.{pdf,png}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, DATA  # noqa: E402
from style import apply_style, save_figure, GROUP_COLORS, INK  # noqa: E402

DE = RESULTS / "05_de" / "out"
VAR = RESULTS / "13_pd_vs_control" / "mast_variants"
OUT = RESULTS / "13_pd_vs_control"
FIG = FIGURES / "13_pd_vs_control"
VARIANTS = ["V2_nocov", "V3_PDother_vs_ctrl", "V4_PDupr_vs_ctrl", "V5_PDreactive_vs_ctrl", "V6_PD_vs_ctrlOther"]


def variant_table(ds, v):
    """MAST variant result: random-effect model if finished, else the fixed-effect model (flagged)."""
    for m in ["MAST_RE", "MAST_fixed"]:
        f = VAR / f"{ds}__{v}__fast__{m}.csv"
        if f.exists():
            return pd.read_csv(f).set_index("primerid"), m
    return None, None


def main():
    apply_style()
    rows, cnt = [], []
    for ct in ["Astrocytes", "Microglia"]:
        for region in ["Putamen", "Caudate"]:
            ds = f"{ct}_{region}"
            full = pd.read_csv(DE / f"{ds}__PD_vs_Control__MAST_RE.csv").set_index("primerid")
            folder = "astrocytes_PD" if ct == "Astrocytes" else "microglia_PD"
            lists = {"up": pd.read_csv(DATA / "DEGs" / folder / f"DEGs_{ct}_{region}_PDUpreg_0226.csv", index_col=0),
                     "down": pd.read_csv(DATA / "DEGs" / folder / f"DEGs_{ct}_{region}_Downreg_0226.csv", index_col=0)}
            v5, m5 = variant_table(ds, "V5_PDreactive_vs_ctrl")
            for lab, lst in lists.items():
                g = [x for x in lst["names"] if x in full.index]
                lf = full.loc[g, "logFC"]
                same = ((lf > 0) if lab == "up" else (lf < 0)).mean()
                rec = dict(dataset=ds, direction=lab, n_wilcoxon=len(lst), n_tested_MAST=len(g), frac_same_direction=float(same),
                           n_p05_MAST_PDall=int((full.loc[g, "p_hurdle"] < 0.05).sum()), n_FDR05_MAST_PDall=int((full.loc[g, "padj"] < 0.05).sum()))
                if v5 is not None:
                    gg = [x for x in g if x in v5.index]
                    rec.update(n_tested_PDreactive=len(gg), n_FDR05_MAST_PDreactive_vs_ctrl=int((v5.loc[gg, "padj"] < 0.05).sum()), PDreactive_model=m5)
                rows.append(rec)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "mast_fate_original_wilcoxon.csv", index=False)
    print(R.to_string())
    for ds in [f"{c}_{r}" for c in ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"] for r in ["Putamen", "Caudate"]]:
        full = DE / f"{ds}__PD_vs_Control__MAST_RE.csv"
        if full.exists():
            d = pd.read_csv(full)
            cnt.append(dict(dataset=ds, variant="V1_full", model="MAST_RE", n_FDR05=int((d["padj"] < 0.05).sum()), n_FDR05_abs_lfc025=int(((d["padj"] < 0.05) & (d["logFC"].abs() > 0.25)).sum())))
        for v in VARIANTS:
            t, m = variant_table(ds, v)
            if t is not None:
                cnt.append(dict(dataset=ds, variant=v, model=m, n_FDR05=int((t["padj"] < 0.05).sum()), n_FDR05_abs_lfc025=int(((t["padj"] < 0.05) & (t["logFC"].abs() > 0.25)).sum())))
    pd.DataFrame(cnt).to_csv(OUT / "mast_variant_deg_counts.csv", index=False)

    w = R.copy()
    w["lab"] = w.dataset.str.replace("_", " ") + " " + w.direction
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    y = np.arange(len(w))[::-1]
    ax.barh(y, w.frac_same_direction, color="#cfcfcf", height=0.6, label="same direction in MAST PD vs Ctrl")
    ax.barh(y, w.n_p05_MAST_PDall / w.n_tested_MAST, color="#7d7d7d", height=0.6, label="nominal p<0.05")
    if "n_FDR05_MAST_PDreactive_vs_ctrl" in w:
        ax.barh(y, w.n_FDR05_MAST_PDreactive_vs_ctrl / w.n_tested_PDreactive, color=GROUP_COLORS["Reactive"], height=0.3, label="FDR<0.05 in PD Reactive vs Ctrl")
    ax.set_yticks(y, w.lab, fontsize=7); ax.set_xlim(0, 1); ax.set_xlabel("fraction of original Wilcoxon PD DEGs", fontsize=7)
    ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, frameon=False)
    ax.set_title(f"Original Wilcoxon PD DEGs in MAST:\nright direction, diluted ({int(w.n_FDR05_MAST_PDall.sum())} at FDR<0.05 PD vs Ctrl)", fontsize=8)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    save_figure(fig, FIG / "F15b_fate_original_degs_mast")


if __name__ == "__main__":
    main()
