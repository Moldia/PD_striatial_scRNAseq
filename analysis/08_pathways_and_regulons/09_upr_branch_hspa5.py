"""R2.2 — UPR branch genes incl. HSPA5 (BiP) per glial subpopulation and per revised donor group.

Mean log-normalised expression and % expressing cells for sensors (ERN1/IRE1, EIF2AK3/PERK, ATF6), the sentinel HSPA5,
ATF6-branch targets, IRE1/XBP1 targets, PERK/ATF4 targets and heat-shock genes. Transcript levels do NOT measure
branch activation (post-translational); this is descriptive support for the wording change.
Outputs results/09_upr_branch/*.csv (by subpopulation, by population, by population x donor group; all nuclei of the
glia object since 2026-10-22, previously astrocytes, microglia, oligodendrocytes and OPCs only),
figures/09_upr_branch/dotplot_*.pdf|png. The Response Figure dot plots are drawn by 09b_upr_dotplots.py.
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
from common import GLIA_H5AD, RESULTS, FIGURES
from style import apply_style, CMAP_DIV
apply_style()

GENES = {
    "sensor": ["ERN1", "EIF2AK3", "ATF6", "HSPA5"],
    "ATF6 targets": ["HSP90B1", "CALR", "PDIA4", "PDIA6", "MANF", "HYOU1", "SEL1L"],
    "IRE1/XBP1 targets": ["XBP1", "DNAJB9", "SEC61A1", "EDEM1"],
    "PERK/ATF4 targets": ["ATF4", "DDIT3", "PPP1R15A", "ASNS", "TRIB3"],
    "heat shock": ["HSPA1A", "HSPA1B", "DNAJB1", "HSPH1", "BAG3", "HSPB1", "CRYAB"],
}
OUT = RESULTS / "09_upr_branch"
FIG = FIGURES / "09_upr_branch"


def main():
    OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
    groups = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)["final_group"]
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    genes = [g for gs in GENES.values() for g in gs if g in a.var_names]
    sub = a[:, genes].to_memory()
    sub.obs["unit"] = sub.obs["Subject"].astype(str) + "_" + sub.obs["Region"].astype(str)
    sub.obs["final_group"] = sub.obs["unit"].map(groups).fillna("NA").astype(str)
    X = pd.DataFrame(sub.X.toarray() if hasattr(sub.X, "toarray") else sub.X, index=sub.obs_names, columns=genes)
    for key in ["subpopulations", "population", "final_group"]:
        lab = sub.obs[key].astype(str) if key != "final_group" else \
            sub.obs["population"].astype(str) + " | " + sub.obs["final_group"]
        mean = X.groupby(lab.values).mean()
        pct = (X > 0).groupby(lab.values).mean()
        mean.to_csv(OUT / f"mean_expr_by_{key}.csv"); pct.to_csv(OUT / f"pct_expr_by_{key}.csv")
        pd.Series(lab.values).value_counts().rename("n_cells").to_csv(OUT / f"n_cells_by_{key}.csv")
    for pop in ["Astrocytes", "Microglia"]:
        s = sub[sub.obs["population"] == pop]
        sc.pl.dotplot(s, {k: [g for g in v if g in genes] for k, v in GENES.items()}, groupby="subpopulations",
                      standard_scale="var", show=False)
        plt.savefig(FIG / f"dotplot_{pop}_subpopulations.pdf", bbox_inches="tight")
        plt.savefig(FIG / f"dotplot_{pop}_subpopulations.png", dpi=150, bbox_inches="tight"); plt.close("all")
    print(pd.read_csv(OUT / "mean_expr_by_subpopulations.csv", index_col=0)[["HSPA5", "ATF6", "ERN1", "EIF2AK3", "XBP1", "ATF4", "HSPA1A"]].round(3).to_string())


if __name__ == "__main__":
    main()
