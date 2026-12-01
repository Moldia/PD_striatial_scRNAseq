"""32a. Vascular and immune niche in the Xenium data (R1.17).

Questions added to the "Vascular and immune alterations during PD" section:
  (1) Are the PD-enriched glial states closer to blood vessels than the homeostatic states of the same section?
      Distance (um) from every astrocyte and microglia to the nearest endothelial cell or pericyte, per replicate and
      state, within the striatal grey matter (the domain that all replicates share); states compared with the
      homeostatic state (A0, MH) of the same replicate by a paired Wilcoxon test over replicates (BH-adjusted).
  (2) Are vascular and immune cells more abundant in PD? Fraction of endothelial cells, pericytes, stromal cells,
      lymphocytes and macrophages among all segmented cells of the replicate, PD vs control, per region.
  (3) Are lymphocytes and macrophages closer to vessels in PD than in control (perivascular fraction within 20 um)?

Inputs: results/27_spatial_multipanel/cells.parquet and replicates.csv (script 27a). Coordinates are in micrometres
(Xenium). Output: results/32_vascular_immune/xenium_*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import cKDTree

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS  # noqa: E402

OUT = RESULTS / "32_vascular_immune"
OUT.mkdir(parents=True, exist_ok=True)
SRC = RESULTS / "27_spatial_multipanel"
GM = "Striatal grey matter"
PERIVASCULAR_UM = 20
MIN_CELLS = 30
ASTRO = ["A0", "AR1", "AR2"]
MICRO = ["MH", "MH_HSP", "M1", "DAM"]


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum():
        out[ok] = stats.false_discovery_control(p[ok])
    return out


def main():
    c = pd.read_parquet(SRC / "cells.parquet")
    rep = pd.read_csv(SRC / "replicates.csv").set_index("replicate")
    c = c[c["cell_class"].ne("Low expression") & ~c["population"].isin(["Low quality", "Missegmented"])]
    ves = c["population"].eq("Vascular") & c["subtype"].isin(["Endothelial", "Pericytes"])
    rows_d, rows_f = [], []
    for r, g in c.groupby("replicate"):
        if r not in rep.index:
            continue
        v = g.loc[ves.loc[g.index], ["x", "y"]].values
        n = len(g)
        fr = {k: float((g["subtype"] == k).sum() / n) for k in ["Endothelial", "Pericytes", "Stromal"]}
        fr["Lymphocytes"] = float((g["population"] == "Lymphocytes").sum() / n)
        fr["Macrophages"] = float((g["population"] == "Macrophages").sum() / n)
        rows_f.append(dict(replicate=r, n_cells=n, **fr))
        if len(v) < 20:
            continue
        tree = cKDTree(v)
        d, _ = tree.query(g[["x", "y"]].values, k=2)
        # for vascular cells the nearest neighbour other than themselves
        dist = np.where(ves.loc[g.index].values, d[:, 1], d[:, 0])
        g = g.assign(dist=dist)
        for pop, sts in [("Astrocytes", ASTRO), ("Microglia", MICRO)]:
            for st in sts:
                m = (g["population"] == pop) & (g["subtype"] == st) & (g["domain"] == GM)
                if m.sum() >= MIN_CELLS:
                    rows_d.append(dict(replicate=r, population=pop, state=st, n=int(m.sum()),
                                       median_um=float(g.loc[m, "dist"].median()),
                                       frac_perivascular=float((g.loc[m, "dist"] <= PERIVASCULAR_UM).mean())))
        for pop, nm in [("Lymphocytes", "Lymphocytes"), ("Macrophages", "Macrophages")]:
            m = g["population"] == pop
            if m.sum() >= 15:
                rows_d.append(dict(replicate=r, population=nm, state=nm, n=int(m.sum()),
                                   median_um=float(g.loc[m, "dist"].median()),
                                   frac_perivascular=float((g.loc[m, "dist"] <= PERIVASCULAR_UM).mean())))
    D = pd.DataFrame(rows_d).join(rep[["condition", "region", "spatial_group"]], on="replicate")
    D.to_csv(OUT / "xenium_distance_to_vessel_by_replicate.csv", index=False)
    F = pd.DataFrame(rows_f).join(rep[["condition", "region", "spatial_group", "sample"]], on="replicate")
    F.to_csv(OUT / "xenium_vascular_immune_fractions.csv", index=False)

    # (1) state vs homeostatic state, paired over replicates
    res = []
    for pop, hom, sts in [("Astrocytes", "A0", ASTRO), ("Microglia", "MH", MICRO)]:
        for st in sts:
            if st == hom:
                continue
            w = D[D["population"] == pop].pivot_table(index="replicate", columns="state", values="median_um")
            wf = D[D["population"] == pop].pivot_table(index="replicate", columns="state", values="frac_perivascular")
            ok = w[[hom, st]].dropna().index
            if len(ok) < 8:
                continue
            diff = w.loc[ok, st] - w.loc[ok, hom]
            res.append(dict(population=pop, state=st, reference=hom, n_replicates=len(ok),
                            median_um_state=w.loc[ok, st].median(), median_um_reference=w.loc[ok, hom].median(),
                            median_difference_um=diff.median(), p_wilcoxon=stats.wilcoxon(diff).pvalue,
                            frac_perivascular_state=wf.loc[ok, st].median(), frac_perivascular_reference=wf.loc[ok, hom].median()))
    R = pd.DataFrame(res)
    R["q_bh"] = bh(R["p_wilcoxon"].values)
    R.to_csv(OUT / "xenium_state_vs_homeostatic_distance.csv", index=False)
    print(R.to_string())

    # (2) abundance PD vs control, per region
    res = []
    for k in ["Endothelial", "Pericytes", "Stromal", "Lymphocytes", "Macrophages"]:
        for reg in ["Putamen", "Caudate", "both"]:
            f = F if reg == "both" else F[F["region"] == reg]
            a, b = f.loc[f["condition"] == "PD", k], f.loc[f["condition"] == "Control", k]
            res.append(dict(cell_type=k, region=reg, n_pd=len(a), n_ctrl=len(b), median_pd=a.median(), median_ctrl=b.median(),
                            p_mwu=stats.mannwhitneyu(a, b).pvalue))
    A = pd.DataFrame(res)
    A["q_bh"] = bh(A["p_mwu"].values)
    A.to_csv(OUT / "xenium_vascular_immune_pd_vs_control.csv", index=False)
    print(A.to_string())

    # (3) perivascular fraction of immune cells, PD vs control
    res = []
    for nm in ["Lymphocytes", "Macrophages"]:
        d = D[D["population"] == nm]
        for reg in ["Putamen", "Caudate", "both"]:
            f = d if reg == "both" else d[d["region"] == reg]
            a, b = f.loc[f["condition"] == "PD", "frac_perivascular"], f.loc[f["condition"] == "Control", "frac_perivascular"]
            if len(a) >= 4 and len(b) >= 4:
                res.append(dict(cell_type=nm, region=reg, n_pd=len(a), n_ctrl=len(b), median_pd=a.median(), median_ctrl=b.median(),
                                p_mwu=stats.mannwhitneyu(a, b).pvalue))
    P = pd.DataFrame(res)
    P["q_bh"] = bh(P["p_mwu"].values)
    P.to_csv(OUT / "xenium_immune_perivascular_pd_vs_control.csv", index=False)
    print(P.to_string())

    # (4) fraction of the reactive states' cells near vessels by spatial donor group (descriptive)
    G = D[D["population"].isin(["Astrocytes", "Microglia"])].groupby(["population", "state", "spatial_group"])[
        ["median_um", "frac_perivascular"]].median().reset_index()
    G.to_csv(OUT / "xenium_distance_by_spatial_group.csv", index=False)


if __name__ == "__main__":
    main()
