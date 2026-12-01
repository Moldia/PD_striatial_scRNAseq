"""Xenium (GloScope) sources of variation with metadata v2 (redo of st_exploration 5_0_sample_rep_patpy.ipynb, cells 25-31).

The original benchmark used the sample metadata stored in adata_srep.h5ad (older sheet, sparse NFT/LBD Braak) and the
deprecated legacy 'Braak Stage' column as a 'relevant' covariate. Here every donor covariate is replaced by its v2 value
(joined by donor ID), 'Braak Stage' is dropped, LBD Braak becomes the 'relevant' pathology stage, and the same kNN
evaluation (patpy.tl.evaluate_representation, k = 10) is re-run on the unchanged GloScope distance matrix. The spatial
donor groups (Leiden on the GloScope graph) are not changed by this.
Also: spatial donor group (leiden) vs LBD Braak / NFT Braak / Thal (Kruskal-Wallis, one value per donor).
Outputs results/19_braak/xenium_*.csv, figures/19_braak/F24_xenium_sources_of_variation_v2.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import patpy
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, DATA, load_metadata
from style import apply_style, save_figure, COVARIATE_TYPE_COLORS, SPATIAL_GROUP_COLORS, BRAAK_COLORS
apply_style()

OUT = RESULTS / "19_braak"
FIG = FIGURES / "19_braak"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
# leiden -> group as 5_2 (donor_group_to_annotation) and 27a; the earlier 0 = Reactive / 1 = Homeostatic followed the
# clustermap colour order of 5_0 cell 43 and was swapped (fixed 2026-10-29)
SPATIAL_GROUP = {"0": "Homeostatic 1", "1": "Reactive", "2": "Homeostatic 2", "3": "UPR-high"}
GROUP_COLOR = {"Homeostatic 1": SPATIAL_GROUP_COLORS["Homeostatic (leiden 1)"], "Reactive": SPATIAL_GROUP_COLORS["Reactive"],
               "Homeostatic 2": SPATIAL_GROUP_COLORS["Homeostatic (leiden 2)"], "UPR-high": SPATIAL_GROUP_COLORS["UPR-high"]}


def main():
    a = ad.read_h5ad(DATA / "adata_srep.h5ad")
    dist = pd.DataFrame(np.asarray(a.X), index=a.obs_names, columns=a.obs_names)
    old = a.obs.copy()
    meta = load_metadata(cohort_only=False)
    donor = old["sample"].astype(str)
    v2 = meta.reindex(donor.values)
    v2.index = old.index
    md = pd.DataFrame(index=old.index)
    md["group"] = old["group"].astype(str)
    md["spatial_donor_group"] = old["leiden"].astype(str)
    md["region"] = old["region"].astype(str)
    md["Origin"] = old["Origin"].astype(str)
    md["median_nucleus_area"] = old["median_nucleus_area"].astype(float)
    md["median_total_counts"] = old["median_total_counts"].astype(float)
    md["Sex"] = v2["sex"]
    md["Age"] = v2["age"]
    md["PMI (h)"] = v2["pmi_h"]
    md["LBD Braak"] = v2["lbd_braak"]
    md["NFT Braak"] = v2["nft_braak"]
    md["Thal Stage"] = v2["thal"]
    md["CERAD"] = v2["cerad"]
    md["LBs/Area"] = v2["lb_density"]
    md["CVD"] = v2["cvd"]
    # what changed relative to the object
    chg = []
    for new, oldc in [("LBD Braak", "LBD Braak"), ("NFT Braak", "NFT Braak"), ("Thal Stage", "Thal Stage"), ("Age", "Age"), ("PMI (h)", "PMI (h)")]:
        o = pd.to_numeric(old[oldc].astype(str).replace({"0": 0, "I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6}), errors="coerce")
        n = md[new]
        chg.append(dict(covariate=new, n_samples=len(n), n_nonmissing_old=int(o.notna().sum()), n_nonmissing_v2=int(n.notna().sum()),
                        n_changed=int(((o != n) & o.notna() & n.notna()).sum())))
    pd.DataFrame(chg).to_csv(OUT / "xenium_metadata_old_vs_v2.csv", index=False)
    print(pd.DataFrame(chg).to_string(), flush=True)

    schema = {"relevant": {"group": "classification", "LBD Braak": "classification", "Thal Stage": "classification",
                           "LBs/Area": "regression"},
              "technical": {"median_nucleus_area": "regression", "median_total_counts": "regression",
                            "Origin": "classification", "PMI (h)": "regression"},
              "contextual": {"region": "classification", "Sex": "classification", "Age": "regression",
                             "NFT Braak": "classification", "CERAD": "classification", "CVD": "classification"}}
    rows = []
    for ctype, d in schema.items():
        for cov, task in d.items():
            t = md[cov]
            keep = t.notna()
            if keep.sum() < 8 or t[keep].nunique() < 2:
                continue
            r = patpy.tl.evaluate_representation(distances=dist.loc[keep, keep].values, target=t[keep], method="knn",
                                                 task=task, n_neighbors=min(10, int(keep.sum()) - 1))
            r["covariate"], r["covariate_type"] = cov, ctype
            if r["metric"] == "spearman_r":
                r["score"] = abs(r["score"])
            rows.append(r)
    K = pd.DataFrame(rows).sort_values("score", ascending=False)
    K.to_csv(OUT / "xenium_sources_of_variation_v2.csv", index=False)
    print(K[["covariate", "covariate_type", "score", "metric", "n_observations"]].to_string(), flush=True)

    # spatial donor groups vs stages (one value per donor)
    dd = md.assign(donor=donor.values).drop_duplicates("donor")
    dd["spatial_donor_group"] = dd["spatial_donor_group"].map(SPATIAL_GROUP)
    tests = []
    for cov in ["LBD Braak", "NFT Braak", "Thal Stage"]:
        g = dd.dropna(subset=[cov])
        samples = [x[cov].values for _, x in g.groupby("spatial_donor_group")]
        tests.append(dict(covariate=cov, n_donors=len(g), p_kruskal=stats.kruskal(*samples).pvalue if len(samples) > 1 else np.nan,
                          **{f"median_{k}": v[cov].median() for k, v in g.groupby("spatial_donor_group")}))
    pd.DataFrame(tests).to_csv(OUT / "xenium_spatial_groups_vs_stage.csv", index=False)
    dd.to_csv(OUT / "xenium_donor_table_v2.csv")
    print(pd.DataFrame(tests).round(3).to_string(), flush=True)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), gridspec_kw={"width_ratios": [1.3, 1]})
    pal = COVARIATE_TYPE_COLORS
    ax = axes[0]
    ax.barh(range(len(K)), K.score, color=[pal[c] for c in K.covariate_type])
    ax.set_yticks(range(len(K))); ax.set_yticklabels(K.covariate); ax.invert_yaxis()
    ax.set_xlabel("kNN prediction score (k = 10)")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=col, label=c) for c, col in pal.items()], frameon=False, title="Covariate type",
              loc="lower right")
    ax.set_title("a  Sources of variation in the Xenium sample representation", loc="left", fontsize=11)
    ax = axes[1]
    order = ["Homeostatic 1", "Homeostatic 2", "Reactive", "UPR-high"]
    cols = GROUP_COLOR
    for k, cov in enumerate(["LBD Braak", "NFT Braak"]):
        for j, gname in enumerate(order):
            v = dd[dd.spatial_donor_group == gname][cov].dropna()
            x = j + (k - .5) * .38
            ax.scatter(np.full(len(v), x) + np.random.default_rng(j).normal(0, .04, len(v)), v, s=30,
                       color=cols[gname], edgecolor="black" if k == 0 else "none", marker="o" if k == 0 else "s", zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels(order, rotation=20)
    ax.set_ylabel("stage"); ax.scatter([], [], marker="o", edgecolor="black", color="white", label="LBD Braak")
    ax.scatter([], [], marker="s", color="grey", label="NFT Braak"); ax.legend(frameon=False, fontsize=8)
    T = pd.DataFrame(tests).set_index("covariate")
    ax.set_title(f"b  Spatial donor groups vs Braak stages\nKW p: LBD {T.loc['LBD Braak','p_kruskal']:.2f}, NFT {T.loc['NFT Braak','p_kruskal']:.2f}", loc="left", fontsize=11)
    fig.tight_layout()
    save_figure(fig, FIG / "F24_xenium_sources_of_variation_v2")
    print("done", flush=True)


if __name__ == "__main__":
    main()
