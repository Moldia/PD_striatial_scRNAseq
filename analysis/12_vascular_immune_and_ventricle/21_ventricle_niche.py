"""Could UPR-high calls arise from ventricle-adjacent tissue? (user question 2026-10-14, prompted by E8, whose
UPR call is caudate-only and who is amyloid-positive).

The lateral ventricle (LV) borders the caudate. In Xenium the LV domain has a distinct composition (ependymal cells,
SVZCs, MH-HSP enrichment). snRNA-seq has no spatial information, so ventricle-adjacent tissue in a caudate dissection
could raise stress-state fractions. Tests:
 snRNA-seq (per donor x region sample)
   1. ventricle content = ependymal (EpCs) fraction of all nuclei and SVZC fraction of astrocytes; where does E8
      caudate rank among caudate samples?
   2. caudate samples: Spearman of ventricle content with AR1, AR2 (SVZCs excluded, as in the classification), MH_HSP, M1;
      ventricle content by group (Kruskal-Wallis).
 Xenium (per section; the 24 donors with spatial data, caudate and putamen)
   3. composition of astrocytes (AR1, AR2, A0, SVZCs) and microglia (MH-HSP, M1, DAM, MH) in the LV domain vs striatal
      grey matter of the same section (paired Wilcoxon over sections with >= 20 cells of the type in LV).
   4. co-occurrence of UPR and Reactive states in the LV domain vs grey matter (AR1 and AR2 both > 10%).
   5. simulation of snRNA sampling: AR1/AR2 fractions per section from grey matter only vs all domains (as a
      dissection would capture), and whether the 10% UPR/Reactive call changes when non-grey-matter tissue is included.
Outputs results/21_ventricle/*.csv, figures/21_ventricle/F27_ventricle_niche.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, DATA, load_cell_obs, bh, anon
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)
from style import apply_style, save_figure, GROUP_COLORS, SUBTYPE_COLORS, INK, MUTED, GRID

OUT = RESULTS / "21_ventricle"; FIG = FIGURES / "21_ventricle"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
apply_style(**{"font__size": 8, "axes__spines.top": False, "axes__spines.right": False})
DONOR = raw("E8")
XEN = DATA / "adata_annotated_modules_domains_with_straital_compartment.h5ad"
ASTRO = ["AR1", "AR2", "A0", "SVZCs"]; MICRO = ["MH-HSP", "M1", "DAM", "MH"]


def snrna():
    o = load_cell_obs()
    U = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    tot = o.groupby("unit").size()
    ep = o[o.population == "EpCs"].groupby("unit").size().reindex(tot.index).fillna(0) / tot
    a = o[o.population == "Astrocytes"]
    ca = pd.crosstab(a.unit, a.subpopulations)
    svzc = ca.get("SVZCs", 0) / ca.sum(axis=1)
    ns = ca.drop(columns=["SVZCs"], errors="ignore"); ns = ns.div(ns.sum(axis=1), axis=0)   # SVZCs excluded, as in classification
    m = o[o.population == "Microglia"]
    cm = pd.crosstab(m.unit, m.subpopulations, normalize="index")
    d = pd.DataFrame({"ependymal_frac": ep, "svzc_frac_astro": svzc, "AR1": ns.get("AR1"), "AR2": ns.get("AR2"),
                      "MH_HSP": cm.get("MH_HSP"), "M1": cm.get("M1"), "n_nuclei": tot})
    d = d.join(U[["Subject", "Region", "Condition", "final_group"]])
    d.to_csv(OUT / "snrna_ventricle_content_per_sample.csv")
    cd = d[d.Region == "Caudate"]
    rows = []
    for v in ["ependymal_frac", "svzc_frac_astro"]:
        x = cd.loc[f"{DONOR}_Caudate", v] if f"{DONOR}_Caudate" in cd.index else np.nan
        rows.append(dict(measure=v, E8_caudate=x, caudate_median=cd[v].median(),
                         E8_percentile=float((cd[v] < x).mean() * 100)))
        for s in ["AR1", "AR2", "MH_HSP", "M1"]:
            q = cd[[v, s]].dropna()
            r, p = stats.spearmanr(q[v], q[s])
            rows.append(dict(measure=f"{v} vs {s} (caudate samples)", rho=r, p=p, n=len(q)))
        g = cd[cd.final_group.isin(["UPR", "Reactive", "Other"])]
        rows.append(dict(measure=f"{v} by group (caudate)", p=stats.kruskal(*[x[v].values for _, x in g.groupby("final_group")]).pvalue,
                         **{f"median_{k}": x[v].median() for k, x in g.groupby("final_group")}))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "snrna_ventricle_tests.csv", index=False)
    print(R.round(4).to_string(), flush=True)
    return d


def xenium():
    a = ad.read_h5ad(XEN, backed="r")
    o = a.obs[["replicate", "region", "sample", "group", "domain_annotated", "cell subtype", "level_2"]].copy()
    o.columns = ["section", "region", "donor", "condition", "domain", "subtype", "population"]
    for c in o.columns:
        o[c] = o[c].astype(str)
    o["dom"] = np.where(o.domain == "Striatal grey matter", "GM", np.where(o.domain == "Lateral ventricle", "LV", "other"))
    rows = []
    for (sec, dom), g in o[o.dom.isin(["GM", "LV"])].groupby(["section", "dom"]):
        ast = g[g.population == "Astrocytes"]; mic = g[g.population == "Microglia"]
        r = dict(section=sec, domain=dom, region=g.region.iloc[0], donor=g.donor.iloc[0], condition=g.condition.iloc[0],
                 n_cells=len(g), n_astro=len(ast), n_micro=len(mic),
                 ependymal_frac=float((g.population == "EpCs").mean()))
        for s in ASTRO:
            r[f"astro_{s}"] = float((ast.subtype == s).mean()) if len(ast) else np.nan
        for s in MICRO:
            r[f"micro_{s}"] = float((mic.subtype == s).mean()) if len(mic) else np.nan
        rows.append(r)
    X = pd.DataFrame(rows)
    X.to_csv(OUT / "xenium_domain_composition_per_section.csv", index=False)
    # paired LV vs GM
    W = X.pivot_table(index="section", columns="domain", values=[c for c in X.columns if c.startswith(("astro_", "micro_", "n_astro", "n_micro"))])
    pairs = []
    for c in [c for c in X.columns if c.startswith(("astro_", "micro_"))]:
        nmin = "n_astro" if c.startswith("astro") else "n_micro"
        ok = W[(nmin, "LV")].fillna(0) >= 20
        x = W.loc[ok, [(c, "GM"), (c, "LV")]].dropna()
        if len(x) >= 4:
            p = stats.wilcoxon(x[(c, "LV")], x[(c, "GM")]).pvalue
            pairs.append(dict(state=c, n_sections=len(x), median_GM=x[(c, "GM")].median(), median_LV=x[(c, "LV")].median(), p_wilcoxon=p))
    P = pd.DataFrame(pairs)
    if len(P):
        P["q_bh"] = bh(P.p_wilcoxon)
    P.to_csv(OUT / "xenium_lv_vs_gm_paired.csv", index=False)
    print(P.round(4).to_string(), flush=True)
    # co-occurrence of AR1 and AR2 > 10% per domain
    co = X[X.n_astro >= 20].assign(both=lambda d: (d.astro_AR1 > 0.1) & (d.astro_AR2 > 0.1),
                                   upr=lambda d: d.astro_AR1 > 0.1, reac=lambda d: d.astro_AR2 > 0.1)
    cos = co.groupby("domain")[["upr", "reac", "both"]].agg(["sum", "count"])
    cos.to_csv(OUT / "xenium_upr_reactive_cooccurrence_by_domain.csv")
    print(cos.to_string(), flush=True)
    # simulation: GM-only vs all-domain AR1/AR2 per section and the 10% call
    sim = []
    for sec, g in o.groupby("section"):
        out = dict(section=sec, region=g.region.iloc[0], donor=g.donor.iloc[0], condition=g.condition.iloc[0],
                   has_LV=bool((g.dom == "LV").sum() >= 50))
        for lab, gg in [("GM", g[g.dom == "GM"]), ("all", g)]:
            ast = gg[(gg.population == "Astrocytes") & (gg.subtype != "SVZCs")]
            f1, f2 = (ast.subtype == "AR1").mean(), (ast.subtype == "AR2").mean()
            out[f"AR1_{lab}"], out[f"AR2_{lab}"] = f1, f2
            out[f"call_{lab}"] = "UPR" if f1 > 0.1 else ("Reactive" if f2 > 0.1 else "Other")
        sim.append(out)
    S = pd.DataFrame(sim)
    S["call_changes"] = S.call_GM != S.call_all
    S.to_csv(OUT / "xenium_gm_vs_all_domains_classification.csv", index=False)
    print(S[["section", "has_LV", "AR1_GM", "AR1_all", "AR2_GM", "AR2_all", "call_GM", "call_all", "call_changes"]].round(3).to_string(), flush=True)
    return X, P, S


def figure(d, X, P, S):
    fig, axes = plt.subplots(1, 5, figsize=(21, 3.9), gridspec_kw={"width_ratios": [1, 1, 1, 1.5, 1]})
    fig.subplots_adjust(wspace=0.45)
    cd = d[(d.Region == "Caudate") & d.final_group.isin(["UPR", "Reactive", "Other"])]
    for ax, v, lab, let in [(axes[0], "ependymal_frac", "ependymal nuclei (fraction of all nuclei)", "a"),
                            (axes[1], "svzc_frac_astro", "SVZCs (fraction of astrocytes)", "b")]:
        ax.scatter(cd[v], cd.AR1, c=[GROUP_COLORS[g] for g in cd.final_group], s=22, edgecolor="white", lw=0.5, zorder=3)
        k = f"{DONOR}_Caudate"
        if k in cd.index:
            ax.annotate(anon(DONOR), (cd.loc[k, v], cd.loc[k, "AR1"]), xytext=(6, 4), textcoords="offset points", fontsize=7)
        r, p = stats.spearmanr(cd[v], cd.AR1)
        ax.set_xlabel(lab); ax.set_ylabel("AR1 fraction of astrocytes (SVZCs excluded)")
        ax.set_title(f"{let}  snRNA-seq caudate samples\nSpearman ρ = {r:.2f}, p = {p:.2f}", fontsize=8.5, loc="left")
    ax = axes[2]
    ax.scatter(cd.svzc_frac_astro, cd.MH_HSP, c=[GROUP_COLORS[g] for g in cd.final_group], s=22, edgecolor="white", lw=0.5, zorder=3)
    r, p = stats.spearmanr(cd.svzc_frac_astro, cd.MH_HSP, nan_policy="omit")
    ax.set_xlabel("SVZCs (fraction of astrocytes)"); ax.set_ylabel("MH_HSP fraction of microglia")
    ax.set_title(f"c  snRNA-seq caudate samples\nSpearman ρ = {r:.2f}, p = {p:.3f}", fontsize=8.5, loc="left")
    ax = axes[3]
    states = ["astro_AR1", "astro_AR2", "astro_SVZCs", "micro_MH-HSP", "micro_M1"]
    labs = ["AR1", "AR2", "SVZCs", "MH-HSP", "M1"]
    W = X.pivot_table(index="section", columns="domain", values=states + ["n_astro", "n_micro"])
    for i, (s, l) in enumerate(zip(states, labs)):
        nmin = "n_astro" if s.startswith("astro") else "n_micro"
        ok = W[(nmin, "LV")].fillna(0) >= 20
        x = W.loc[ok, [(s, "GM"), (s, "LV")]].dropna()
        for _, r in x.iterrows():
            ax.plot([i - 0.18, i + 0.18], [r[(s, "GM")], r[(s, "LV")]], color=GRID, lw=0.8, zorder=1)
        col = SUBTYPE_COLORS.get(l.replace("-", "_"), "#999999")
        ax.scatter(np.full(len(x), i - 0.18), x[(s, "GM")], s=14, color=col, edgecolor=INK, lw=0.3, zorder=3)
        ax.scatter(np.full(len(x), i + 0.18), x[(s, "LV")], s=14, color=col, edgecolor=INK, lw=0.3, marker="s", zorder=3)
        pr = P[P.state == s]
        if len(pr):
            ax.text(i, 1.02, f"q={pr.q_bh.iloc[0]:.2g}", ha="center", fontsize=6.5, color=MUTED,
                    transform=matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes))
    ax.set_xticks(range(len(labs)), [f"{l}\nGM | LV" for l in labs], fontsize=7)
    ax.set_ylabel("fraction within astrocytes / microglia")
    ax.set_title("d  Xenium, same section: lateral ventricle\n(squares) vs grey matter (circles)", fontsize=8.5, loc="left", pad=14)
    ax = axes[4]
    s = S.copy()
    ax.scatter(s.AR1_GM, s.AR1_all, c=np.where(s.has_LV, "#4d4d4d", "#bdbdbd"), s=18, zorder=3)
    lim = max(s.AR1_GM.max(), s.AR1_all.max()) * 1.05
    ax.plot([0, lim], [0, lim], color=GRID, lw=1); ax.axhline(0.1, color=MUTED, ls="--", lw=0.7); ax.axvline(0.1, color=MUTED, ls="--", lw=0.7)
    ax.set_xlabel("AR1 fraction, grey matter only"); ax.set_ylabel("AR1 fraction, all domains")
    ax.set_title(f"e  Xenium: including non-grey-matter tissue\ncall changes in {int(s.call_changes.sum())}/{len(s)} sections "
                 f"(dark = section with LV)", fontsize=8.5, loc="left")
    save_figure(fig, FIG / "F27_ventricle_niche")


def main():
    d = snrna()
    X, P, S = xenium()
    figure(d, X, P, S)
    print("done", flush=True)


if __name__ == "__main__":
    main()
