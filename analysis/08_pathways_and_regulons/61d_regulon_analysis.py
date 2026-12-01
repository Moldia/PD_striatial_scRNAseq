"""SCENIC step 4 of 4: regulon activity tests (Methods "Transcription Factors Analysis") and the Extended Data regulon panel.

Input: DATA/scenic_revision/<lineage>/{auc.csv.gz, obs_all.csv, consensus_regulons.csv} (steps 61a-c).

Each comparison (subpopulation X vs reference Y, both of the same cell type) is tested twice:
  - nuclei: Wilcoxon rank-sum per regulon, BH across regulons; effect = Cohen's d of the AUC values;
  - samples: per donor x region sample with >= 10 nuclei of X and of Y, mean AUC(X) - mean AUC(Y); Wilcoxon signed-rank
    across samples, BH across regulons; fraction of samples with a positive difference.
Up-regulated = nuclei FDR < 0.05 and d >= 0.3, and samples FDR < 0.05 (the sample-level test keeps donor-to-donor
variability, per the revision decision that the donor x region sample is the unit of replication).

Strategy 1, response-shared regulons: each response subpopulation against the homeostatic subpopulations of its cell type
  UPR:       AR1 vs A0; MH_HSP vs MH; PDAOPCs vs OPCs (OPCs-A/C/D); PDAOs (PDAO-1/2/3) vs MOLs (MOL-A/B/F/G)
  Reactive:  AR2 vs A0; M1 vs MH
  Control-like: the reverse (A0 vs AR1+AR2, MH vs MH_HSP+M1, OPCs vs PDAOPCs, MOLs vs PDAOs)
  shared = up in every comparison of the category (also reported: up in all but one).
Strategy 2, subpopulation-specific regulons: each subpopulation against all other nuclei of its cell type (astrocytes,
  microglia, oligodendrocytes, OPCs); specific = up in that subpopulation and in no other subpopulation of the cell type.

Outputs: results/61_regulons/{tests_all.csv, response_shared.csv, subpop_specific.csv, text_claims.csv,
  mean_auc_by_subpop.csv}; figures/61_regulons/F70_regulons.{pdf,png}
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import DATA, RESULTS, FIGURES
from style import apply_style, save_figure, heatmap, SUBTYPE_COLORS, GROUP_COLORS, CMAP_DIV

apply_style(font__size=6, axes__labelsize=6, xtick__labelsize=5.5, ytick__labelsize=5.5, axes__titlesize=6.5)
SD = DATA / "scenic_revision"
OUT = RESULTS / "61_regulons"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "61_regulons"; FIG.mkdir(parents=True, exist_ok=True)
MM = 1 / 25.4
FDR, DMIN, MIN_CELLS = 0.05, 0.3, 10

PDAO = ["PDAO-1", "PDAO-2", "PDAO-3"]; MOL = ["MOL-A", "MOL-B", "MOL-F", "MOL-G"]; OPC = ["OPCs-A", "OPCs-C", "OPCs-D"]
RESPONSE = {
    "UPR": [("AR1", ["AR1"], ["A0"], "Astrocytes"), ("MH-HSP", ["MH_HSP"], ["MH"], "Microglia"),
            ("PDAOPCs", ["PDAOPCs"], OPC, "Oligodendroglia"), ("PDAOs", PDAO, MOL, "Oligodendroglia")],
    "Reactive": [("AR2", ["AR2"], ["A0"], "Astrocytes"), ("M1", ["M1"], ["MH"], "Microglia")],
    "Control-like": [("A0", ["A0"], ["AR1", "AR2"], "Astrocytes"), ("MH", ["MH"], ["MH_HSP", "M1"], "Microglia"),
                     ("OPCs", OPC, ["PDAOPCs"], "Oligodendroglia"), ("MOLs", MOL, PDAO, "Oligodendroglia")],
}
CELLTYPE_LINEAGE = {"Astrocytes": "Astrocytes", "Microglia": "Microglia", "Oligodendrocytes": "Oligodendroglia",
                    "OPCs": "Oligodendroglia"}
# regulons named in the Results text (Reactive paragraph)
CLAIMS = {"M1": ["NFKB1", "NFKB2", "RELA", "RELB", "REL", "IRF8", "STAT2", "TFEC"],
          "AR2": ["STAT1", "ARID5A", "SREBF1", "EPAS1"]}


def load(lin):
    auc = pd.read_csv(SD / lin / "auc.csv.gz", index_col=0)
    auc.columns = [c.replace("(+)", "") for c in auc.columns]
    obs = pd.read_csv(SD / lin / "obs_all.csv", index_col=0).loc[auc.index]
    return auc, obs


def compare(auc, obs, a, b):
    """X = subpopulations in a, Y = in b (lists, or None = all other nuclei of the cell type)."""
    sp_ = obs.subpopulations.astype(str)
    ix = sp_.isin(a).values
    iy = sp_.isin(b).values if b is not None else ~ix
    X, Y = auc.values[ix], auc.values[iy]
    p = stats.mannwhitneyu(X, Y, axis=0).pvalue
    sd = np.sqrt(((len(X) - 1) * X.var(0, ddof=1) + (len(Y) - 1) * Y.var(0, ddof=1)) / (len(X) + len(Y) - 2))
    d = (X.mean(0) - Y.mean(0)) / np.where(sd > 0, sd, np.nan)
    # sample level
    g = pd.Series(np.where(ix, "x", np.where(iy, "y", "")), index=obs.index)
    keep = g != ""
    df = auc[keep].assign(_g=g[keep].values, _u=obs.unit[keep].values)
    n = df.groupby(["_u", "_g"]).size().unstack(fill_value=0)
    units = n.index[(n.get("x", 0) >= MIN_CELLS) & (n.get("y", 0) >= MIN_CELLS)]
    m = df[df._u.isin(units)].groupby(["_u", "_g"]).mean().unstack("_g")
    diff = np.vstack([(m[r]["x"] - m[r]["y"]).values for r in auc.columns]).T if len(units) else np.empty((0, auc.shape[1]))
    if len(units) >= 5:
        ps = stats.wilcoxon(diff, axis=0, zero_method="wilcox").pvalue
    else:
        ps = np.full(auc.shape[1], np.nan)
    res = pd.DataFrame({"regulon": auc.columns, "n_x": ix.sum(), "n_y": iy.sum(), "mean_x": X.mean(0),
                        "mean_y": Y.mean(0), "d": d, "p_cells": p, "n_samples": len(units),
                        "frac_samples_up": (diff > 0).mean(0) if len(units) else np.nan, "p_samples": ps})
    res["fdr_cells"] = multipletests(np.nan_to_num(res.p_cells, nan=1), method="fdr_bh")[1]
    res["fdr_samples"] = multipletests(np.nan_to_num(res.p_samples, nan=1), method="fdr_bh")[1]
    res["up"] = (res.fdr_cells < FDR) & (res.d >= DMIN) & (res.fdr_samples < FDR)
    return res


data = {lin: load(lin) for lin in ["Astrocytes", "Microglia", "Oligodendroglia"]}
for lin, (auc, obs) in data.items():
    print(lin, auc.shape, flush=True)

# mean AUC per subpopulation (for the heatmap)
means = []
for lin, (auc, obs) in data.items():
    means.append(auc.groupby(obs.subpopulations.astype(str).values).mean().assign(lineage=lin))
means = pd.concat(means)
means.to_csv(OUT / "mean_auc_by_subpop.csv")

tests = []
for cat, comps in RESPONSE.items():
    for name, a, b, lin in comps:
        auc, obs = data[lin]
        tests.append(compare(auc, obs, a, b).assign(strategy="response", category=cat, comparison=name,
                                                     x="+".join(a), y="+".join(b), lineage=lin))
for ct, lin in CELLTYPE_LINEAGE.items():
    auc, obs = data[lin]
    sel = (obs.population == ct).values
    a_, o_ = auc[sel], obs[sel]
    for s in sorted(o_.subpopulations.astype(str).unique()):
        tests.append(compare(a_, o_, [s], None).assign(strategy="specific", category=ct, comparison=s, x=s,
                                                       y=f"other {ct}", lineage=lin))
T = pd.concat(tests, ignore_index=True)
T.to_csv(OUT / "tests_all.csv", index=False)

# strategy 1: response-shared
rows = []
for cat, comps in RESPONSE.items():
    t = T[(T.strategy == "response") & (T.category == cat)]
    names = [c[0] for c in comps]
    up = t[t.up].groupby("regulon").comparison.apply(set)
    for reg, s in up.items():
        rows.append(dict(category=cat, regulon=reg, n_up=len(s), n_comparisons=len(names),
                         up_in=";".join(n for n in names if n in s),
                         shared=len(s) == len(names), shared_all_but_one=len(s) >= len(names) - 1 and len(names) > 2,
                         mean_d=t[(t.regulon == reg) & t.comparison.isin(s)].d.mean()))
S1 = pd.DataFrame(rows).sort_values(["category", "n_up", "mean_d"], ascending=[True, False, False])
S1.to_csv(OUT / "response_shared.csv", index=False)

# strategy 2: subpopulation-specific
t = T[T.strategy == "specific"]
up = t[t.up]
cnt = up.groupby(["category", "regulon"]).size()
spec = up[[cnt[(c, r)] == 1 for c, r in zip(up.category, up.regulon)]].sort_values(["comparison", "d"], ascending=[True, False])
spec.to_csv(OUT / "subpop_specific.csv", index=False)

# text claims
cl = []
for sub_, tfs in CLAIMS.items():
    for tf in tfs:
        for strat, comp in [("response", sub_), ("specific", sub_)]:
            r = T[(T.strategy == strat) & (T.comparison == comp) & (T.regulon == tf)]
            if r.empty:
                cl.append(dict(subpop=sub_, TF=tf, test=strat, regulon_found=False)); continue
            r = r.iloc[0]
            cl.append(dict(subpop=sub_, TF=tf, test=f"{r.x} vs {r.y}", regulon_found=True, d=r.d, fdr_cells=r.fdr_cells,
                           n_samples=r.n_samples, frac_samples_up=r.frac_samples_up, fdr_samples=r.fdr_samples, up=r.up,
                           specific=bool(((spec.comparison == comp) & (spec.regulon == tf)).any())))
CL = pd.DataFrame(cl)
CL.to_csv(OUT / "text_claims.csv", index=False)
print(CL.to_string(), flush=True)
print(S1[S1.shared | S1.shared_all_but_one].to_string(), flush=True)
print(spec.groupby("comparison").regulon.apply(lambda s: ", ".join(s[:8])).to_string(), flush=True)

# ---------------- figure (layout in mm) ----------------
ORDER = {"Astrocytes": ["A0", "AR1", "AR2", "WMAs", "ARPs", "SVZCs"], "Microglia": ["MH", "MH_HSP", "M1", "DAM"]}
CLAIM_KEY = {"Astrocytes": "AR2", "Microglia": "M1"}
FW, FH = 183, 92
CW, RH, TOP = 3.3, 2.15, 8          # cell width, row height, top margin (mm)
fig = plt.figure(figsize=(FW * MM, FH * MM))


def axmm(x, y, w, h):
    """axes from mm (x from left, y from top)."""
    return fig.add_axes([x / FW, 1 - (y + h) / FH, w / FW, h / FH])


def cbar(qm, x, y, label):
    cax = axmm(x, y, 1.6, 14)
    cb = fig.colorbar(qm, cax=cax)
    cb.set_label(label, fontsize=5.5); cb.ax.tick_params(labelsize=5, length=1.5)


# A: subpopulation-specific regulons (top 5 by d per subpopulation) + regulons named in the text (bold, below the line)
xa = {"Astrocytes": 14, "Microglia": 60}
for ct, subs in ORDER.items():
    regs = []
    for s in subs:
        regs += [x for x in spec[(spec.category == ct) & (spec.comparison == s)].regulon.tolist()[:5] if x not in regs]
    n_top = len(regs)
    claimed = [tf for tf in CLAIMS[CLAIM_KEY[ct]] if tf in means.columns and tf in T[T.category == ct].regulon.values]
    regs += [tf for tf in claimed if tf not in regs]
    M = means.loc[subs, regs].T
    Z = M.sub(M.mean(1), axis=0).div(M.std(1).replace(0, np.nan), axis=0)
    ax = axmm(xa[ct], TOP, CW * len(subs), RH * len(regs))
    qm = heatmap(ax, Z.values, cmap=CMAP_DIV, vmin=-2, vmax=2)
    ax.set_xticks(range(len(subs)), [s.replace("_", "-") for s in subs], rotation=90)
    ax.set_yticks(range(len(regs)), regs)
    for lab in ax.get_yticklabels():
        if lab.get_text() in claimed:
            lab.set_fontweight("bold")
    if n_top < len(regs):
        ax.axhline(n_top - 0.5, color="k", lw=0.6, ls=(0, (2, 1)))
    ax.set_title(ct, loc="left", pad=2)
    ax.tick_params(length=0)
cbar(qm, 76, TOP, "mean AUC (z across\nsubpopulations)")
fig.text(1 / FW, 1 - 3 / FH, "A", fontsize=8, fontweight="bold", va="top")

# B: response-shared regulons, each regulon once (first category in UPR, Reactive, Control-like order)
cats = ["UPR", "Reactive", "Control-like"]
show, seen = [], set()
for cat in cats:
    s = S1[(S1.category == cat) & (S1.shared | S1.shared_all_but_one)].sort_values("mean_d", ascending=False)
    lim = 12 if cat == "Reactive" else 8
    for r in s.regulon.tolist():
        if r not in seen and sum(c == cat for c, _ in show) < lim:
            show.append((cat, r)); seen.add(r)
comps = [(cat, c[0]) for cat in cats for c in RESPONSE[cat]]
D = np.full((len(show), len(comps)), np.nan); U = np.zeros_like(D, bool)
for i, (_, reg) in enumerate(show):
    for j, (c2, comp) in enumerate(comps):
        r = T[(T.strategy == "response") & (T.category == c2) & (T.comparison == comp) & (T.regulon == reg)]
        if len(r):
            D[i, j], U[i, j] = r.d.iloc[0], r.up.iloc[0]
xb = 122
ax = axmm(xb, TOP, CW * len(comps), RH * len(show))
ax.set_facecolor("#f0f0f0")
qm = heatmap(ax, D, cmap=CMAP_DIV, vmin=-1.5, vmax=1.5)
yy, xx = np.where(U)
ax.scatter(xx, yy, s=2.5, c="k", marker="o", lw=0)
ax.set_yticks(range(len(show)), [r for _, r in show])
ax.set_xticks(range(len(comps)), [c for _, c in comps], rotation=90)
ax.tick_params(length=0)
b = 0
for cat in cats[:-1]:
    b += len(RESPONSE[cat]); ax.axvline(b - 0.5, color="white", lw=1.2)
rb = np.cumsum([sum(c == cat for c, _ in show) for cat in cats])
for y_ in rb[:-1]:
    ax.axhline(y_ - 0.5, color="white", lw=1.2)
# category labels: on top (comparison blocks) and left of the row blocks
b0 = 0
for cat in cats:
    n = len(RESPONSE[cat])
    ax.text(b0 + (n - 1) / 2, -0.9, cat, ha="center", va="bottom", fontsize=5.5)
    b0 += n
y0 = 0
for cat, y1 in zip(cats, rb):
    ax.text(-4.3, (y0 + y1 - 1) / 2, cat, rotation=90, ha="center", va="center", fontsize=5.5)
    ax.plot([-3.8] * 2, [y0 - 0.3, y1 - 0.7], color="k", lw=0.5, clip_on=False)
    y0 = y1
cbar(qm, xb + CW * len(comps) + 3, TOP, "Cohen's d vs\nhomeostatic")
fig.text(xb / FW, 1 - (TOP + RH * len(show) + 13) / FH,
         "dot, up-regulated (nuclei FDR < 0.05, d ≥ 0.3; samples FDR < 0.05)\ngrey, regulon not recovered in that cell type",
         fontsize=5, va="top")
fig.text((xb - 27) / FW, 1 - 3 / FH, "B", fontsize=8, fontweight="bold", va="top")
save_figure(fig, FIG / "F70_regulons", bbox_inches=None)
print("saved", flush=True)
