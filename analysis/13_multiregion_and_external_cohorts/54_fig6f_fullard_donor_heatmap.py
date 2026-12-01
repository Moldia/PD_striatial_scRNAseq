"""Fig. 6F: donor x region heatmaps of the external multi-region cohorts (Fullard 2024, 5 regions; Menon 2026, 4 regions)
in the layout of the v1 manuscript panel (cell-type header, program sub-header, donor group / pathology stage / disease
strips, one sequential colour scale per program family: greens for UPR, pinks for Reactive).

Values: donor x region mean module scores, astrocyte UPR m1 and Reactive m22, microglia UPR m9 and Reactive m5 (the modules
of Fig. 6E). Fullard: step 16 (results/16_module_consistency/fullard2024_multiregion__unit_scores.csv); Menon: step 30
(results/30_menon2026/unit_scores.csv). Each module is z-scored within region across the cohort's donors and clipped to
+-2. v1 coloured the share of cells per state instead; the revised figure uses the module scores of panels E-G.
Grey = no nuclei of that cell type in that region.
Donor group: the score-based rule of the revised classification (step 03, schemes S3a/S5b: astrocyte UPR m1 and Reactive m22
against a control-referenced threshold), applied per donor because rows are donors: donor score = mean of the donor's
within-region z across its regions; threshold = 90th percentile of the cohort's control donors; UPR above threshold only ->
UPR, Reactive only -> Reactive, both -> Both, neither -> Homeostatic. The same call per donor x region unit (threshold =
control 90th percentile within the region) is written to the CSV. The step-03 consensus itself cannot be transferred: most
of its schemes use the AR1/AR2 fractions of our own subclustering.
Rows: controls on top, then PD; within each, by donor group, then average-linkage clustering (optimal leaf order).
Stage: Fullard LB Braak (path_braak_lb, 0-6); Menon Unified LB Stage (0, IIa, III, IV; donor_metadata.csv).
Outputs figures/54_fig6f/F60_fig6f_fullard_donor_heatmap, F61_fig6f_menon_donor_heatmap (PDF + PNG),
results/54_fig6f/{fullard,menon}_values.csv (heatmap values, strips and donor group), {fullard,menon}_unit_groups.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.cluster import hierarchy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, CONDITION_COLORS, POPULATION_COLORS, GROUP_COLORS

OUT = RESULTS / "54_fig6f"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "54_fig6f"; FIG.mkdir(parents=True, exist_ok=True)
FS = 6
VLIM = 2.0
Q_CTRL = 0.90
# (cell type, header, colour map); the program keys below map each cohort's table onto these
PROGS = [("Astrocytes", "UPR (m1)", "YlGn"), ("Astrocytes", "Reactive (m22)", "RdPu"),
         ("Microglia", "UPR (m9)", "YlGn"), ("Microglia", "Reactive (m5)", "RdPu")]
GROUPS = ["Homeostatic", "UPR", "Reactive", "Both"]
GCOL = {"Homeostatic": GROUP_COLORS["Other"], "UPR": GROUP_COLORS["UPR"], "Reactive": GROUP_COLORS["Reactive"],
        "Both": "#c8372d", "Unclassified": "#ffffff"}   # Both: the red of v1's "Both+"
COHORTS = {
    "fullard": dict(name="Fullard 2024", stem="F60_fig6f_fullard_donor_heatmap", stage_label="LB Braak",
                    regions=["dorsal motor nucleus of vagus nerve", "medial globus pallidus", "primary motor cortex",
                             "prefrontal cortex", "primary visual cortex"],
                    ab=["DMNX", "GPi", "M1 ctx", "PFC", "V1"]),
    "menon": dict(name="Menon 2026", stem="F61_fig6f_menon_donor_heatmap", stage_label="Unified LB",
                  regions=["PUT", "SN", "CING", "MTG"], ab=["PUT", "SN", "CING", "MTG"]),
}
MENON_STAGE = {"0. No Lewy bodies": "0", "lla. Brainstem Predominant": "IIa", "lll. Brainstem/Limbic": "III",
               "lV. Neocortical": "IV"}


def stage_colour(cohort, s):
    if pd.isna(s):
        return "#ffffff"
    if cohort == "fullard":
        return plt.cm.Greys(0.08 + 0.13 * int(s))
    return plt.cm.Greys({"0": 0.08, "IIa": 0.35, "III": 0.6, "IV": 0.9}[s])


def load_fullard(cfg):
    u = pd.read_csv(RESULTS / "16_module_consistency" / "fullard2024_multiregion__unit_scores.csv")
    u["donor"] = u.unit.str.split("|").str[0]
    key = {("Astrocytes", "UPR (m1)"): "UPR (m1)", ("Astrocytes", "Reactive alt (m22)"): "Reactive (m22)",
           ("Microglia", "UPR (m9)"): "UPR (m9)", ("Microglia", "Reactive (m5)"): "Reactive (m5)"}
    u["prog"] = [key.get((c, m)) for c, m in zip(u.celltype, u.module)]
    long = u.dropna(subset=["prog"]).rename(columns={"score_z": "score"})[["donor", "celltype", "prog", "region", "score"]]
    cond = u.drop_duplicates("donor").set_index("donor").condition
    c = pd.read_parquet(RESULTS / "06_external" / "fullard2024_multiregion" / "cell_scores.parquet",
                        columns=["donor", "path_braak_lb"])
    stage = c.drop_duplicates("donor").set_index("donor").path_braak_lb
    return long, cond, stage


def load_menon(cfg):
    u = pd.read_csv(RESULTS / "30_menon2026" / "unit_scores.csv")
    cols = {"Astrocytes": [("score_upr", "UPR (m1)"), ("score_reactive_m22", "Reactive (m22)")],
            "Microglia": [("score_upr", "UPR (m9)"), ("score_reactive", "Reactive (m5)")]}
    long = pd.concat([u[u.given_celltype == ct].assign(celltype=ct, prog=p, score=u[col])
                      for ct, l in cols.items() for col, p in l])[["donor", "celltype", "prog", "region", "score"]]
    cond = u.drop_duplicates("donor").set_index("donor").pd.map({1: "PD", 0: "Control"})
    meta = pd.read_csv(RESULTS / "30_menon2026" / "donor_metadata.csv").set_index("BannerID")
    stage = meta["Unified LB Stage"].map(MENON_STAGE)
    return long, cond, stage


def call(upr, rea, tu, tr):
    g = np.select([(upr > tu) & (rea > tr), upr > tu, rea > tr], ["Both", "UPR", "Reactive"], "Homeostatic")
    return pd.Series(g, index=upr.index).where(upr.notna() & rea.notna(), "Unclassified")


def build(cohort):
    cfg = COHORTS[cohort]
    long, cond, stage = (load_fullard if cohort == "fullard" else load_menon)(cfg)
    long["z"] = long.groupby(["celltype", "prog", "region"]).score.transform(lambda v: (v - v.mean()) / v.std())
    V = pd.concat([long[(long.celltype == ct) & (long.prog == p)].pivot_table(index="donor", columns="region", values="z")
                   .reindex(columns=cfg["regions"]) for ct, p, _ in PROGS], axis=1,
                  keys=[f"{ct}|{p}" for ct, p, _ in PROGS])
    cond, stage = cond.reindex(V.index), stage.reindex(V.index)
    # donor group: astrocyte UPR m1 / Reactive m22, donor mean of within-region z, control 90th percentile
    upr, rea = V["Astrocytes|UPR (m1)"].mean(1), V["Astrocytes|Reactive (m22)"].mean(1)
    ctrl = cond == "Control"
    tu, tr = upr[ctrl].quantile(Q_CTRL), rea[ctrl].quantile(Q_CTRL)
    group = call(upr, rea, tu, tr)
    # the same rule per donor x region unit (reported, not drawn)
    a = long[long.celltype == "Astrocytes"].pivot_table(index=["donor", "region"], columns="prog", values="z")
    a["condition"] = a.index.get_level_values(0).map(cond)
    a["group"] = "Unclassified"
    for reg, x in a.groupby(level="region"):
        c = x.condition == "Control"
        a.loc[x.index, "group"] = call(x["UPR (m1)"], x["Reactive (m22)"], x.loc[c, "UPR (m1)"].quantile(Q_CTRL),
                                       x.loc[c, "Reactive (m22)"].quantile(Q_CTRL))
    a.to_csv(OUT / f"{cohort}_unit_groups.csv")
    order = []
    for cnd in ["Control", "PD"]:
        for g in GROUPS + ["Unclassified"]:
            d = V[(cond == cnd) & (group == g)]
            if len(d) > 2:
                Z = hierarchy.linkage(d.fillna(0).clip(-VLIM, VLIM).values, "average", optimal_ordering=True)
                d = d.iloc[hierarchy.leaves_list(Z)]
            order += list(d.index)
    V, cond, stage, group = V.loc[order], cond.loc[order], stage.loc[order], group.loc[order]
    out = V.copy(); out.columns = [f"{a_}|{dict(zip(cfg['regions'], cfg['ab']))[b_]}" for a_, b_ in out.columns]
    out.insert(0, "donor_group", group); out.insert(0, "stage", stage); out.insert(0, "condition", cond)
    out["astro_upr_donor_mean_z"], out["astro_reactive_donor_mean_z"] = upr.loc[order], rea.loc[order]
    out.attrs["thr"] = (tu, tr)
    out.to_csv(OUT / f"{cohort}_values.csv")
    print(cfg["name"], "thresholds (UPR, Reactive):", round(tu, 3), round(tr, 3))
    print(pd.crosstab(cond, group).to_string(), flush=True)
    return V, cond, stage, group


def draw(cohort, V, cond, stage, group):
    cfg = COHORTS[cohort]
    nreg = len(cfg["regions"])
    n = len(V)
    rh, cw = 0.027, max(0.13, 0.65 / nreg)        # row height, column width (inches); program block >= 0.65 in
    left, strip, gap, blockgap = 0.32, 0.08, 0.04, 0.07
    top, bottom = 0.55, 0.42
    hm_w = cw * 2 * nreg
    W = left + 3 * (strip + 0.015) + gap + 2 * hm_w + blockgap + 1.25
    H = top + n * rh + bottom
    fig = plt.figure(figsize=(W, H))
    y0, hh = bottom / H, n * rh / H

    def axes(x, w):
        return fig.add_axes([x / W, y0, w / W, hh])

    x = left
    for lab, colours in [("Donor group", [GCOL[g] for g in group]),
                         (cfg["stage_label"], [stage_colour(cohort, s) for s in stage]),
                         ("Disease", [CONDITION_COLORS[c] for c in cond])]:
        ax = axes(x, strip)
        ax.imshow(np.array([matplotlib.colors.to_rgb(c) for c in colours])[:, None, :], aspect="auto", interpolation="none")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.text(0, -1.5, lab, rotation=90, ha="center", va="bottom", fontsize=FS)
        x += strip + 0.015
    fig.text(left / W - 0.004, y0 + hh / 2, f"{cfg['name']} donors (n = {n})", rotation=90, ha="right", va="center",
             fontsize=FS)
    x += gap
    nctrl = int((cond == "Control").sum())
    qms = {}
    for ct in ["Astrocytes", "Microglia"]:
        ax = axes(x, hm_w)
        for k, (_, head, cmap) in enumerate([p for p in PROGS if p[0] == ct]):
            M = V[f"{ct}|{head}"].values.clip(-VLIM, VLIM)
            cm = plt.get_cmap(cmap).copy(); cm.set_bad("#d9d9d9")
            qms[cmap] = ax.pcolormesh(np.arange(nreg * k, nreg * (k + 1) + 1) - 0.5, np.arange(n + 1) - 0.5,
                                      np.ma.masked_invalid(M), cmap=cm, vmin=-VLIM, vmax=VLIM, edgecolors="none")
            ax.text(nreg * k + (nreg - 1) / 2, -0.5 - 0.09 / rh, head, ha="center", va="bottom", fontsize=FS,
                    color="white", fontweight="bold")
        ax.set_xlim(-0.5, 2 * nreg - 0.5); ax.set_ylim(n - 0.5, -0.5)
        ax.axvline(nreg - 0.5, color="white", lw=1.2)
        ax.axhline(nctrl - 0.5, color="white", lw=1.2)
        ax.set_yticks([])
        ax.set_xticks(range(2 * nreg), cfg["ab"] * 2, rotation=90, fontsize=FS)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.add_patch(plt.Rectangle((-0.5, -0.5 - 0.42 / rh), 2 * nreg, 0.42 / rh, color=POPULATION_COLORS[ct],
                                   clip_on=False, lw=0))
        ax.text(nreg - 0.5, -0.5 - 0.30 / rh, ct, ha="center", va="center", fontsize=FS + 2, color="white",
                fontweight="bold")
        x += hm_w + blockgap
    x += 0.1
    for i, (cmap, lab) in enumerate([("YlGn", "UPR module score\n(z within region)"),
                                     ("RdPu", "Reactive module score\n(z within region)")]):
        cax = fig.add_axes([x / W, y0 + hh - (0.05 + i * 1.0) / H - 0.6 / H, 0.09 / W, 0.6 / H])
        cb = fig.colorbar(qms[cmap], cax=cax); cb.ax.tick_params(labelsize=FS - 0.5, length=2)
        cb.set_ticks([-2, -1, 0, 1, 2]); cb.set_label(lab, fontsize=FS)
    leg = dict(loc="upper left", frameon=False, fontsize=FS, title_fontsize=FS, handlelength=1, handleheight=0.8,
               alignment="left")
    leg_y = y0 + hh - 1.8 / H
    present = [g for g in GROUPS if (group == g).any()]
    fig.legend(handles=[Patch(color=GCOL[g], label=g) for g in present], title="Donor group",
               bbox_to_anchor=(x / W - 0.01, leg_y), **leg)
    stages = [s for s in MENON_STAGE.values() if (stage == s).any()] if cohort == "menon" \
        else sorted(int(s) for s in stage.dropna().unique())
    fig.legend(handles=[Patch(facecolor=stage_colour(cohort, s), edgecolor="#bdbdbd", lw=0.3, label=str(s))
                        for s in stages], title=cfg["stage_label"], bbox_to_anchor=(x / W + 0.62 / W, leg_y), ncol=2,
               columnspacing=0.6, **leg)
    fig.legend(handles=[Patch(color=CONDITION_COLORS[c], label=c) for c in ["Control", "PD"]] +
               [Patch(color="#d9d9d9", label="no nuclei")], title="Disease",
               bbox_to_anchor=(x / W - 0.01, leg_y - 0.62 / H), **leg)
    save_figure(fig, FIG / cfg["stem"])
    plt.close(fig)


def main():
    apply_style()
    for cohort in COHORTS:
        draw(cohort, *build(cohort))


if __name__ == "__main__":
    main()
