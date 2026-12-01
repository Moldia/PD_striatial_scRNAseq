"""Braak columns after metadata v2 (2026-10-14).

The legacy single-value 'Braak Stage' column is deprecated (Metadata_consolidation_methods.pdf, section 7): for Harvard
donors it records the neurofibrillary (tau) stage, for UK-BB donors the Lewy-body stage. Analyses must use
'LBD Braak' (Lewy body) and 'NFT Braak' (tau). This script:
 1. Quantifies how the legacy column relates to LBD/NFT Braak in the 56-donor cohort (what an analysis that used it
    actually measured).
 2. Redoes the snRNA-seq "glial composition across Braak LB stages" analysis (manuscript Fig. 1D / 5A) with LBD Braak:
    per donor x region CLR within each population, stage means (stages with >= 2 donors), Spearman of CLR vs stage per
    region and for both regions averaged per donor (one value per donor), with BH correction. Repeated with NFT Braak, and with the legacy column for comparison only.
 3. Revised donor groups across LBD Braak and NFT Braak stages (manuscript Fig. 5A-B / 4B-type summaries), Kruskal-Wallis
    of stage by group (PD units).
Outputs results/19_braak/*.csv and figures/19_braak/*.pdf|png (F23 all columns; F23b Lewy body only, Response Figure 5)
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
from common import RESULTS, FIGURES, METADATA_XLSX, load_cell_obs, load_metadata, bh, GROUP_COLORS_PAPER
from style import apply_style, save_figure, CMAP_DIV, BRAAK_COLORS, heatmap
apply_style()

OUT = RESULTS / "19_braak"
FIG = FIGURES / "19_braak"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
PSEUDO = 0.5
KEY = ["A0", "AR1", "AR2", "MH", "MH_HSP", "M1", "DAM", "MOL-A", "PDAO-1", "PDAO-2", "OPCs-A", "PDAOPCs"]


def clr(counts):
    lg = np.log(counts + PSEUDO)
    return lg.sub(lg.mean(axis=1), axis=0)


def legacy_column():
    """Read the deprecated column ONLY for the comparison in part 1."""
    raw = pd.read_excel(METADATA_XLSX, sheet_name=0)
    raw["Subject"] = raw["Subject ID"].astype(str)
    v = raw.set_index("Subject")["Braak Stage"]
    return pd.to_numeric(v.astype(str).str.extract(r"(\d+)")[0], errors="coerce")


def main():
    meta = load_metadata()
    meta["legacy_braak"] = legacy_column().reindex(meta.index)

    # 1. legacy vs NFT / LBD ------------------------------------------------------------------------------------------
    rows = []
    for s, r in meta.iterrows():
        rows.append(dict(Subject=s, origin=r.origin, condition=r.condition, legacy_braak=r.legacy_braak,
                         nft_braak=r.nft_braak, lbd_braak=r.lbd_braak))
    L = pd.DataFrame(rows)
    L.to_csv(OUT / "legacy_vs_nft_lbd_per_donor.csv", index=False)
    summ = []
    for origin, g in list(L.groupby("origin")) + [("All", L)]:
        for col in ["nft_braak", "lbd_braak"]:
            ok = g[["legacy_braak", col]].dropna()
            summ.append(dict(origin=origin, compared_with=col, n_both=len(ok), n_equal=int((ok.legacy_braak == ok[col]).sum()),
                             n_legacy_only=int(g.legacy_braak.notna().sum() - len(ok))))
    pd.DataFrame(summ).to_csv(OUT / "legacy_concordance_summary.csv", index=False)
    print(pd.DataFrame(summ).to_string(), flush=True)

    # 2. composition across stages --------------------------------------------------------------------------------------
    obs = load_cell_obs()
    unit_meta = obs.drop_duplicates("unit").set_index("unit")[["Subject", "Region", "Condition"]]
    stage_cols = {"lbd_braak": "LBD Braak", "nft_braak": "NFT Braak", "legacy_braak": "legacy Braak Stage (deprecated)"}
    res, means = [], []
    for pop, g in obs.groupby("population"):
        cnt = pd.crosstab(g["unit"], g["subpopulations"])
        cnt = cnt[cnt.sum(axis=1) >= 20]
        if cnt.shape[1] < 2:
            continue
        z = clr(cnt)
        z = z.join(unit_meta)
        for col, lab in stage_cols.items():
            z["stage"] = z["Subject"].map(meta[col])
            for region in ["Putamen", "Caudate", "Both"]:
                zz = z if region == "Both" else z[z.Region == region]
                zz = zz.dropna(subset=["stage"])
                # "Both": regions averaged per donor, so that each donor counts once (until 2026-10-30 the two regions
                # entered as separate units and donors with both regions were counted twice)
                tz = zz.groupby("Subject")[list(cnt.columns) + ["stage"]].mean() if region == "Both" else zz
                for sub in cnt.columns:
                    if zz["stage"].nunique() < 3:
                        continue
                    r, p = stats.spearmanr(tz["stage"], tz[sub])
                    res.append(dict(stage_column=col, population=pop, subpopulation=sub, region=region,
                                    n_units=len(zz), n_donors=zz.Subject.nunique(), rho=r, p=p))
                # stage means (donors per stage >= 2), both regions pooled at donor level
                if region == "Both":
                    d = zz.groupby("Subject")[list(cnt.columns) + ["stage"]].mean()
                    keep = d["stage"].value_counts()
                    keep = keep[keep >= 2].index
                    m = d[d.stage.isin(keep)].groupby("stage")[list(cnt.columns)].mean()
                    m = m.reset_index().melt(id_vars="stage", var_name="subpopulation", value_name="mean_clr")
                    m["stage_column"] = col
                    m["population"] = pop
                    m["n_donors"] = m["stage"].map(d["stage"].value_counts())
                    means.append(m)
    R = pd.DataFrame(res)
    R["q_bh_within_column_region"] = R.groupby(["stage_column", "region"])["p"].transform(lambda p: bh(p.values))
    R.to_csv(OUT / "composition_vs_stage_spearman.csv", index=False)
    M = pd.concat(means)
    M.to_csv(OUT / "composition_stage_means.csv", index=False)
    top = R[(R.region == "Both")].sort_values("p").groupby("stage_column").head(8)
    print(top.round(4).to_string(), flush=True)

    # 3. donor groups across stages ------------------------------------------------------------------------------------
    groups = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)["final_group"]
    U = unit_meta.join(groups.rename("group"))
    U = U[U.group.isin(["UPR", "Reactive", "Other"])]
    for col in ["lbd_braak", "nft_braak"]:
        U[col] = U.Subject.map(meta[col])
    tests = []
    for col in ["lbd_braak", "nft_braak"]:
        for cond, g in [("PD", U[U.Condition == "PD"]), ("all", U)]:
            gg = g.dropna(subset=[col])
            samples = [x[col].values for _, x in gg.groupby("group")]
            p = stats.kruskal(*samples).pvalue if len(samples) > 1 else np.nan
            tests.append(dict(stage_column=col, units=cond, n_units=len(gg), n_missing=int(g[col].isna().sum()),
                              **{f"median_{k}": v[col].median() for k, v in gg.groupby("group")}, p_kruskal=p))
    T = pd.DataFrame(tests)
    T.to_csv(OUT / "group_vs_stage_tests.csv", index=False)
    print(T.round(4).to_string(), flush=True)
    counts = pd.concat({col: pd.crosstab([U.Condition, U[col]], U.group) for col in ["lbd_braak", "nft_braak"]})
    counts.to_csv(OUT / "group_counts_by_stage.csv")
    pd_stage = meta[meta.condition == "PD"]["lbd_braak"].value_counts(dropna=False).sort_index()
    pd_stage.to_csv(OUT / "pd_donors_per_lbd_braak_stage.csv")
    print("PD donors per LBD Braak stage:\n", pd_stage.to_string(), flush=True)

    # figure ----------------------------------------------------------------------------------------------------------
    fig = plt.figure(figsize=(16, 9.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.15], hspace=0.45, wspace=0.35)
    ax = fig.add_subplot(gs[0, 0])
    for col, mk, c in [("nft_braak", "o", BRAAK_COLORS["NFT Braak"]), ("lbd_braak", "s", BRAAK_COLORS["LBD Braak"])]:
        ok = L[["legacy_braak", col]].dropna()
        jit = np.random.default_rng(0).normal(0, 0.08, (len(ok), 2))
        ax.scatter(ok[col] + jit[:, 0], ok.legacy_braak + jit[:, 1], marker=mk, s=28, alpha=.7, color=c,
                   label=f"{'NFT' if col == 'nft_braak' else 'LBD'} Braak (equal {int((ok.legacy_braak == ok[col]).sum())}/{len(ok)})")
    ax.plot([0, 6], [0, 6], ls="--", c="grey", lw=.8)
    ax.set_xlabel("NFT / LBD Braak (v2)"); ax.set_ylabel("legacy 'Braak Stage'")
    ax.set_title("a  Legacy column vs the two Braak scales\n(56-donor cohort)", loc="left", fontsize=11)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax = fig.add_subplot(gs[0, 1])
    for k, (col, lab) in enumerate([("lbd_braak", "LBD Braak"), ("nft_braak", "NFT Braak")]):
        d = meta[meta.condition == "PD"][col].value_counts().sort_index()
        ax.bar(d.index + (k - .5) * .38, d.values, width=.38, color=[BRAAK_COLORS["LBD Braak"], BRAAK_COLORS["NFT Braak"]][k], label=lab)
    ax.set_xlabel("stage"); ax.set_ylabel("PD donors"); ax.legend(frameon=False, fontsize=8)
    ax.set_title("b  PD donors per stage", loc="left", fontsize=11)
    ax = fig.add_subplot(gs[0, 2])
    sub = U[U.Condition == "PD"].dropna(subset=["lbd_braak"])
    ct = pd.crosstab(sub.lbd_braak, sub.group).reindex(columns=["Other", "Reactive", "UPR"], fill_value=0)
    bottom = np.zeros(len(ct))
    for gname in ct.columns:
        ax.bar(ct.index, ct[gname], bottom=bottom, color=GROUP_COLORS_PAPER[gname], label=gname, edgecolor="white", lw=.5)
        bottom += ct[gname].values
    p = T[(T.stage_column == "lbd_braak") & (T.units == "PD")].p_kruskal.iloc[0]
    ax.set_xlabel("LBD Braak stage"); ax.set_ylabel("PD donor × region samples")
    ax.set_title(f"c  Revised groups across LBD Braak (PD)\nKruskal–Wallis p = {p:.2f}", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8)
    for j, col in enumerate(["lbd_braak", "nft_braak", "legacy_braak"]):
        ax = fig.add_subplot(gs[1, j])
        m = M[(M.stage_column == col) & (M.subpopulation.isin(KEY))]
        piv = m.pivot_table(index="subpopulation", columns="stage", values="mean_clr").reindex([k for k in KEY if k in m.subpopulation.unique()])
        piv = piv.sub(piv.mean(1), axis=0).div(piv.std(1) + 1e-9, axis=0)
        im = heatmap(ax, piv.values, cmap=CMAP_DIV, vmin=-2, vmax=2)
        ax.set_yticks(range(len(piv))); ax.set_yticklabels(piv.index, fontsize=8)
        ax.set_xticks(range(piv.shape[1])); ax.set_xticklabels([f"{int(s)}" for s in piv.columns], fontsize=8)
        rr = R[(R.stage_column == col) & (R.region == "Both")].set_index("subpopulation")
        for i, s in enumerate(piv.index):
            if s in rr.index and rr.loc[s, "q_bh_within_column_region"] < 0.05:
                ax.text(piv.shape[1] - .45, i, "*", va="center", fontsize=10)
        ax.set_xlabel(stage_cols[col])
        ax.set_title(f"{'def'[j]}  Composition (CLR, z across stages)", loc="left", fontsize=11)
    fig.colorbar(im, ax=fig.axes[-3:], shrink=.6, label="z (mean CLR)")
    fig.suptitle("Braak columns after metadata v2: legacy 'Braak Stage' replaced by LBD Braak and NFT Braak", fontsize=13, x=.01, ha="left")
    save_figure(fig, FIG / "F23_braak_columns_v2")

    # Response Figure 5: Lewy body staging only (PD donors, groups in PD and control samples, composition) ------------
    fig = plt.figure(figsize=(15, 4.6))
    gs = fig.add_gridspec(1, 4, width_ratios=[0.8, 1, 0.9, 1.25], wspace=0.6)
    ax = fig.add_subplot(gs[0, 0])
    d = meta[meta.condition == "PD"].lbd_braak.value_counts().sort_index()
    nmiss = int(meta[meta.condition == "PD"].lbd_braak.isna().sum())
    ax.bar(d.index, d.values, width=.6, color=BRAAK_COLORS["LBD Braak"])
    for x, v in d.items():
        ax.text(x, v + .2, str(v), ha="center", fontsize=8)
    ax.set_xticks(range(0, 7)); ax.set_xlim(-.5, 6.5)
    ax.set_xlabel("LB Braak stage"); ax.set_ylabel("PD donors")
    ax.set_title(f"a  PD donors per LB Braak stage\n(not staged: {nmiss})", loc="left", fontsize=11)

    def group_bars(ax, ct, xlabels, ylabel):
        bottom = np.zeros(len(ct))
        for gname in ["Other", "Reactive", "UPR"]:
            v = ct[gname].values if gname in ct else np.zeros(len(ct))
            ax.bar(range(len(ct)), v, bottom=bottom, color=GROUP_COLORS_PAPER[gname], width=.65, edgecolor="white", lw=.5,
                   label={"Other": "Homeostatic"}.get(gname, gname))
            bottom += v
        for i, t in enumerate(bottom):
            ax.text(i, t + .3, str(int(t)), ha="center", fontsize=8)
        ax.set_xticks(range(len(ct)), xlabels); ax.set_ylabel(ylabel)

    ax = fig.add_subplot(gs[0, 1])
    sub = U[U.Condition == "PD"].dropna(subset=["lbd_braak"])
    ct = pd.crosstab(sub.lbd_braak, sub.group)
    group_bars(ax, ct, [str(int(x)) for x in ct.index], "PD donor × region samples")
    ax.set_xlabel("LB Braak stage")
    p = T[(T.stage_column == "lbd_braak") & (T.units == "PD")].p_kruskal.iloc[0]
    ax.set_title(f"b  Donor groups across LB Braak (PD)\nKruskal–Wallis p = {p:.2f}", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.08)
    ax = fig.add_subplot(gs[0, 2])
    sub = U[U.Condition == "Control"].copy()
    sub["lb"] = np.where(sub.lbd_braak.isna(), "not staged", np.where(sub.lbd_braak == 0, "0", "incidental\n(" + sub.lbd_braak.astype("Int64").astype(str) + ")"))
    sub["lb"] = sub.lb.replace({"not staged": "not\nstaged"})
    order = ["0"] + sorted(x for x in sub.lb.unique() if x.startswith("incidental")) + ["not\nstaged"]
    ct = pd.crosstab(sub.lb, sub.group).reindex(order).fillna(0)
    group_bars(ax, ct, order, "control donor × region samples")
    ax.set_xlabel("LB Braak stage")
    nd = sub.drop_duplicates("Subject").lb.value_counts().reindex(order).fillna(0).astype(int)
    ax.set_title("c  Donor groups in controls\nby LB Braak (donors: " + ",\n".join(f"{v} " + ("stage 0" if k == "0" else k.replace("\n", " ").split(" (")[0]) for k, v in nd.items()) + ")", loc="left", fontsize=11)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.08)
    ax = fig.add_subplot(gs[0, 3])
    m = M[(M.stage_column == "lbd_braak") & (M.subpopulation.isin(KEY))]
    piv = m.pivot_table(index="subpopulation", columns="stage", values="mean_clr").reindex([k for k in KEY if k in m.subpopulation.unique()])
    piv = piv.sub(piv.mean(1), axis=0).div(piv.std(1) + 1e-9, axis=0)
    peak = piv.values.argmax(axis=1)                       # rows ordered by the stage at which they peak, then by height
    piv = piv.iloc[np.lexsort((-piv.values.max(axis=1), peak))]
    im = heatmap(ax, piv.values, cmap=CMAP_DIV, vmin=-2, vmax=2)
    ax.set_yticks(range(len(piv))); ax.set_yticklabels(piv.index, fontsize=8)
    ax.set_xticks(range(piv.shape[1])); ax.set_xticklabels(["0\n(controls)" if s == 0 else f"{int(s)}" for s in piv.columns], fontsize=8)
    rr = R[(R.stage_column == "lbd_braak") & (R.region == "Both")].set_index("subpopulation")
    for i, s_ in enumerate(piv.index):
        if s_ in rr.index and rr.loc[s_, "q_bh_within_column_region"] < 0.05:
            ax.text(piv.shape[1] - .45, i + .12, "*", va="center", fontsize=10)
    ax.set_xlabel("LB Braak stage")
    ax.set_title("d  Glial composition across LB Braak\n(CLR, z across stages; * donor-level FDR < 0.05)", loc="left", fontsize=11)
    fig.colorbar(im, ax=ax, shrink=.8, label="z (mean CLR)")
    save_figure(fig, FIG / "F23b_lb_braak_response")

    # Fig. 6A: donor groups across LB Braak, PD samples above zero and control samples below (as the original Fig. 5A) --
    st = U.lbd_braak.map(lambda v: "not\nstaged" if pd.isna(v) else str(int(v)))
    order = ["not\nstaged"] + [s for s in ["0", "1", "2", "3", "4", "5", "6"] if s in set(st)]
    ct = {c: pd.crosstab(st[U.Condition == c], U.group[U.Condition == c]).reindex(index=order, columns=["Other", "Reactive", "UPR"])
          .fillna(0) for c in ["PD", "Control"]}
    pd.concat(ct, names=["condition", "lbd_braak"]).to_csv(OUT / "fig6a_group_counts_pd_vs_control.csv")
    fig, ax = plt.subplots(figsize=(2.6, 2.1))
    for c, sign in [("PD", 1), ("Control", -1)]:
        base = np.zeros(len(order))
        for gname in ["Other", "Reactive", "UPR"]:
            v = ct[c][gname].values
            ax.bar(range(len(order)), sign * v, bottom=sign * base, color=GROUP_COLORS_PAPER[gname], width=.7,
                   edgecolor="white", lw=.4, label={"Other": "Homeostatic"}.get(gname, gname) if c == "PD" else None)
            base += v
        for i, t in enumerate(base):
            if t:
                ax.text(i, sign * (t + .6), str(int(t)), ha="center", va="bottom" if sign > 0 else "top", fontsize=6)
    ax.axhline(0, color="black", lw=.6)
    lim = max(ct["PD"].sum(1).max(), ct["Control"].sum(1).max()) + 4
    ax.set_ylim(-lim, lim)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda y, _: f"{abs(y):.0f}"))
    ax.set_xticks(range(len(order)), order, fontsize=6.5)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.text(-.6, lim * .93, "PD", fontsize=7, fontweight="bold", va="top")
    ax.text(-.6, -lim * .93, "Control", fontsize=7, fontweight="bold", va="bottom")
    ax.set_xlabel("LB Braak stage", fontsize=7); ax.set_ylabel("Donor × region samples", fontsize=7)
    p = T[(T.stage_column == "lbd_braak") & (T.units == "PD")].p_kruskal.iloc[0]
    ax.set_title(f"Donor groups across LB Braak (PD: Kruskal–Wallis p = {p:.2f})", loc="left", fontsize=7)
    ax.legend(frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(1, 1), handlelength=1)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    save_figure(fig, FIG / "F23c_fig6a_lb_braak_pd_vs_control")
    print("done", flush=True)


if __name__ == "__main__":
    main()
