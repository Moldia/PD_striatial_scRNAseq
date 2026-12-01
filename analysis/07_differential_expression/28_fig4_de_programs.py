"""Manuscript Fig. 4G–I and Extended Data Fig. 6, redone with donor-level differential expression (R1.9, R3).

Same panels, thresholds, set logic and colours as the original analysis (sc_exploration/1_deg_between_patient_groups,
cells 13–19 and 27), but on the covariate-aware models of step 05 instead of cell-level Wilcoxon tests:
MAST with a donor x region random effect (MAST_RE; primary) per cell type and region; edgeR pseudobulk as a check.
Regions are combined: a gene's statistics are taken from the region with the smaller p value, and it is significant if
it is significant (FDR < 0.05) in either region.

 G  (original cell 27) DEGs per cell type for UPR, Reactive and PD: FDR < 0.05, |log2FC| tiers 0.25–0.5, 0.5–1, 1–2,
    >= 2; up in shades of red, down in shades of blue (original hex colours).
 H  (cells 13–14) Venn diagram per cell type: candidate universe = genes with FDR < 0.05 and |log2FC| >= 1 (strict) in
    any comparison; each comparison's set = candidate genes with FDR < 0.05 and |log2FC| >= 0.5 (relaxed) in that
    comparison; pseudogenes (AC/AL/LINC/AP/AF...) excluded; UPR #429d78, Reactive #ae54a0, PD #ffd551, alpha 0.5.
    (cell 19) GO Biological Process 2023 over-representation per Venn category (top 3 terms per category; background =
    genes tested in that cell type; ribosomal (RPL/RPS/MRPL/MRPS) and mitochondrial (MT-) transcripts excluded from the
    input, because in astrocytes they made up most of the Reactive-only set and drove 'translation' terms), dot plot: dot size = gene ratio, colour = -log10 adjusted p.
 I  (cell 17) UpSet plot per comparison across cell types: strict universe of the comparison, relaxed (|log2FC| >= 0.25)
    membership per cell type, intersections >= 10 genes, coloured by comparison.
 ED Fig. 6  DEG counts per method (MAST_RE vs edgeR) and Venn categories per method; GO table.
Outputs results/28_fig4_de/*.csv; figures/28_fig4_de/F33g_deg_counts, F33h_venn, F33h_go_<celltype>,
F33i_upset_<comparison>, F34_ed_fig6 (.pdf, .png)
"""
import pickle
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn3
from upsetplot import from_contents, plot as upset_plot
import seaborn as sns
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, GROUP_COLORS, INK

IN = RESULTS / "05_de"; OUT = RESULTS / "28_fig4_de"; FIG = FIGURES / "28_fig4_de"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
ORIG = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/deg_analysis/deg_scores_populations_sc.csv")
GO = Path.home() / ".cache" / "gseapy" / "GO_Biological_Process_2023.pkl"
CTS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]
COMPS = ["UPR_vs_Other", "Reactive_vs_Other", "PD_vs_Control"]          # order of the original figure
CDISP = {"UPR_vs_Other": "UPR", "Reactive_vs_Other": "Reactive", "PD_vs_Control": "PD"}
VENN_COLORS = ("#429d78", "#ae54a0", "#ffd551")                        # original: UPR, Reactive, PD
COMP_COLORS = dict(zip(COMPS, VENN_COLORS))
TIER_BINS, TIER_LABELS = [0.25, 0.5, 1.0, 2.0, np.inf], ["0.25 - 0.5", "0.5 - 1.0", "1.0 - 2.0", ">= 2"]
COLORS_UP = ["#ffcccc", "#ff8888", "#ff4444", "#cc0000"]               # original cell 27
COLORS_DOWN = ["#ccebff", "#88d1ff", "#33aaff", "#0077cc"]
FDR, STRICT, RELAXED, RELAXED_UPSET, MIN_GENES = 0.05, 1.0, 0.5, 0.25, 10
PSEUDO = r"^(?:AC|AL|LINC|AP|AF).*\d+(?:\.\d+)?$"
RIBO_MITO = ("RPL", "RPS", "MRPL", "MRPS", "MT-")   # excluded from GO input: ribosomal and mitochondrial transcripts
CATS = ["PD Unique", "PD + Reactive", "PD + UPR", "PD + All", "Reactive Unique", "UPR Unique", "UPR + Reactive"]
apply_style(**{"font__size": 8})


def load(method):
    rows = []
    for ct in CTS:
        for comp in COMPS:
            per = []
            for reg in ["Putamen", "Caudate"]:
                f = (IN / "out" / f"{ct}_{reg}__{comp}__{method}.csv") if method.startswith("MAST") else \
                    (IN / "out_edger" / f"{ct}_{reg}__{comp}__edgeR_pseudobulk.csv")
                if f.exists():
                    d = pd.read_csv(f).rename(columns={"primerid": "gene"})
                    pcol = "p_hurdle" if "p_hurdle" in d else "p"
                    per.append(d[["gene", "logFC", pcol, "padj"]].rename(columns={pcol: "p"}).assign(region=reg))
            if len(per) < 2:
                print(f"  {method} {ct} {comp}: {len(per)} region(s) available", flush=True)
            if not per:
                continue
            d = pd.concat(per).dropna(subset=["p"])
            sigany = d.assign(s=d.padj < FDR).groupby("gene").s.any()
            best = d.sort_values("p").drop_duplicates("gene").set_index("gene")
            best["padj"] = np.where(sigany.reindex(best.index), best.padj.clip(upper=FDR - 1e-12), np.maximum(best.padj, FDR))
            rows.append(best.reset_index().assign(cell_type=ct, comparison=comp, method=method, n_regions=len(per)))
    d = pd.concat(rows, ignore_index=True)
    return d[~d.gene.str.match(PSEUDO, na=False)]


def mask(df, lfc):
    return (df.padj < FDR) & (df.logFC.abs() >= lfc)


def venn_sets(d, ct):
    x = d[d.cell_type == ct]
    universe = set(x.loc[mask(x, STRICT), "gene"])
    return {c: set(x.loc[(x.comparison == c) & mask(x, RELAXED), "gene"]) & universe for c in COMPS}


def categories(s):
    p, r, u = s["PD_vs_Control"], s["Reactive_vs_Other"], s["UPR_vs_Other"]
    return {"PD Unique": p - u - r, "PD + Reactive": (p & r) - u, "PD + UPR": (p & u) - r, "PD + All": p & u & r,
            "Reactive Unique": r - p - u, "UPR Unique": u - p - r, "UPR + Reactive": (u & r) - p}


def fig_counts(d, stem, title):
    s = d[d.padj < FDR].copy()
    s["tier"] = pd.cut(s.logFC.abs(), bins=TIER_BINS, labels=TIER_LABELS, right=False)
    s = s.dropna(subset=["tier"])
    fig, axes = plt.subplots(len(CTS), 1, figsize=(4, 1.0 * len(CTS) + 0.6), sharex=True)
    y = np.arange(len(COMPS))
    for i, (ct, ax) in enumerate(zip(CTS[::-1], axes)):
        c = s[s.cell_type == ct]
        left, right = np.zeros(len(COMPS)), np.zeros(len(COMPS))
        for j, tier in enumerate(TIER_LABELS):
            up = [((c.comparison == cp) & (c.tier == tier) & (c.logFC > 0)).sum() for cp in COMPS]
            dn = [((c.comparison == cp) & (c.tier == tier) & (c.logFC < 0)).sum() for cp in COMPS]
            ax.barh(y, up, left=right, height=0.9, color=COLORS_UP[j], edgecolor="white", linewidth=0.5, label=f"Up: {tier}" if i == 0 else "")
            right += up
            ax.barh(y, [-v for v in dn], left=left, height=0.9, color=COLORS_DOWN[j], edgecolor="white", linewidth=0.5, label=f"Down: {tier}" if i == 0 else "")
            left -= dn
        ax.set_title(ct, fontweight="bold", loc="left", fontsize=10)
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_yticks(y, [CDISP[cp] for cp in COMPS])
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    axes[-1].set_xlabel("Number of DEGs (Down ← | → Up)")
    h, l = axes[0].get_legend_handles_labels()
    order = [k for pair in zip(range(0, 8, 2), range(1, 8, 2)) for k in pair]
    fig.legend([h[k] for k in order], [l[k] for k in order], loc="center left", bbox_to_anchor=(1, 0.5), title="LFC Thresholds", frameon=False)
    fig.suptitle(title, fontsize=8, x=0.02, ha="left")
    fig.tight_layout()
    save_figure(fig, FIG / stem)
    plt.close(fig)


def fig_venn(d, stem, title):
    fig, axes = plt.subplots(2, 2, figsize=(10, 10))
    rows = []
    for ct, ax in zip(CTS, axes.flatten()):
        s = venn_sets(d, ct)
        venn3([s[c] for c in COMPS], set_labels=("UPR", "Reactive", "PD"), set_colors=VENN_COLORS, alpha=0.5, ax=ax)
        n = len(set().union(*s.values()))
        ax.set_title(f"{ct}\nDEGs (n={n})", fontsize=10, fontweight="bold")
        for cat, genes in categories(s).items():
            rows.append(dict(cell_type=ct, category=cat, gene_count=len(genes), genes=", ".join(sorted(genes))))
    fig.suptitle(title, fontsize=8, x=0.02, ha="left")
    fig.tight_layout()
    save_figure(fig, FIG / stem)
    plt.close(fig)
    return pd.DataFrame(rows)


def go_tables(d, lib):
    rows = []
    for ct in CTS:
        bg = set(d[d.cell_type == ct].gene)
        for cat, genes in categories(venn_sets(d, ct)).items():
            genes = {g for g in genes if not g.startswith(RIBO_MITO)}   # GO input only (counts and Venn unchanged)
            if len(genes) < 5:
                continue
            try:
                r = gp.enrich(gene_list=sorted(genes), gene_sets=lib, background=sorted(bg), outdir=None, verbose=False).results
            except Exception as e:
                print("  enrich failed", ct, cat, e, flush=True); continue
            if r.empty:
                continue
            r["Term"] = r.Term.str.split(r" \(GO:").str[0]
            rows.append(r.assign(cell_type=ct, Category=cat, n_genes=len(genes)))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def fig_go(G, ct, stem, top_n=3):
    g = G[(G.cell_type == ct)].copy()
    if g.empty:
        return
    g["Gene_Ratio"] = g.Overlap.map(lambda x: int(x.split("/")[0]) / int(x.split("/")[1]))
    g["-log10_Pval"] = -np.log10(g["Adjusted P-value"] + 1e-10)
    sig = g[g["Adjusted P-value"] < 0.05]
    terms = set(sig.sort_values("Adjusted P-value").groupby("Category").head(top_n).Term)
    if not terms:
        return
    cats = [c for c in CATS if c in g.Category.unique()]
    P = g[g.Term.isin(terms)].pivot_table(index="Term", columns="Category", values="-log10_Pval", aggfunc="max").reindex(columns=cats).fillna(0)
    R = g[g.Term.isin(terms)].pivot_table(index="Term", columns="Category", values="Gene_Ratio", aggfunc="max").reindex(index=P.index, columns=cats).fillna(0)
    lead = P.idxmax(axis=1).map({c: i for i, c in enumerate(cats)})
    order = pd.DataFrame({"lead": lead, "mx": P.max(axis=1)}).sort_values(["lead", "mx"], ascending=[True, False]).index
    P, R = P.loc[order], R.loc[order]
    cmap = sns.color_palette("rocket_r", as_cmap=True)
    vmax = max(1.0, P.values.max())
    fig, ax = plt.subplots(figsize=(max(5, 0.9 * len(cats) + 3.5), max(3, 0.3 * len(order) + 1.5)))
    for j, c in enumerate(cats):
        for i, t in enumerate(order):
            ax.scatter(j, i, s=10 + 440 * R.loc[t, c] / max(R.values.max(), 1e-9), c=[P.loc[t, c]], cmap=cmap, vmin=0, vmax=vmax,
                       edgecolor="0.05", linewidth=0.5, zorder=3)
    ax.set_xticks(range(len(cats)), cats, rotation=45, ha="right"); ax.set_yticks(range(len(order)), order)
    ax.invert_yaxis(); ax.set_xlim(-0.6, len(cats) - 0.4); ax.set_xlabel("Overlap Category")
    ax.set_title(f"Comparison of Molecular Programs: {ct} (BOTH)", fontsize=9)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, vmax))
    fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02, label="-log10(Adj P-val)")
    for v in [0.05, 0.1, 0.2]:
        ax.scatter([], [], s=10 + 440 * v / max(R.values.max(), 1e-9), c="white", edgecolor="0.05", linewidth=0.5, label=f"{v:.2f}")
    ax.legend(title="Gene Ratio", bbox_to_anchor=(1.18, 1), loc="upper left", frameon=False)
    fig.tight_layout()
    save_figure(fig, FIG / stem)
    plt.close(fig)


def fig_upset(d, comp, stem):
    c = d[d.comparison == comp]
    universe = set(c.loc[mask(c, STRICT), "gene"])
    cont = {ct: set(c.loc[(c.cell_type == ct) & mask(c, RELAXED_UPSET), "gene"]) & universe for ct in CTS}
    cont = {k: v for k, v in cont.items() if v}
    if len(cont) < 1 or not universe:
        print(f"  UpSet {comp}: no genes", flush=True); return
    data = from_contents(cont)
    if (data.groupby(level=list(range(data.index.nlevels))).size() >= MIN_GENES).sum() == 0:
        print(f"  UpSet {comp}: no intersection with >= {MIN_GENES} genes", flush=True); return
    sizes = data.groupby(level=list(range(data.index.nlevels))).size().sort_values(ascending=False)
    print(f"  UpSet {comp} top intersections:\n" + sizes.head(6).to_string(), flush=True)
    fig = plt.figure(figsize=(9, 5.5))
    upset_plot(data, fig=fig, min_subset_size=MIN_GENES, sort_by="cardinality", show_counts=True, facecolor=COMP_COLORS[comp])
    fig.suptitle(f"Inter-Cell Type Sharing: {comp}\n(Total, Min Intersection Size: {MIN_GENES})", fontweight="bold", fontsize=10, y=0.98)
    save_figure(fig, FIG / stem)
    plt.close(fig)


def main():
    re = load("MAST_RE"); er = load("edgeR")
    re.to_csv(OUT / "de_mast_re_regions_combined.csv.gz", index=False)
    er.to_csv(OUT / "de_edger_regions_combined.csv.gz", index=False)
    note = "donor-level DE: MAST with donor × region random effect; FDR < 0.05 in either region"
    fig_counts(re, "F33g_deg_counts", note)
    V = fig_venn(re, "F33h_venn", note + "; strict |log2FC| ≥ 1, relaxed ≥ 0.5")
    V.to_csv(OUT / "venn_intersections_mast_re.csv", index=False)
    print(V.pivot_table(index="cell_type", columns="category", values="gene_count").to_string(), flush=True)
    lib = pickle.load(open(GO, "rb"))
    G = go_tables(re, lib); G.to_csv(OUT / "go_bp_venn_categories_mast_re.csv", index=False)
    for ct in CTS:
        fig_go(G, ct, f"F33h_go_{ct}")
    for comp in COMPS:
        fig_upset(re, comp, f"F33i_upset_{comp}")
    # Extended Data Fig. 6: same panels with edgeR, and counts per method
    fig_counts(er, "F34a_deg_counts_edger", "edgeR pseudobulk (check); FDR < 0.05 in either region")
    Ve = fig_venn(er, "F34b_venn_edger", "edgeR pseudobulk (check); strict |log2FC| ≥ 1, relaxed ≥ 0.5")
    Ve.to_csv(OUT / "venn_intersections_edger.csv", index=False)
    cnt = pd.concat([x[x.padj < FDR].assign(sig=x.logFC.abs() >= 0.25).groupby(["cell_type", "comparison"]).sig.sum().rename(m)
                     for x, m in [(re, "MAST_RE"), (er, "edgeR")]], axis=1).fillna(0).astype(int)
    cnt.to_csv(OUT / "deg_counts_mast_re_vs_edger.csv")
    print(cnt.to_string(), flush=True)
    # fate of the original PD DEGs: the manuscript's Venn categories (343/441 in astrocytes) vs the donor-level sets
    o = pd.read_csv(ORIG, index_col=0).rename(columns={"logfoldchange": "logFC", "pvals_adj": "padj"})
    o = o[o.cell_type.isin(CTS) & ~o.gene.str.match(PSEUDO, na=False)]
    rows = []
    for ct in CTS:
        so = venn_sets(o, ct)
        pdg = so["PD_vs_Control"]
        sn = venn_sets(pd.concat([re, er]), ct)
        tested = set(pd.concat([re, er]).query("cell_type == @ct").gene)
        rows.append(dict(cell_type=ct, original_PD_set=len(pdg), original_in_one_group=len((pdg & so["UPR_vs_Other"]) ^ (pdg & so["Reactive_vs_Other"])),
                         donor_level_UPR=len(pdg & sn["UPR_vs_Other"]), donor_level_Reactive=len(pdg & sn["Reactive_vs_Other"]),
                         donor_level_PD=len(pdg & sn["PD_vs_Control"]), not_tested=len(pdg - tested)))
    pd.DataFrame(rows).to_csv(OUT / "original_pd_set_vs_donor_level.csv", index=False)
    print(pd.DataFrame(rows).to_string(), flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
