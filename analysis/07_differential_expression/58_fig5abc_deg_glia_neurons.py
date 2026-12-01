"""Fig. 5A–C (old Fig. 4G–I) redrawn in the original page style: all non-neuronal populations of the original G plus
the neuronal types in A and C; B stays glial.

Inputs (all donor-level MAST, donor random effect; regions combined as in script 28: FDR < 0.05 in either region,
log2FC/FDR of the region with the smaller p)
  Astrocytes, Microglia, Oligodendrocytes, OPCs   results/28_fig4_de/de_mast_re_regions_combined.csv.gz (script 05/28)
  Vascular, Fibroblasts, PM                       results/32_vascular_immune/mast_out/*__MAST_RE.csv (script 32d)
  Lymphocytes, EpCs                               results/58_fig5abc/mast_out/*__MAST_RE.csv (58a + 58b array); EpCs
                                                  putamen UPR/Reactive skipped by 05b (1 UPR, 2 Reactive units) -> caudate
  neurons  inputs/neuronal_mast/MAST_DEGs_neuronal_types.xlsx (version of 2026-11-17; MAST hurdle per neuronal type and
           region, ~ test + CDR + age + sex + PMI + brain bank + (1 | donor x region); PD vs Control, UPR-high vs
           Homeostatic, Reactive vs Homeostatic; DEG tables only: FDR < 0.05 and |log2FC| > 0.25 in caudate or putamen;
           per gene the passing region, both: smaller FDR). Previous version without PD: *_2026-11-16.xlsx.
  GO       results/28_fig4_de/go_bp_venn_categories_mast_re.csv (GO BP 2023 per Venn category, script 28)
Pseudogene-like IDs (AC/AL/LINC/AP/AF...) are removed throughout, as in script 28.

 A  DEGs per cell type and comparison (|log2FC| tiers, up red / down blue, original colours), two plots on one x scale:
    non-neuronal (original order) and neurons; PD / Reactive / UPR rows in both.
 B  Venn per glial cell type (strict universe |log2FC| >= 1, relaxed membership >= 0.5; as script 28); call-outs for
    every intersection and each unique set with GO hits (adj. p < 0.05; else top nominal term †; else the genes).
 B' (ED11 A) the same Venn for MSN-M, MSN-S and the four interneuron types with the most PD genes (2 x 3); GO run here (GO BP 2023, ribosomal and
    mitochondrial genes left out, background = library genes because the neuronal tables hold DEGs only).
 C  UpSet per comparison across all 18 types: strict universe (|log2FC| >= 1 in any type), membership |log2FC| >= 0.25,
    intersections >= 10 genes (top 20 shown); PD: intersections >= 3 genes (only 2 reach 10).
Outputs results/58_fig5abc/*.csv; figures/58_fig5abc/F65_fig5a_deg_counts_{nonneuronal,neurons}, F66_fig5b_venn_go,
F66_fig5b_venn_go_neurons, F67_fig5c_upset_{PD,UPR,Reactive}
Run: python 58_fig5abc_deg_glia_neurons.py
"""
import sys
import textwrap
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.colors import to_rgb
from matplotlib_venn import venn2, venn3
import pickle
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style, save_figure, GROUP_COLORS, CONDITION_COLORS, POPULATION_COLORS, INK, MUTED

HERE = Path(__file__).resolve().parents[2]
GLIA = RESULTS / "28_fig4_de" / "de_mast_re_regions_combined.csv.gz"
GOF = RESULTS / "28_fig4_de" / "go_bp_venn_categories_mast_re.csv"
GOLIB = Path.home() / ".cache" / "gseapy" / "GO_Biological_Process_2023.pkl"
RIBO_MITO = ("RPL", "RPS", "MRPL", "MRPS", "MT-")
NEUR = HERE / "inputs" / "neuronal_mast" / "MAST_DEGs_neuronal_types.xlsx"
OUT = RESULTS / "58_fig5abc"; FIG = FIGURES / "58_fig5abc"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)

GLIA_CTS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]          # Venns (B)
# non-neuronal populations of the original Fig. 4G, in its top-to-bottom order
NONNEUR_CTS = ["Vascular", "PM", "Oligodendrocytes", "OPCs", "Microglia", "Lymphocytes", "Fibroblasts", "EpCs", "Astrocytes"]
NEUR_CTS = ["MSN-M", "MSN-S", "PVALB", "SST/NPY", "SST/GRIK3", "TAC3", "PTHLH", "CCK", "CCK/VIP"]
CTS = NONNEUR_CTS + NEUR_CTS
# donor-level MAST (05b_mast_edger.R, donor x region random effect) for the populations script 28 does not cover
EXTRA = {"Vascular": RESULTS / "32_vascular_immune" / "mast_out", "Fibroblasts": RESULTS / "32_vascular_immune" / "mast_out",
         "PM": RESULTS / "32_vascular_immune" / "mast_out", "Lymphocytes": RESULTS / "58_fig5abc" / "mast_out",
         "EpCs": RESULTS / "58_fig5abc" / "mast_out"}
GLIA_COMP = {"UPR_vs_Other": "UPR", "Reactive_vs_Other": "Reactive", "PD_vs_Control": "PD"}
NEUR_COMP = {"PD vs Control": "PD", "UPR-high vs H": "UPR", "Reactive vs H": "Reactive"}
COMPS = ["PD", "Reactive", "UPR"]                                   # row order inside a block (as the original)
CCOL = {"UPR": GROUP_COLORS["UPR"], "Reactive": GROUP_COLORS["Reactive"], "PD": CONDITION_COLORS["PD"]}
CTEXT = {"UPR": GROUP_COLORS["UPR"], "Reactive": GROUP_COLORS["Reactive"], "PD": "#b8900a"}   # PD yellow darkened for text
TIER_BINS, TIER_LABELS = [0.25, 0.5, 1.0, 2.0, np.inf], ["0.25–0.5", "0.5–1", "1–2", "≥ 2"]
COLORS_UP = ["#ffcccc", "#ff8888", "#ff4444", "#cc0000"]
COLORS_DOWN = ["#ccebff", "#88d1ff", "#33aaff", "#0077cc"]
FDR, STRICT, RELAXED, RELAXED_UPSET, MIN_GENES, MAX_INTER = 0.05, 1.0, 0.5, 0.25, 10, 24
MIN_GENES_COMP = {"PD": 3}        # PD: only 2 intersections reach 10 genes, so the PD UpSet shows those >= 3
PSEUDO = r"^(?:AC|AL|LINC|AP|AF).*\d+(?:\.\d+)?$"
MM = 1 / 25.4
FS = 6
apply_style(**{"font__size": FS, "axes__linewidth": 0.5, "xtick__major__width": 0.5, "ytick__major__width": 0.5,
               "xtick__major__size": 2, "ytick__major__size": 2})


def tint(c, a):
    r = np.array(to_rgb(c)); return tuple(1 - a * (1 - r))


def block_color(ct):
    if ct in POPULATION_COLORS:
        return POPULATION_COLORS[ct]
    return POPULATION_COLORS["MSN"] if ct.startswith("MSN") else POPULATION_COLORS["Interneuron"]


def combine_regions(ct, comp, folder):
    """Script 28's rule: significant if FDR < 0.05 in either region; statistics from the region with the smaller p."""
    per = []
    for reg in ["Putamen", "Caudate"]:
        f = folder / f"{ct}_{reg}__{comp}__MAST_RE.csv"
        if f.exists():
            x = pd.read_csv(f).rename(columns={"primerid": "gene", "p_hurdle": "p"})
            per.append(x[["gene", "logFC", "p", "padj"]].assign(region=reg))
    if not per:
        print(f"  missing MAST_RE: {ct} {comp}", flush=True); return None
    x = pd.concat(per).dropna(subset=["p"])
    sigany = x.assign(s=x.padj < FDR).groupby("gene").s.any()
    best = x.sort_values("p").drop_duplicates("gene").set_index("gene")
    best["padj"] = np.where(sigany.reindex(best.index), best.padj.clip(upper=FDR - 1e-12), np.maximum(best.padj, FDR))
    return best.reset_index().assign(cell_type=ct, comparison=GLIA_COMP[comp], n_regions=len(per))


def load():
    g = pd.read_csv(GLIA)
    g = g[g.cell_type.isin(GLIA_CTS)].assign(comparison=lambda d: d.comparison.map(GLIA_COMP))
    ex = [combine_regions(ct, comp, folder) for ct, folder in EXTRA.items() for comp in GLIA_COMP]
    g = pd.concat([g] + [e for e in ex if e is not None], ignore_index=True).assign(lineage="non-neuronal")
    g = g[["gene", "cell_type", "comparison", "logFC", "padj", "lineage"]]
    rows = []
    for sheet, comp in NEUR_COMP.items():
        x = pd.read_excel(NEUR, sheet_name=sheet)
        use_c = (x.deg_region == "Caudate") | ((x.deg_region == "both") & (x.fdr_Caudate <= x.fdr_Putamen))
        rows.append(pd.DataFrame({"gene": x.gene, "cell_type": x.population, "comparison": comp,
                                  "logFC": np.where(use_c, x.log2FC_Caudate, x.log2FC_Putamen),
                                  "padj": np.where(use_c, x.fdr_Caudate, x.fdr_Putamen), "lineage": "neurons"}))
    n = pd.concat(rows, ignore_index=True)
    d = pd.concat([g, n], ignore_index=True)
    return d[~d.gene.str.match(PSEUDO, na=False)]


def sig(d, lfc):
    return (d.padj < FDR) & (d.logFC.abs() >= lfc)


# ---------------------------------------------------------------- A: DEG counts
def fig_counts(d, cts, stem, title, size, legend, xlim):
    s = d[sig(d, 0.25)].copy()
    s["tier"] = pd.cut(s.logFC.abs(), bins=TIER_BINS, labels=TIER_LABELS, right=False)
    rows = []                                    # (y, ct, comp) from top
    y = 0.0
    blocks = []
    for ct in cts:
        comps = COMPS
        y0 = y
        for cp in comps:
            rows.append((y, ct, cp)); y += 1
        blocks.append((ct, y0, y)); y += 0.35
    tab = []
    for _, ct, cp in rows:
        c = s[(s.cell_type == ct) & (s.comparison == cp)]
        for t in TIER_LABELS:
            tab.append(dict(cell_type=ct, comparison=cp, tier=t, up=int(((c.tier == t) & (c.logFC > 0)).sum()),
                            down=int(((c.tier == t) & (c.logFC < 0)).sum())))
    T = pd.DataFrame(tab); T.to_csv(OUT / f"deg_counts_by_tier_{stem.split('_')[-1]}.csv", index=False)
    xmin, xmax = xlim

    fig = plt.figure(figsize=(size[0] * MM, size[1] * MM))
    top_mm = 13 if legend else 5                         # legend block / title line
    bot_mm = 9 if legend else 10.5                         # x axis (+ footnote on the neuron plot)
    ax = fig.add_axes([0.2, bot_mm / size[1], 0.77, 1 - (top_mm + bot_mm) / size[1]])
    ax.set_title(title, loc="left", fontsize=FS + 0.5, fontweight="bold", pad=2)
    for ct, a, b in blocks:
        ax.add_patch(Rectangle((xmin, a - 0.5), xmax - xmin, b - a,
                               facecolor=tint(block_color(ct), 0.12 if block_color(ct) == POPULATION_COLORS["Interneuron"] else 0.3),
                               edgecolor="none", zorder=0))
        ax.text(xmax * 0.98, (a + b - 1) / 2, ct, ha="right", va="center", fontsize=FS, fontweight="bold", color=INK, zorder=4)
    for yy, ct, cp in rows:
        left = right = 0
        c = T[(T.cell_type == ct) & (T.comparison == cp)].set_index("tier")
        for j, t in enumerate(TIER_LABELS):
            u, dn = c.loc[t, "up"], c.loc[t, "down"]
            ax.barh(yy, u, left=right, height=0.82, color=COLORS_UP[j], linewidth=0, zorder=2); right += u
            ax.barh(yy, -dn, left=left, height=0.82, color=COLORS_DOWN[j], linewidth=0, zorder=2); left -= dn
    ax.axvline(0, color=INK, lw=0.4, zorder=3)
    ax.set_yticks([r[0] for r in rows], ["UPR$^{\\rm high}$" if r[2] == "UPR" else r[2] for r in rows], fontsize=FS - 1)
    for lab, r in zip(ax.get_yticklabels(), rows):
        lab.set_color(CTEXT[r[2]])
    ax.tick_params(axis="y", length=0, pad=1.5)
    ax.set_ylim(y - 0.35 - 0.5 + 0.0, -0.5); ax.set_xlim(xmin, xmax)
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)
    ax.set_xlabel("Number of DEGs (down ← | → up)", fontsize=FS, labelpad=1)
    ax.tick_params(axis="x", labelsize=FS - 0.5, pad=1)
    # legend (two columns: up / down)
    if legend:
        # compact grid: columns = |log2FC| tiers, rows = up / down
        lax = fig.add_axes([0.2, 1 - 8.5 / size[1], 0.77, 8 / size[1]]); lax.axis("off"); lax.set_xlim(0, 1); lax.set_ylim(0, 3)
        lax.text(0.0, 2.5, "|log$_2$FC|", ha="left", va="center", fontsize=FS - 0.5, fontweight="bold")
        for k, (lab, cols) in enumerate([("up", COLORS_UP), ("down", COLORS_DOWN)]):
            lax.text(0.0, 1.45 - k, lab, ha="left", va="center", fontsize=FS - 0.5)
            for j, t in enumerate(TIER_LABELS):
                x0 = 0.2 + j * 0.2
                lax.add_patch(Rectangle((x0, 1.1 - k), 0.17, 0.7, color=cols[j], lw=0))
                if k == 0:
                    lax.text(x0 + 0.085, 2.5, t, ha="center", va="center", fontsize=FS - 1)
    else:
        fig.text(0.97, 0.3 / size[1], "UPR$^{\\rm high}$ / Reactive vs Homeostatic samples (non-neuronal: vs all other)",
                 ha="right", va="bottom", fontsize=FS - 1.5, color=MUTED, style="italic")
    save_figure(fig, FIG / stem, bbox_inches=None)
    return T
    plt.close(fig)


# ---------------------------------------------------------------- B: Venn + GO call-outs (glia only)
def venn_sets(d, ct):
    x = d[d.cell_type == ct]
    universe = set(x.loc[sig(x, STRICT), "gene"])
    return {c: set(x.loc[(x.comparison == c) & sig(x, RELAXED), "gene"]) & universe for c in ["UPR", "Reactive", "PD"]}


CAT_IDS = {"UPR Unique": "100", "Reactive Unique": "010", "PD Unique": "001", "UPR + Reactive": "110",
           "PD + UPR": "101", "PD + Reactive": "011", "PD + All": "111"}
CAT_PRIORITY = ["PD + All", "PD + Reactive", "PD + UPR", "PD Unique", "UPR + Reactive", "UPR Unique", "Reactive Unique"]
CAT_BOX = {"PD": tint(CONDITION_COLORS["PD"], 0.45), "UPR + Reactive": "#ddd8e6",
           "UPR Unique": tint(GROUP_COLORS["UPR"], 0.25), "Reactive Unique": tint(GROUP_COLORS["Reactive"], 0.25)}


def short_term(t, n=33):
    t = t.replace("Positive Regulation Of", "Pos. reg.").replace("Negative Regulation Of", "Neg. reg.") \
         .replace("Regulation Of", "Reg.").replace("Process", "proc.").replace("Chaperone Cofactor-Dependent", "Chaperone-dep.").replace(" Pathway", "")
    t = t[0] + t[1:].lower() if t else t
    return t if len(t) <= n else t[:n - 1] + "…"


INTERSECTIONS = ["PD + All", "PD + Reactive", "PD + UPR", "UPR + Reactive"]
LINE_MM, PAD_MM, GAP_MM = 2.15, 1.3, 1.0


def top_genes(d, ct, genes, k):
    x = d[(d.cell_type == ct) & d.gene.isin(genes)].assign(a=lambda t: t.logFC.abs()).groupby("gene").a.max()
    return list(x.sort_values(ascending=False).index[:k])


def callouts(G, d, ct, cats):
    """One call-out per Venn intersection (any size) and per unique set with a significant GO term.
    Text: GO terms with adj. p < 0.05 (two), else the top nominal term (p < 0.01, marked †), else the genes themselves."""
    g = G[(G.cell_type == ct)]
    g = g[g.Overlap.str.split("/").str[0].astype(int) >= 2].sort_values("P-value")      # >= 2 genes behind a term
    out = []
    for cat in INTERSECTIONS + ["UPR Unique", "Reactive Unique", "PD Unique"]:
        genes = cats[cat]
        if not genes:
            continue
        h = g[g.Category == cat]
        hs, hn = h[h["Adjusted P-value"] < 0.05], h[h["P-value"] < 0.01]
        if not hs.empty:
            kind, terms, src = "GO", [short_term(t) for t in hs.Term.head(2)], hs.head(2)
        elif not hn.empty and cat in INTERSECTIONS:
            kind, terms, src = "GO nominal", textwrap.wrap(short_term(hn.Term.iloc[0], 80) + " †", 36)[:2], hn.head(1)
        elif cat in INTERSECTIONS:
            kind, terms, src = "genes", [], None
        else:
            continue
        if src is not None:
            gl = []
            for gs in src.Genes:
                gl += [x for x in gs.split(";") if x not in gl]
            gl = gl[:2]
        else:
            gl = top_genes(d, ct, genes, 4)
            while len(gl) > 1 and len(", ".join(gl)) > 34:            # keep the line inside the box
                gl = gl[:-1]
            gl = gl + (["…"] if len(genes) > len(gl) else [])
        out.append(dict(cell_type=ct, category=cat, n=len(genes), kind=kind, terms=terms, genes=gl,
                        padj=(src["Adjusted P-value"].iloc[0] if src is not None else np.nan),
                        p=(src["P-value"].iloc[0] if src is not None else np.nan)))
    return out


def declutter(fig, ax, texts, pad=1.0):
    """Move labels down until no two overlap (tiny Venn regions put numbers and set names on top of each other).
    Only labels drawn after an overlapping one move, so the region numbers keep their place first."""
    r = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    for j in range(1, len(texts)):
        for _ in range(20):
            bj = texts[j].get_window_extent(r)
            hit = [texts[i].get_window_extent(r) for i in range(j) if texts[i].get_window_extent(r).overlaps(bj)]
            if not hit:
                break
            dy = bj.y1 - min(h.y0 for h in hit) + pad          # pixels to move down
            x, y = texts[j].get_position()
            px = ax.transData.transform((x, y))
            texts[j].set_position(tuple(inv.transform((px[0], px[1] - dy))))


def fig_venn(d, G, cts, stem, note, ncol=2, size=(121, 118)):
    fig = plt.figure(figsize=(size[0] * MM, size[1] * MM))
    hmm = 1 / size[1]                                     # 1 mm in figure-height units
    rows, crow = [], []
    W, H = 1 / ncol, 0.5
    for i, ct in enumerate(cts):
        c0, r0 = (i % ncol) * W, 1 - (i // ncol + 1) * H
        s = venn_sets(d, ct)
        vax = fig.add_axes([c0 + 0.04, r0 + (0.06 if s["PD"] else 0.12), W * 0.38, H * 0.60])
        n = len(set().union(*s.values()))
        if s["PD"]:
            v = venn3([s["UPR"], s["Reactive"], s["PD"]], set_labels=("UPR$^{\\rm high}$", "Reactive", "PD"),
                      set_colors=(CCOL["UPR"], CCOL["Reactive"], CCOL["PD"]), alpha=0.5, ax=vax)
        else:
            v = venn2([s["UPR"], s["Reactive"]], set_labels=("UPR$^{\\rm high}$", "Reactive"),
                      set_colors=(CCOL["UPR"], CCOL["Reactive"]), alpha=0.5, ax=vax)
        for lab, cp in zip(v.set_labels, ["UPR", "Reactive", "PD"]):
            if lab is not None:
                lab.set_color(CTEXT[cp]); lab.set_fontsize(FS)
                if cp == "Reactive":                        # keep clear of the call-out column
                    x_, y_ = lab.get_position(); lab.set_position((x_ - 0.18, y_)); lab.set_ha("center")
        for t in v.subset_labels:
            if t is not None:
                t.set_fontsize(FS - 0.5)
                if t.get_text() == "0":
                    t.set_text("")
        for p in v.patches:
            if p is not None:
                p.set_edgecolor("white"); p.set_linewidth(0.4)
        xc = c0 + 0.04 + W * 0.19
        fig.text(xc, r0 + H * 0.97, ct, ha="center", va="top", fontsize=FS + 1, fontweight="bold")
        fig.text(xc, r0 + H * 0.89, f"n = {n} DEGs" + ("" if s["PD"] else "\nno PD genes"), ha="center",
                 fontsize=FS - 1, color=MUTED, va="top")
        p, r, u = s["PD"], s["Reactive"], s["UPR"]
        cats = {"PD Unique": p - u - r, "PD + Reactive": (p & r) - u, "PD + UPR": (p & u) - r, "PD + All": p & u & r,
                "Reactive Unique": r - p - u, "UPR Unique": u - p - r, "UPR + Reactive": (u & r) - p}
        for cat, genes in cats.items():
            rows.append(dict(cell_type=ct, category=cat, gene_count=len(genes), genes=", ".join(sorted(genes))))
        # call-outs, stacked top to bottom in the order of their Venn regions (fewer crossing arrows)
        co = callouts(G, d, ct, cats)
        vax.apply_aspect()                                  # final axes position before converting label positions
        declutter(fig, vax, [t for t in v.subset_labels if t is not None and t.get_text()]
                  + [t for t in v.set_labels if t is not None])
        for c in co:
            lid = CAT_IDS[c["category"]] if s["PD"] else CAT_IDS[c["category"]][:2]
            lab = v.get_label_by_id(lid)
            c["xy"] = fig.transFigure.inverted().transform(vax.transData.transform(lab.get_position())) if lab is not None else None
        co.sort(key=lambda c: -c["xy"][1] if c["xy"] is not None else 0)
        bx0, bw = c0 + W * 0.47, W * 0.515
        heights = [(1 + len(c["terms"]) + 1) * LINE_MM + PAD_MM for c in co]
        scale = min(1.0, (H * size[1] * 0.97 - GAP_MM * (len(co) - 1)) / max(sum(heights), 1e-9))
        ytop = r0 + H * 0.985
        for c, hb in zip(co, heights):
            bh = hb * scale * hmm
            by = ytop - bh
            fc = CAT_BOX["PD"] if c["category"].startswith("PD") else CAT_BOX[c["category"]]
            fig.patches.append(FancyBboxPatch((bx0, by), bw, bh, boxstyle="round,pad=0,rounding_size=0.006",
                                              transform=fig.transFigure, facecolor=fc, edgecolor="none", zorder=1))
            hdr = f"{c['category'].replace('Unique', 'only').replace('PD + All', 'PD + UPR + Reactive')} ({c['n']}"
            hdr += "; too small to draw)" if c["xy"] is None else ")"
            lines = [(hdr,
                      dict(fontweight="bold", color=INK))]
            lines += [(t, dict(color=INK)) for t in c["terms"]]
            gtxt = ", ".join(c["genes"])
            lines.append((f"({gtxt})" if c["terms"] else gtxt, dict(color=MUTED if c["terms"] else INK,
                                                                    style="normal" if c["terms"] else "italic")))
            lh = (bh - PAD_MM * scale * hmm) / len(lines)
            for k, (txt, kw) in enumerate(lines):
                fig.text(bx0 + bw / 2, by + bh - PAD_MM * scale * hmm / 2 - lh * (k + 0.5), txt, ha="center",
                         va="center", fontsize=FS - 1, zorder=2, **kw)
            if c["xy"] is not None:
                fig.patches.append(matplotlib.patches.FancyArrowPatch(
                    (bx0, by + bh / 2), tuple(c["xy"]), transform=fig.transFigure, connectionstyle="arc3,rad=0.15",
                    arrowstyle="-|>,head_length=2,head_width=1", lw=0.4, color=INK, zorder=3, shrinkB=3.5))
            crow.append({k: v_ for k, v_ in c.items() if k != "xy"} | dict(terms="; ".join(c["terms"]), genes=", ".join(c["genes"])))
            ytop = by - GAP_MM * hmm
    fig.text(0.005, 0.0, "Strict |log$_2$FC| ≥ 1 in any comparison, relaxed ≥ 0.5 per comparison. Call-outs: every "
             "intersection and each set with GO hits;\ntop GO BP terms (adj. p < 0.05), † nominal p < 0.01 only, "
             "italics: genes of the intersection (no GO term)" + (f"\n{note}" if note else ""), fontsize=FS - 1.5, color=MUTED, va="bottom")
    save_figure(fig, FIG / stem, bbox_inches=None)
    plt.close(fig)
    tag = stem.split("_")[-1]
    pd.DataFrame(rows).to_csv(OUT / f"venn_intersections_{tag}.csv", index=False)
    pd.DataFrame(crow).to_csv(OUT / f"venn_go_callouts_{tag}.csv", index=False)


def go_neurons(d, cts):
    """GO BP 2023 per Venn category for neuronal types, as script 28 (ribosomal/mitochondrial genes left out of the
    input; >= 5 genes). Background = GO library genes: the neuronal tables hold DEGs only, not the tested genes."""
    import gseapy as gp
    lib = pickle.load(open(GOLIB, "rb"))
    out = []
    for ct in cts:
        s = venn_sets(d, ct); p, r, u = s["PD"], s["Reactive"], s["UPR"]
        cats = {"PD Unique": p - u - r, "PD + Reactive": (p & r) - u, "PD + UPR": (p & u) - r, "PD + All": p & u & r,
                "Reactive Unique": r - p - u, "UPR Unique": u - p - r, "UPR + Reactive": (u & r) - p}
        for cat, genes in cats.items():
            genes = {g for g in genes if not g.startswith(RIBO_MITO)}
            if len(genes) < 5:
                continue
            res = gp.enrich(gene_list=sorted(genes), gene_sets=lib, outdir=None, verbose=False).results
            if res.empty:
                continue
            res["Term"] = res.Term.str.split(r" \(GO:").str[0]
            out.append(res.assign(cell_type=ct, Category=cat, n_genes=len(genes)))
    G = pd.concat(out, ignore_index=True)
    G.to_csv(OUT / "go_bp_venn_categories_neurons.csv", index=False)
    return G


# ---------------------------------------------------------------- C: UpSet (glia + neurons)
def upset_data(d, comp):
    c = d[d.comparison == comp]
    universe = set(c.loc[sig(c, STRICT), "gene"])
    cts = [ct for ct in CTS if ((c.cell_type == ct) & sig(c, RELAXED_UPSET)).any()]
    M = pd.DataFrame(False, index=sorted(universe), columns=cts)
    for ct in cts:
        g = set(c.loc[(c.cell_type == ct) & sig(c, RELAXED_UPSET), "gene"]) & universe
        M.loc[sorted(g), ct] = True
    M = M[M.any(axis=1)]
    M = M.loc[:, M.any(axis=0)]                                   # drop types with no gene in the universe
    pat = M.apply(lambda r: tuple(r.values), axis=1)
    sizes = pat.value_counts()
    sizes = sizes[sizes >= MIN_GENES_COMP.get(comp, MIN_GENES)].sort_values(ascending=False)
    return M, sizes


def fig_upset(d, comp, size=(63, 95), max_inter=20):
    M, sizes = upset_data(d, comp)
    cts = list(M.columns)
    setsize = M.sum()
    order = sorted(cts, key=lambda ct: setsize[ct])[::-1]           # index 0 = bottom row = largest set (as original)
    shown = sizes.head(max_inter)
    pd.DataFrame([dict(cell_types=" & ".join(ct for ct, b in zip(cts, k) if b), n_genes=v) for k, v in sizes.items()]) \
        .to_csv(OUT / f"upset_intersections_{comp}.csv", index=False)
    col = CCOL[comp]
    fig = plt.figure(figsize=(size[0] * MM, size[1] * MM))
    w_ = size[0]
    L, SETW, NAME, R = 0.5 / w_, 8.5 / w_, 16.5 / w_, 1 - 0.8 / w_      # set-size bars 8.5 mm, names 16.5 mm
    mx0 = L + SETW + NAME
    nS_ = len(order)
    mat_h = min(0.55, (nS_ * 2.6 + 1) / size[1])                         # ~2.6 mm per cell-type row
    title_mm = 10
    top_ax = fig.add_axes([mx0, 0.02 + mat_h + 0.02, R - mx0, 1 - (0.02 + mat_h + 0.02) - title_mm / size[1]])
    mat_ax = fig.add_axes([mx0, 0.02, R - mx0, mat_h], sharex=top_ax)
    set_ax = fig.add_axes([L, 0.02, SETW, mat_h], sharey=mat_ax)
    nI, nS = len(shown), len(order)
    x = np.arange(nI)
    top_ax.bar(x, shown.values, color=col, width=0.62, linewidth=0)
    for xi, v in zip(x, shown.values):
        top_ax.text(xi, v + shown.max() * 0.02, str(v), ha="center", va="bottom", fontsize=FS - 1.5, rotation=90)
    top_ax.set_ylabel("Intersection size", fontsize=FS - 0.5, labelpad=1)
    top_ax.set_ylim(0, shown.max() * 1.22)
    for sp in ["top", "right", "bottom"]:
        top_ax.spines[sp].set_visible(False)
    top_ax.tick_params(axis="x", bottom=False, labelbottom=False); top_ax.tick_params(axis="y", labelsize=FS - 1, pad=1)
    top_ax.yaxis.grid(True, color="#e6e6e6", lw=0.4); top_ax.set_axisbelow(True)
    cname = "UPR$^{\\rm high}$" if comp == "UPR" else comp
    top_ax.set_title(f"Shared DEGs:\n{cname} vs {'control' if comp == 'PD' else 'other'}", fontsize=FS + 0.5,
                     fontweight="bold", pad=7)
    yy = {ct: i for i, ct in enumerate(order)}
    for i in range(nS):
        if i % 2 == 0:
            mat_ax.axhspan(i - 0.5, i + 0.5, color=tint(col, 0.08), lw=0, zorder=0)
    for xi, k in zip(x, shown.index):
        on = [yy[ct] for ct, b in zip(cts, k) if b]
        mat_ax.scatter([xi] * nS, range(nS), s=7, color=tint(col, 0.18), lw=0, zorder=1)
        mat_ax.scatter([xi] * len(on), on, s=9, color=col, lw=0, zorder=3)
        if len(on) > 1:
            mat_ax.plot([xi, xi], [min(on), max(on)], color=col, lw=0.8, zorder=2)
    mat_ax.set_xlim(-0.6, nI - 0.4); mat_ax.set_ylim(-0.5, nS - 0.5)
    mat_ax.axis("off")
    set_ax.barh(range(nS), [setsize[ct] for ct in order], color=col, height=0.6, lw=0)
    set_ax.invert_xaxis()
    for i, ct in enumerate(order):
        set_ax.text(setsize[ct], i, f"{setsize[ct]} ", ha="right", va="center", fontsize=FS - 1.5)
        fig.text(mx0 - 0.008, mat_ax.transData.transform((0, i))[1] / fig.bbox.height, ct, ha="right", va="center",
                 fontsize=FS - 0.5, color=INK)
    set_ax.axis("off")
    set_ax.set_xlim(setsize.max() * 1.6, 0)
    mg = MIN_GENES_COMP.get(comp, MIN_GENES)
    if len(sizes) > max_inter or mg != MIN_GENES:
        top_ax.text(1, 1.0, (f"top {max_inter} of " if len(sizes) > max_inter else "") + f"{len(sizes)} intersections ≥ {mg} genes", transform=top_ax.transAxes,
                    ha="right", va="top", fontsize=FS - 1.5, color=MUTED)
    save_figure(fig, FIG / f"F67_fig5c_upset_{comp}", bbox_inches=None)
    plt.close(fig)
    print(comp, "sets:", setsize.to_dict(), "| intersections shown:", len(sizes), flush=True)


def main():
    d = load()
    d.to_csv(OUT / "de_all_celltypes_combined.csv.gz", index=False)
    print(d[sig(d, 0.25)].groupby(["lineage", "cell_type", "comparison"]).size().unstack().to_string(), flush=True)
    G = pd.read_csv(GOF)
    s = d[sig(d, 0.25)]
    tot = s.groupby(["cell_type", "comparison"]).logFC.agg(up=lambda v: (v > 0).sum(), down=lambda v: (v < 0).sum())
    xlim = (-tot.down.max() * 1.05, tot.up.max() * 2.15)            # shared scale for the two count plots
    fig_counts(d, NONNEUR_CTS, "F65_fig5a_deg_counts_nonneuronal", "Non-neuronal cells", (60, 76), True, xlim)
    fig_counts(d, NEUR_CTS, "F65_fig5a_deg_counts_neurons", "Neurons", (60, 70), False, xlim)
    fig_venn(d, G, GLIA_CTS, "F66_fig5b_venn_go", "")
    # neuronal Venn: both MSN types (the main striatal neurons) + the four interneuron types with the most PD genes
    npd = pd.Series({ct: len(venn_sets(d, ct)["PD"]) for ct in NEUR_CTS}).sort_values(ascending=False)
    print("neuronal PD Venn genes:", npd.to_dict(), flush=True)
    ncts = ["MSN-M", "MSN-S"] + [ct for ct in npd.index if not ct.startswith("MSN")][:4]
    fig_venn(d, go_neurons(d, ncts), ncts, "F66_fig5b_venn_go_neurons",
             "Neuronal types: MSN-M, MSN-S and the four interneuron types with the most PD genes; GO background = all GO "
             "library genes (neuronal tables list DEGs only)", ncol=3, size=(183, 118))
    fig_upset(d, "PD", size=(55, 95))
    for comp in ["UPR", "Reactive"]:
        fig_upset(d, comp, size=(63, 95))
    print("done", flush=True)


if __name__ == "__main__":
    main()
