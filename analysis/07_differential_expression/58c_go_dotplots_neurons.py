"""GO BP dot plots for the Venn categories of Fig. 5B: glia (ED9 C) and neurons (ED11 D), drawn with script 28's fig_go
(legend sizes adapted): top 3 terms (adj. p < 0.05) per Venn category, dot size = gene ratio, colour = -log10 adj. p.
No minimum gene overlap (as script 28). 2026-11-23: glial plots added here (replace F33h_go_<celltype> of script 28,
same terms) so both sets share one style; title shortened to the cell type; plotted terms exported for ED Table 21.
Input  results/28_fig4_de/go_bp_venn_categories_mast_re.csv (glia; background = genes tested in the cell type)
Input  results/58_fig5abc/go_bp_venn_categories_neurons.csv (script 58; GO BP 2023, background = library genes)
Output figures/58_fig5abc/F68_go_neurons_<celltype>.{pdf,png}
"""
import importlib.util
import sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
spec = importlib.util.spec_from_file_location("s28", next(__import__("pathlib").Path(__file__).resolve().parents[1].glob("*/28_fig4_de_programs.py")))
s28 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s28)   # main() guarded; sets the same style
from common import RESULTS, FIGURES

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from style import save_figure


def nice(v):
    """Round a gene ratio for the legend (1, 2 or 5 x 10^k)."""
    e = 10 ** np.floor(np.log10(v)); m = v / e
    return (1 if m < 1.5 else 2 if m < 3.5 else 5) * e


def fig_go(G, ct, stem, top_n=3):
    """script 28's fig_go with two changes: legend sizes follow this plot's gene-ratio range (28 always shows
    0.05/0.1/0.2, which balloons when the ratios are small) and a minimum width (few categories, long terms)."""
    g = G[(G.cell_type == ct)].copy()
    g["Gene_Ratio"] = g.Overlap.map(lambda x: int(x.split("/")[0]) / int(x.split("/")[1]))
    g["-log10_Pval"] = -np.log10(g["Adjusted P-value"] + 1e-10)
    sig = g[g["Adjusted P-value"] < 0.05]
    terms = set(sig.sort_values("Adjusted P-value").groupby("Category").head(top_n).Term)
    if len(terms) < 2:
        print(f"  {ct}: {len(terms)} term(s), no plot", flush=True); return None
    cats = [c for c in s28.CATS if c in g.Category.unique()]
    P = g[g.Term.isin(terms)].pivot_table(index="Term", columns="Category", values="-log10_Pval", aggfunc="max").reindex(columns=cats).fillna(0)
    R = g[g.Term.isin(terms)].pivot_table(index="Term", columns="Category", values="Gene_Ratio", aggfunc="max").reindex(index=P.index, columns=cats).fillna(0)
    lead = P.idxmax(axis=1).map({c: i for i, c in enumerate(cats)})
    order = pd.DataFrame({"lead": lead, "mx": P.max(axis=1)}).sort_values(["lead", "mx"], ascending=[True, False]).index
    P, R = P.loc[order], R.loc[order]
    cmap = sns.color_palette("rocket_r", as_cmap=True)
    vmax = max(1.0, P.values.max()); rmax = max(R.values.max(), 1e-9)
    fig, ax = plt.subplots(figsize=(max(7.5, 0.9 * len(cats) + 3.5), max(3, 0.3 * len(order) + 1.5)))
    for j, c in enumerate(cats):
        for i, t in enumerate(order):
            ax.scatter(j, i, s=10 + 440 * R.loc[t, c] / rmax, c=[P.loc[t, c]], cmap=cmap, vmin=0, vmax=vmax,
                       edgecolor="0.05", linewidth=0.5, zorder=3)
    ax.set_xticks(range(len(cats)), cats, rotation=45, ha="right"); ax.set_yticks(range(len(order)), order)
    ax.invert_yaxis(); ax.set_xlim(-0.6, len(cats) - 0.4); ax.set_xlabel("Overlap Category")
    ax.set_title(ct, fontsize=9)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, vmax))
    fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02, label="-log10(Adj P-val)")
    for v in sorted({nice(rmax / 4), nice(rmax / 2), nice(rmax)}):
        ax.scatter([], [], s=10 + 440 * v / rmax, c="white", edgecolor="0.05", linewidth=0.5, label=f"{v:g}")
    ax.legend(title="Gene Ratio", bbox_to_anchor=(1.18, 1), loc="upper left", frameon=False, labelspacing=1.2)
    fig.tight_layout()
    save_figure(fig, FIG / stem)
    plt.close(fig)
    return stem


FIG = FIGURES / "58_fig5abc"
for lineage, src, cts in [
        ("glia", RESULTS / "28_fig4_de" / "go_bp_venn_categories_mast_re.csv", ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]),
        ("neurons", RESULTS / "58_fig5abc" / "go_bp_venn_categories_neurons.csv", ["MSN-M", "MSN-S", "SST/GRIK3", "PVALB", "SST/NPY", "PTHLH"])]:
  G = pd.read_csv(src)
  rows = []
  for ct in cts:
      g = G[G.cell_type == ct]
      n = g[g["Adjusted P-value"] < 0.05].Category.value_counts().to_dict()
      print(ct, "categories with adj. p < 0.05 terms:", n or "none", flush=True)
      fig_go(G, ct, f"F68_go_{lineage}_{ct.replace('/', '-')}")
      sig = g[g["Adjusted P-value"] < 0.05].sort_values("Adjusted P-value").groupby("Category").head(3)
      k1 = sig[sig.Overlap.str.split("/").str[0].astype(int) < 2]
      print(f"  plotted terms supported by a single gene: {len(k1)} of {len(sig)}", flush=True)
      # every dot of the plot: the selected terms in all categories (selected = top 3 of that category)
      shown = g[g.Term.isin(set(sig.Term))].copy()
      shown["selected_top3"] = shown.set_index(["Term", "Category"]).index.isin(sig.set_index(["Term", "Category"]).index)
      if shown.Term.nunique() >= 2:
          rows.append(shown.assign(n_overlap=shown.Overlap.str.split("/").str[0].astype(int)))
  pd.concat(rows).to_csv(RESULTS / "58_fig5abc" / f"go_dotplot_terms_{lineage}.csv", index=False)
