"""30a. Genome-wide ranked gene lists of every astrocyte and microglia subpopulation (R1.15).

Reviewer question: the statement that MH-HSP microglia mirror AR1 astrocytes and M1 microglia resemble AR2 astrocytes
rests on curated gene lists. Here each subpopulation is ranked over all expressed genes, without any gene list:

  state-vs-homeostatic  AR1, AR2, ARPs, WMAs, SVZCs vs A0 (astrocytes); MH_HSP, M1, DAM vs MH (microglia)
  state-vs-rest         every subpopulation vs all the other subpopulations of the same cell type

Two statistics per contrast:
  wilcoxon   cell-level Wilcoxon rank-sum z score (scanpy; the statistic behind the marker tables)
  paired     donor-aware: log2 CPM pseudobulk per donor x region unit, state minus reference in the same unit, one-sample
             t statistic over the units with >= MIN_CELLS cells in both groups (>= MIN_UNITS units)

Astrocyte and microglia subpopulations were defined by independent clusterings, so any agreement between them is not
circular. Sex-chromosome genes are removed because UPR-high donors are all male and AR1/MH_HSP fractions therefore
share a sex signal in both cell types.

Output: results/30_astro_microglia_unbiased/state_rank_lists.csv.gz
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS, glia_counts  # noqa: E402

OUT = RESULTS / "30_astro_microglia_unbiased"
OUT.mkdir(parents=True, exist_ok=True)

STATES = {"Astrocytes": ["A0", "AR1", "AR2", "ARPs", "WMAs", "SVZCs"], "Microglia": ["MH", "MH_HSP", "M1", "DAM"]}
HOMEOSTATIC = {"Astrocytes": "A0", "Microglia": "MH"}
MIN_CELLS, MIN_UNITS, MIN_PCT = 20, 5, 0.03
SEX_GENES = {"XIST", "TSIX", "RPS4Y1", "RPS4Y2", "ZFY", "USP9Y", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "TXLNGY", "NLGN4Y",
             "PCDH11Y", "TBL1Y", "LINC00278", "PRKY", "SRY", "AMELY", "TTTY14", "TTTY15", "TTTY10", "LINC00280",
             "ZFY-AS1", "RPS4XP", "XIST-AS1", "KDM6A"}


def paired_t(logcpm, units, labels, state, ref):
    """one-sample t over units of (state mean - reference mean) of the unit pseudobulk."""
    codes = {u: i for i, u in enumerate(pd.unique(units))}
    rows = []
    for u in codes:
        m = units == u
        ns, nr = (labels[m] == state).sum(), (labels[m] == ref).sum()
        if ns >= MIN_CELLS and nr >= MIN_CELLS:
            rows.append((u, np.asarray(logcpm[m & (labels == state)].mean(axis=0)).ravel()
                         - np.asarray(logcpm[m & (labels == ref)].mean(axis=0)).ravel()))
    if len(rows) < MIN_UNITS:
        return None, len(rows)
    D = np.vstack([r[1] for r in rows])
    t, p = stats.ttest_1samp(D, 0, axis=0)
    return pd.DataFrame({"score": t, "lfc": D.mean(axis=0)}), len(rows)


def main():
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    keep = a.obs["population"].isin(STATES).values
    sub = a[keep].to_memory()
    sub.X = glia_counts(sub)   # counts rebuilt from X for oligodendrocytes, astrocytes, EpCs (layers["counts"] is wrong for them; step 38)
    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)
    sub.obs["unit"] = sub.obs["Subject"].astype(str) + "_" + sub.obs["Region"].astype(str)
    out = []
    for ct, states in STATES.items():
        s = sub[sub.obs["population"] == ct].copy()
        s = s[s.obs["subpopulations"].isin(states)].copy()
        s.obs["subpopulations"] = s.obs["subpopulations"].astype(str).astype("category")
        det = np.zeros(s.n_vars, bool)
        for st in states:
            det |= np.asarray((s[s.obs["subpopulations"] == st].X > 0).mean(axis=0)).ravel() >= MIN_PCT
        det &= ~s.var_names.isin(SEX_GENES)
        s = s[:, det].copy()
        print(ct, s.shape, s.obs["subpopulations"].value_counts().to_dict(), flush=True)
        units, labels = s.obs["unit"].values, s.obs["subpopulations"].astype(str).values
        genes = np.asarray(s.var_names)
        for ref_kind in ["homeostatic", "rest"]:
            for st in states:
                if ref_kind == "homeostatic":
                    if st == HOMEOSTATIC[ct]:
                        continue
                    ref = HOMEOSTATIC[ct]
                    lab = np.where(np.isin(labels, [st, ref]), labels, "other")
                else:
                    ref = "rest"
                    lab = np.where(labels == st, st, "rest")
                # Wilcoxon (cell level)
                s.obs["_g"] = pd.Categorical(lab)
                sc.tl.rank_genes_groups(s, "_g", groups=[st], reference=ref, method="wilcoxon", tie_correct=True,
                                        key_added="_rg")
                r = sc.get.rank_genes_groups_df(s, group=st, key="_rg").set_index("names")
                r = r.reindex(genes)
                out.append(pd.DataFrame({"celltype": ct, "state": st, "reference": ref, "method": "wilcoxon",
                                         "gene": genes, "score": r["scores"].values, "lfc": r["logfoldchanges"].values,
                                         "n_units": np.nan}))
                # paired pseudobulk over units (state vs reference mean of log-normalised cells of the unit)
                if ref_kind == "homeostatic":
                    lab2 = labels
                else:
                    lab2 = np.where(labels == st, st, "rest")
                X = s.X
                pr, nu = paired_t(X, units, lab2, st, ref)
                if pr is not None:
                    out.append(pd.DataFrame({"celltype": ct, "state": st, "reference": ref, "method": "paired",
                                             "gene": genes, "score": pr["score"].values, "lfc": pr["lfc"].values,
                                             "n_units": nu}))
                print(ct, st, "vs", ref, "paired units:", nu, flush=True)
    res = pd.concat(out, ignore_index=True)
    res.to_csv(OUT / "state_rank_lists.csv.gz", index=False)
    print(res.groupby(["celltype", "reference", "method"]).size())


if __name__ == "__main__":
    main()
