"""32e. Summarise MAST (donor x region random effect) for vascular and immune cell types (R1.17).

Replaces the DESeq2 pseudobulk statistics (32b) in Response Figure 26E-G by the primary method of the revision; DESeq2 stays
as the donor-level check (concordance table). Per cell type and contrast the two regions are combined with Stouffer's method
on signed z scores (from the hurdle p value and the sign of the log2 fold change), followed by pre-ranked GSEA (as in 32b).
Inputs : results/32_vascular_immune/mast_out/<celltype>_<region>__<comparison>__MAST_RE.csv (scripts 32d + 05b)
Outputs: results/32_vascular_immune/mast_de_summary.csv, mast_stouffer_z.csv, mast_gsea_<celltype>_<comparison>.csv,
         mast_vs_deseq2_concordance.csv
"""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import gseapy

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS  # noqa: E402

R32 = RESULTS / "32_vascular_immune"
IN = R32 / "mast_out"
GS = RESULTS / "30_astro_microglia_unbiased" / "gene_sets"
LIBS = ["MSigDB_Hallmark_2020", "GO_Biological_Process_2023", "Reactome_Pathways_2024", "KEGG_2021_Human"]
CELLTYPES = ["Vascular", "Endothelial", "Pericytes", "Fibroblasts", "PM"]
COMPS = ["PD_vs_Control", "UPR_vs_Other", "Reactive_vs_Other"]
SEX = {"XIST", "TSIX", "RPS4Y1", "RPS4Y2", "ZFY", "USP9Y", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "TXLNGY", "NLGN4Y", "PCDH11Y", "TBL1Y", "LINC00278", "PRKY", "KDM6A"}


def load(ct, region, comp):
    for m in ["MAST_RE", "MAST_fixed"]:
        f = IN / f"{ct}_{region}__{comp}__{m}.csv"
        if f.exists():
            d = pd.read_csv(f)
            d = d[~d["primerid"].isin(SEX)].drop_duplicates("primerid").set_index("primerid")
            d["z"] = stats.norm.isf(d["p_hurdle"].clip(lower=1e-300) / 2) * np.sign(d["logFC"])
            return d, m
    return None, None


def main():
    libs = {l: json.load(open(GS / f"{l}.json")) for l in LIBS}
    summ, zs = [], {}
    for ct in CELLTYPES:
        for comp in COMPS:
            per = {}
            for region in ["Putamen", "Caudate"]:
                d, m = load(ct, region, comp)
                if d is None:
                    continue
                per[region] = d
                summ.append(dict(celltype=ct, comparison=comp, region=region, model=m, n_genes=len(d), n_deg_fdr05=int((d["padj"] < 0.05).sum()),
                                 n_deg_fdr05_lfc025=int(((d["padj"] < 0.05) & (d["logFC"].abs() > 0.25)).sum())))
            if len(per) < 2:
                continue
            z = pd.concat({k: v["z"] for k, v in per.items()}, axis=1).dropna()
            s = z.sum(axis=1) / np.sqrt(2)
            zs[f"{ct}__{comp}"] = s
            q = stats.false_discovery_control(2 * stats.norm.sf(np.abs(s)))
            summ.append(dict(celltype=ct, comparison=comp, region="combined", model="Stouffer", n_genes=len(s), n_deg_fdr05=int((q < 0.05).sum()),
                             n_deg_fdr05_lfc025=np.nan))
            if comp == "PD_vs_Control":
                continue
            rnk = s.sort_values(ascending=False)
            rows = []
            for lib in LIBS:
                try:
                    r = gseapy.prerank(rnk=rnk, gene_sets=libs[lib], min_size=10, max_size=500, permutation_num=1000, seed=7, threads=4,
                                       no_plot=True, verbose=False).res2d[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]].copy()
                    r["library"] = lib
                    rows.append(r)
                except Exception as e:
                    print("gsea failed", ct, comp, lib, repr(e)[:80])
            if rows:
                pd.concat(rows).to_csv(R32 / f"mast_gsea_{ct}_{comp}.csv", index=False)
            print(ct, comp, flush=True)
    pd.DataFrame(summ).to_csv(R32 / "mast_de_summary.csv", index=False)
    Z = pd.DataFrame(zs)
    Z.to_csv(R32 / "mast_stouffer_z.csv")
    old = pd.read_csv(R32 / "de_stouffer_z.csv", index_col=0)
    rows = []
    for c in Z.columns:
        if c in old.columns:
            g = Z[c].dropna().index.intersection(old[c].dropna().index)
            rows.append(dict(contrast=c, n_genes=len(g), spearman_z_mast_vs_deseq2=stats.spearmanr(Z.loc[g, c], old.loc[g, c])[0]))
    pd.DataFrame(rows).to_csv(R32 / "mast_vs_deseq2_concordance.csv", index=False)
    print(pd.DataFrame(rows))


if __name__ == "__main__":
    main()
