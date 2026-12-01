"""32b. Donor-aware differential expression in vascular and immune cells (R1.17).

Pseudobulk (donor x region unit) DESeq2 models, one per cell type and region, with the covariates used elsewhere in the
revision (age, sex, PMI, brain bank), for
  PD vs control, UPR-high vs other donors, Reactive vs other donors
in: vascular cells (all, endothelial cells, pericytes), fibroblasts, perivascular macrophages (PM) and lymphocytes.
Lymphocytes (1,096 nuclei) are included only if enough units reach the minimum number of cells.
The two regions are combined with Stouffer's method on the Wald statistics, and the combined statistic is used
for pre-ranked GSEA (Hallmark, GO biological process, Reactome, KEGG).

Run in the liana environment (pydeseq2, gseapy). Output: results/32_vascular_immune/de_*.csv, gsea_*.csv
"""
import sys
import json
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy import stats
import gseapy
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings("ignore")
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS  # noqa: E402

OUT = RESULTS / "32_vascular_immune"
OUT.mkdir(parents=True, exist_ok=True)
GS = RESULTS / "30_astro_microglia_unbiased" / "gene_sets"
LIBS = ["MSigDB_Hallmark_2020", "GO_Biological_Process_2023", "Reactome_Pathways_2024", "KEGG_2021_Human"]
MIN_CELLS, MIN_UNITS_PER_ARM = 10, 4
SEX = {"XIST", "TSIX", "RPS4Y1", "RPS4Y2", "ZFY", "USP9Y", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "TXLNGY", "NLGN4Y",
       "PCDH11Y", "TBL1Y", "LINC00278", "PRKY", "KDM6A"}
SETS = {  # name -> (column, values)
    "Vascular": ("population", ["Vascular"]), "Endothelial": ("subpopulations", ["Endothelial"]),
    "Pericytes": ("subpopulations", ["Pericytes"]), "Fibroblasts": ("population", ["Fibroblasts"]),
    "PM": ("population", ["PM"]), "Lymphocytes": ("population", ["Lymphocytes"]),
}
COMPARISONS = ["PD_vs_Control", "UPR_vs_Other", "Reactive_vs_Other"]


def units_table():
    u = pd.concat([pd.read_csv(RESULTS / "05_de" / "inputs" / f"Astrocytes_{r}" / "units.csv") for r in ["Putamen", "Caudate"]])
    return u.drop_duplicates("unit").set_index("unit")


def main():
    a = ad.read_h5ad(GLIA_H5AD)
    a.obs["unit"] = a.obs["Subject"].astype(str) + "_" + a.obs["Region"].astype(str)
    U = units_table()
    libs = {l: json.load(open(GS / f"{l}.json")) for l in LIBS}
    summary, z_all = [], {}
    for name, (col, vals) in SETS.items():
        m = a.obs[col].isin(vals).values
        sub = a[m]
        X = sub.layers["counts"].tocsr()
        unit_codes = pd.Categorical(sub.obs["unit"])
        ind = sp.csr_matrix((np.ones(len(unit_codes)), (unit_codes.codes, np.arange(len(unit_codes)))),
                            shape=(len(unit_codes.categories), len(unit_codes)))
        pb = pd.DataFrame((ind @ X).toarray(), index=unit_codes.categories, columns=sub.var_names)
        ncell = pd.Series(np.bincount(unit_codes.codes, minlength=len(unit_codes.categories)), index=unit_codes.categories)
        for comp in COMPARISONS:
            zs = {}
            for region in ["Putamen", "Caudate"]:
                us = U[(U["Region"] == region) & U.index.isin(ncell[ncell >= MIN_CELLS].index)].copy()
                if comp == "PD_vs_Control":
                    us["group"] = us["Condition"]
                    case, ref = "PD", "Control"
                else:
                    case = comp.split("_")[0]
                    us = us[us["final_group"].isin([case, "Other"])]
                    us["group"] = us["final_group"].replace({"Other": "ref"})
                    case, ref = case, "ref"
                n_case, n_ref = (us["group"] == case).sum(), (us["group"] == ref).sum()
                rec = dict(celltype=name, comparison=comp, region=region, n_case=int(n_case), n_ref=int(n_ref))
                if min(n_case, n_ref) < MIN_UNITS_PER_ARM:
                    rec["status"] = "too few units"; summary.append(rec); continue
                counts = pb.loc[us.index]
                keep = ((counts > 0).mean(axis=0) >= 0.25) & (counts.sum(axis=0) >= 20) & ~counts.columns.isin(SEX)
                counts = counts.loc[:, keep]
                md = us[["group", "age", "sex", "pmi_h", "origin"]].copy()
                md["age_s"] = (md["age"] - md["age"].mean()) / md["age"].std()
                md["pmi_s"] = (md["pmi_h"] - md["pmi_h"].mean()) / md["pmi_h"].std()
                md["group"] = pd.Categorical(md["group"], categories=[ref, case])
                design = "~ group + age_s + sex + pmi_s" + (" + origin" if md["origin"].nunique() > 1 else "")
                try:
                    dds = DeseqDataSet(counts=counts.astype(int), metadata=md, design=design, quiet=True)
                    dds.deseq2()
                    ds = DeseqStats(dds, contrast=["group", case, ref], quiet=True)
                    ds.summary()
                    r = ds.results_df
                except Exception as e:
                    rec["status"] = f"failed: {repr(e)[:80]}"; summary.append(rec); continue
                r["celltype"], r["comparison"], r["region"] = name, comp, region
                r.reset_index(names="gene").to_csv(OUT / f"de_{name}_{region}_{comp}.csv.gz", index=False)
                zs[region] = r["stat"]
                rec.update(status="ok", n_genes=len(r), n_deg_padj05=int((r["padj"] < 0.05).sum()),
                           n_deg_p001=int((r["pvalue"] < 0.001).sum()))
                summary.append(rec)
                print(rec, flush=True)
            if len(zs) == 2:
                z = pd.concat(zs, axis=1).dropna()
                s = z.sum(axis=1) / np.sqrt(2)
                z_all[f"{name}__{comp}"] = s
                p = 2 * stats.norm.sf(np.abs(s))
                q = stats.false_discovery_control(p)
                summary.append(dict(celltype=name, comparison=comp, region="combined", status="ok", n_genes=len(s),
                                    n_deg_padj05=int((q < 0.05).sum()), n_deg_p001=int((p < 0.001).sum())))
                rnk = s.sort_values(ascending=False)
                rows = []
                for lib in LIBS:
                    try:
                        res = gseapy.prerank(rnk=rnk, gene_sets=libs[lib], min_size=10, max_size=500, permutation_num=1000,
                                             seed=7, threads=4, no_plot=True, verbose=False).res2d
                    except Exception as e:
                        print("gsea failed", name, comp, lib, repr(e)[:100]); continue
                    res = res[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]].copy()
                    res["library"] = lib
                    rows.append(res)
                if rows:
                    pd.concat(rows).to_csv(OUT / f"gsea_{name}_{comp}.csv", index=False)
    pd.DataFrame(summary).to_csv(OUT / "de_summary.csv", index=False)
    pd.DataFrame(z_all).to_csv(OUT / "de_stouffer_z.csv")


if __name__ == "__main__":
    main()
