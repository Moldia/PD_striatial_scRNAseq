"""KEGG "Parkinson disease" (hsa05012) in glia: what is in it and what drives the glial scores (R3 KEGG comment).

The 249 genes of KEGG_2021_Human "Parkinson disease" (Enrichr cache of script 30a) are split into functional blocks
(oxidative phosphorylation, proteasome/ubiquitin, ER stress/UPR, apoptosis/mitochondrial pore, microtubules/axonal
transport, calcium signalling, dopamine synapse/neuron, familial PD genes, redox). For astrocytes and microglia
(log-normalised X of the glia object, all genes as background) every block, the full set and the set without each block
are scored per cell with scanpy score_genes, as in the original analysis.
  1. cell level (PD nuclei, as in the manuscript): Cohen's d of each state against the other states of its population
  2. donor level: per donor x region sample, mean score of the state minus mean score of the other nuclei of the
     population (samples with >= 10 nuclei of each); median difference, fraction of samples > 0, Wilcoxon signed-rank
  2b. every subpopulation: mean score per donor x region sample (>= 10 nuclei), all conditions
  3. detection: % of astrocytes / microglia expressing each gene (block summaries; dopamine-neuron genes listed)
Outputs results/43_kegg_pd/{kegg_pd_blocks.csv, cell_level_d.csv, donor_level_paired.csv, subpopulation_sample_scores.csv,
        gene_detection.csv}
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import GLIA_H5AD, RESULTS

OUT = RESULTS / "43_kegg_pd"; OUT.mkdir(parents=True, exist_ok=True)
KEGG = sorted(json.load(open(RESULTS / "30_astro_microglia_unbiased" / "gene_sets" / "KEGG_2021_Human.json"))["Parkinson disease"])
PREFIX = {   # first match wins; entries ending in '*' are prefixes, the others exact symbols
    "Oxidative phosphorylation": ("NDUF*", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6", "SDH*", "UQCR*", "CYC1", "COX*", "ATP5*",
                                  "ATP6", "ATP8", "CYTB"),
    "Proteasome / ubiquitin": ("PSM*", "SEM1", "ADRM1", "UBA*", "UBB", "UBC", "UBE2*", "RPS27A"),
    "ER stress / UPR": ("ATF4", "ATF6", "DDIT3", "EIF2AK3", "EIF2S1", "ERN1", "HSPA5", "XBP1", "MAP3K5", "MAPK8", "MAPK9", "MAPK10"),
    "Familial PD genes": ("SNCA", "SNCAIP", "LRRK2", "PRKN", "PINK1", "PARK7", "UCHL1", "GPR37", "SEPTIN5", "MAPT", "HTRA2"),
    "Dopamine synapse / neuron": ("TH", "SLC6A3", "SLC18A*", "DRD*", "MAOA", "MAOB", "ADCY5", "ADORA2A", "GNAL", "GNAS", "GNAI*", "PRKAC*"),
    "Apoptosis / mitochondrial pore": ("VDAC*", "SLC25A*", "PPIF", "CYCS", "APAF1", "CASP*", "BAX", "BCL2L1", "TRAP1", "DAXX", "TP53",
                                       "MFN*", "MCU"),
    "Microtubules / axonal transport": ("TUBA*", "TUBB*", "TUBAL3", "KIF5*", "KLC*"),
    "Calcium signalling": ("CALM*", "CAMK2*", "ITPR*", "RYR3", "PLCG1"),
    "Redox": ("TXN", "TXN2", "NFE2L2", "DUSP1"),
}
STATES = {"Astrocytes": ["AR1", "AR2"], "Microglia": ["DAM", "MH_HSP", "M1"]}


def block(g):
    for b, pre in PREFIX.items():
        if any(g.startswith(x[:-1]) if x.endswith("*") else g == x for x in pre):
            return b
    return "Other"


def main():
    blocks = pd.DataFrame({"gene": KEGG, "block": [block(g) for g in KEGG]})
    a = ad.read_h5ad(GLIA_H5AD, backed="r")
    keep = a.obs["population"].astype(str).isin(STATES).values
    s = a[np.where(keep)[0]].to_memory()
    s.obs["unit"] = s.obs["Subject"].astype(str) + "_" + s.obs["Region"].astype(str)
    blocks["in_data"] = blocks.gene.isin(s.var_names)
    blocks.to_csv(OUT / "kegg_pd_blocks.csv", index=False)
    print(blocks.groupby("block").agg(n=("gene", "size"), in_data=("in_data", "sum")).to_string(), flush=True)

    sets = {"KEGG PD (all)": KEGG}
    for b in PREFIX:
        sets[b] = blocks.gene[blocks.block == b].tolist()
        sets[f"KEGG PD without {b}"] = blocks.gene[blocks.block != b].tolist()
    det, cell, donor, subpop = [], [], [], []
    for pop, states in STATES.items():
        p = s[s.obs["population"] == pop].copy()
        X = p.X.tocsc() if hasattr(p.X, "tocsc") else p.X
        frac = np.asarray((X > 0).mean(0)).ravel()
        for g, f in zip(p.var_names, frac):
            if g in set(KEGG):
                det.append(dict(population=pop, gene=g, block=block(g), pct_expressing=100 * f))
        for name, gs in sets.items():
            gs = [g for g in gs if g in p.var_names]
            sc.tl.score_genes(p, gs, score_name="sc", random_state=43)
            o = p.obs[["unit", "Condition", "subpopulations"]].assign(sc=p.obs["sc"].values)
            o["subpopulations"] = o["subpopulations"].astype(str)
            g = o.groupby(["unit", "Condition", "subpopulations"], observed=True).sc.agg(["mean", "size"]).reset_index()
            subpop.append(g[g["size"] >= 10].assign(population=pop, set=name))
            for st in states:
                q = o[o.Condition == "PD"]
                x, y = q.sc[q.subpopulations == st], q.sc[q.subpopulations != st]
                sd = np.sqrt(((len(x) - 1) * x.var() + (len(y) - 1) * y.var()) / (len(x) + len(y) - 2))
                cell.append(dict(population=pop, state=st, set=name, n_genes=len(gs), d=(x.mean() - y.mean()) / sd,
                                 n_state=len(x), n_rest=len(y)))
                m = o.assign(is_st=o.subpopulations == st).groupby(["unit", "is_st"]).sc.agg(["mean", "size"]).unstack()
                m = m[(m[("size", True)] >= 10) & (m[("size", False)] >= 10)]
                diff = m[("mean", True)] - m[("mean", False)]
                donor.append(dict(population=pop, state=st, set=name, n_samples=len(diff), median_diff=diff.median(),
                                  frac_positive=(diff > 0).mean(), p_wilcoxon=stats.wilcoxon(diff).pvalue if len(diff) >= 5 else np.nan))
            print(pop, name, flush=True)
    pd.DataFrame(det).to_csv(OUT / "gene_detection.csv", index=False)
    C = pd.DataFrame(cell); C.to_csv(OUT / "cell_level_d.csv", index=False)
    D = pd.DataFrame(donor); D.to_csv(OUT / "donor_level_paired.csv", index=False)
    pd.concat(subpop).to_csv(OUT / "subpopulation_sample_scores.csv", index=False)
    print(C.pivot_table(index="set", columns="state", values="d").round(2).to_string())
    print(D.pivot_table(index="set", columns="state", values="median_diff").round(3).to_string())
    print(D.pivot_table(index="set", columns="state", values="p_wilcoxon").to_string())


if __name__ == "__main__":
    main()
