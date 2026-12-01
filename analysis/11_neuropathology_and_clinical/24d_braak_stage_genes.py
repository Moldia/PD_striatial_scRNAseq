"""Reviewer 1, comment 4: which genes change between PD donors at LB Braak 4-5 and 3, and what biology they represent.

Input: limma-voom results of 24b (results/24_braak_stage/limma/<CT>__braak45_vs_3_limma.csv).
 1. Top genes per cell type (p < 0.001, ranked by p), with direction and membership of the program modules.
 2. Ranked-list enrichment (gseapy prerank on the moderated t-statistic, 1,000 permutations, seed 0) against MSigDB
    Hallmark 2020 (local Enrichr GMT, as in 22b) and the astrocytic and microglial UPR and Reactive program modules.
Outputs results/24_braak_stage/braak45_vs_3_top_genes.csv, braak45_vs_3_gsea_prerank.csv
"""
import sys
from pathlib import Path
import pandas as pd
import gseapy as gp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

IN = RESULTS / "24_braak_stage"
MOD = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/modules_sc")
HALLMARK = Path.home() / ".cache" / "gseapy" / "Enrichr.MSigDB_Hallmark_2020.gmt"
CTS = ["Astrocytes", "Microglia", "Oligodendrocytes", "OPCs"]
MODULES = {"MODULE astro UPR m1": ("astrocytes", 1), "MODULE astro Reactive m22": ("astrocytes", 22),
           "MODULE micro UPR m9": ("microglia", 9), "MODULE micro Reactive m5": ("microglia", 5)}


def gene_sets():
    gs = {}
    for line in open(HALLMARK):
        f = line.rstrip("\n").split("\t")
        gs["HALLMARK " + f[0]] = [g for g in f[2:] if g]
    for lab, (sub, n) in MODULES.items():
        gs[lab] = pd.read_csv(MOD / sub / f"module{n}.csv")["Gene"].tolist()
    return gs


def main():
    gs = gene_sets()
    mod_of = {}
    for lab in MODULES:
        for g in gs[lab]:
            mod_of.setdefault(g, []).append(lab.replace("MODULE ", ""))
    tops, rows = [], []
    for ct in CTS:
        d = pd.read_csv(IN / "limma" / f"{ct}__braak45_vs_3_limma.csv")
        t = d[d["P.Value"] < 0.001].sort_values("P.Value").copy()
        t["direction"] = t.logFC.gt(0).map({True: "higher at Braak 4-5", False: "lower at Braak 4-5"})
        t["program_module"] = t.gene.map(lambda g: ";".join(mod_of.get(g, [])))
        tops.append(t[["celltype", "gene", "logFC", "t", "P.Value", "adj.P.Val", "direction", "program_module"]])
        rnk = d[["gene", "t"]].dropna().drop_duplicates("gene").set_index("gene")["t"].sort_values(ascending=False)
        res = gp.prerank(rnk=rnk, gene_sets=gs, permutation_num=1000, min_size=10, max_size=500, seed=0,
                         outdir=None, threads=2, verbose=False).res2d
        res["celltype"] = ct
        rows.append(res)
    T = pd.concat(tops); T.to_csv(IN / "braak45_vs_3_top_genes.csv", index=False)
    G = pd.concat(rows).rename(columns={"Term": "term", "FDR q-val": "fdr", "Lead_genes": "leading_edge"})
    G["NES"] = G["NES"].astype(float); G["fdr"] = G["fdr"].astype(float)
    G[["celltype", "term", "NES", "fdr", "leading_edge"]].to_csv(IN / "braak45_vs_3_gsea_prerank.csv", index=False)
    print(T.groupby(["celltype", "direction"]).size().to_string(), flush=True)
    print(T.groupby("celltype").head(12)[["celltype", "gene", "logFC", "P.Value", "program_module"]].round(4).to_string(), flush=True)
    print(G[G.fdr < 0.05][["celltype", "term", "NES", "fdr"]].sort_values(["celltype", "NES"]).round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
