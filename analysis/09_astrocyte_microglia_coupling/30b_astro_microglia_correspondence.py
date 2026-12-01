"""30b. Unbiased astrocyte-microglia correspondence from the ranked lists of 30a (R1.15).

For every pair (astrocyte subpopulation, microglia subpopulation) the two genome-wide rankings are compared
  (i)   Spearman correlation over the genes shared by both rankings
  (ii)  overlap of the top-N up-regulated genes (hypergeometric test, background = shared genes)
  (iii) rank-rank hypergeometric overlap (RRHO, stratified in the four quadrants of Cahill et al. 2018); the maximum
        -log10 p of the up-up quadrant is compared with a permutation null of the microglia ranking
and the rankings are then summarised with pre-ranked GSEA (GO biological process, Reactome, KEGG, MSigDB Hallmark),
without any curated list of the manuscript.

A third, independent line uses the donor-group contrasts of the MAST random-effect models (script 05; UPR-high vs other
donors and Reactive vs other donors, per region) in astrocytes and microglia: the astrocyte and microglia effect sizes
of the same donor group are correlated, and the 2 x 2 matrix (UPR/Reactive in astrocytes x UPR/Reactive in microglia)
shows whether the correspondence is program-specific.

Outputs in results/30_astro_microglia_unbiased/: correlation_matrices.csv, topN_overlap.csv, rrho_*.npz, rrho_summary.csv,
gsea_<list>.csv (all libraries), gsea_nes_matrix_*.csv, gsea_pair_concordance.csv, donor_group_*.csv
"""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import hypergeom
import gseapy

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS  # noqa: E402

OUT = RESULTS / "30_astro_microglia_unbiased"
DE = RESULTS / "05_de" / "out"
TOPN = 200
RRHO_STEP = 200
N_PERM = 200
LIBS = ["MSigDB_Hallmark_2020", "GO_Biological_Process_2023", "Reactome_Pathways_2024", "KEGG_2021_Human"]
KEY_PAIRS = [("AR1", "MH_HSP"), ("AR2", "M1"), ("AR1", "M1"), ("AR2", "MH_HSP")]
SEX = {"XIST", "TSIX", "RPS4Y1", "RPS4Y2", "ZFY", "USP9Y", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "TXLNGY", "NLGN4Y",
       "PCDH11Y", "TBL1Y", "LINC00278", "PRKY", "KDM6A"}
RNG = np.random.default_rng(1)


def lists(rl, method, reference):
    """reference 'homeostatic' = A0 for astrocytes and MH for microglia (stored under their names in 30a)."""
    ref = rl["reference"].replace({"A0": "homeostatic", "MH": "homeostatic"})
    sub = rl[(rl["method"] == method) & (ref == reference)]
    return {(ct, st): g.set_index("gene")["score"].dropna() for (ct, st), g in sub.groupby(["celltype", "state"])}


def rrho_grid(a, b, step=RRHO_STEP):
    """RRHO of two score vectors (same genes, same order): -log10 hypergeometric upper tail of the overlap between
    the top-i genes of a and the top-j genes of b on a grid of cut-offs i, j = step, 2*step, ..."""
    n = len(a)
    idx = np.arange(step, n + 1, step)
    k = len(idx)
    rank_a = np.empty(n, int); rank_a[np.argsort(-a)] = np.arange(n)
    rank_b = np.empty(n, int); rank_b[np.argsort(-b)] = np.arange(n)
    ba, bb = rank_a // step, rank_b // step
    ok = (ba < k) & (bb < k)          # genes beyond the last cut-off are not counted
    H = np.zeros((k, k))
    np.add.at(H, (ba[ok], bb[ok]), 1)
    O = H.cumsum(0).cumsum(1)
    I, J = np.meshgrid(idx, idx, indexing="ij")
    p = hypergeom.sf(O - 1, n, I, J)
    return -np.log10(np.clip(p, 1e-300, 1)), idx


def rrho_quadrants(a, b):
    """-log10 p grids for the four quadrants: up-up, down-down, up-down, down-up (RRHO2)."""
    return {"up-up": rrho_grid(a, b)[0], "down-down": rrho_grid(-a, -b)[0],
            "up-down": rrho_grid(a, -b)[0], "down-up": rrho_grid(-a, b)[0]}


def run_gsea(score, name, libs_cache):
    rnk = score[~score.index.duplicated()].sort_values(ascending=False)
    rows = []
    for lib in LIBS:
        res = gseapy.prerank(rnk=rnk, gene_sets=libs_cache[lib], min_size=10, max_size=500, permutation_num=1000,
                             seed=7, threads=4, no_plot=True, verbose=False).res2d
        res = res[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]].copy()
        res["library"] = lib
        rows.append(res)
    df = pd.concat(rows)
    for c in ["ES", "NES", "NOM p-val", "FDR q-val"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df.to_csv(OUT / f"gsea_{name}.csv", index=False)
    return df


def main():
    rl = pd.read_csv(OUT / "state_rank_lists.csv.gz")
    libs_cache = {l: json.load(open(OUT / "gene_sets" / f"{l}.json")) for l in LIBS}
    corr_rows, top_rows, rrho_rows = [], [], []
    ranked = {}
    for method in ["wilcoxon", "paired"]:
        for reference in ["homeostatic", "rest"]:
            L = lists(rl, method, reference)
            astro = {k[1]: v for k, v in L.items() if k[0] == "Astrocytes"}
            micro = {k[1]: v for k, v in L.items() if k[0] == "Microglia"}
            for sa, va in astro.items():
                for sm, vm in micro.items():
                    g = va.index.intersection(vm.index)
                    rho, p = stats.spearmanr(va[g], vm[g])
                    corr_rows.append(dict(method=method, reference=reference, astro=sa, micro=sm, n_genes=len(g),
                                          spearman=rho))
                    up_a = set(va[g].nlargest(TOPN).index); up_m = set(vm[g].nlargest(TOPN).index)
                    dn_a = set(va[g].nsmallest(TOPN).index); dn_m = set(vm[g].nsmallest(TOPN).index)
                    for dirn, A, M in [("up", up_a, up_m), ("down", dn_a, dn_m)]:
                        k = len(A & M)
                        top_rows.append(dict(method=method, reference=reference, astro=sa, micro=sm, direction=dirn,
                                             n_genes=len(g), overlap=k, expected=TOPN * TOPN / len(g),
                                             p=hypergeom.sf(k - 1, len(g), TOPN, TOPN), shared=";".join(sorted(A & M))))
            ranked[(method, reference)] = (astro, micro)
    corr = pd.DataFrame(corr_rows)
    corr.to_csv(OUT / "correlation_matrices.csv", index=False)
    top = pd.DataFrame(top_rows)
    top["q"] = top.groupby(["method", "reference", "direction"])["p"].transform(
        lambda x: pd.Series(stats.false_discovery_control(x.values), index=x.index))
    top.to_csv(OUT / "topN_overlap.csv", index=False)

    # RRHO for the key pairs (Wilcoxon, vs homeostatic) with permutation null of the up-up maximum
    astro, micro = ranked[("wilcoxon", "homeostatic")]
    for sa, sm in KEY_PAIRS:
        g = astro[sa].index.intersection(micro[sm].index)
        a, b = astro[sa][g].values, micro[sm][g].values
        quad = rrho_quadrants(a, b)
        np.savez_compressed(OUT / f"rrho_{sa}_{sm}.npz", **{k.replace("-", "_"): v for k, v in quad.items()})
        null = np.empty(N_PERM)
        for i in range(N_PERM):
            null[i] = rrho_grid(a, RNG.permutation(b))[0].max()
        row = dict(astro=sa, micro=sm, n_genes=len(g))
        for k, v in quad.items():
            row[f"max_{k}"] = v.max()
        row["perm_p_up_up"] = (1 + (null >= quad["up-up"].max()).sum()) / (1 + N_PERM)
        row["null_max_mean"] = null.mean()
        rrho_rows.append(row)
        print(row, flush=True)
    pd.DataFrame(rrho_rows).to_csv(OUT / "rrho_summary.csv", index=False)

    # pre-ranked GSEA of every state-vs-homeostatic list
    L = lists(rl, "wilcoxon", "homeostatic")
    nes = {}
    for (ct, st), v in L.items():
        df = run_gsea(v, f"{ct}_{st}_vs_homeostatic", libs_cache)
        nes[f"{ct}:{st}"] = df.set_index(["library", "Term"])["NES"]
        print("gsea", ct, st, (df["FDR q-val"] < 0.05).sum(), flush=True)
    nes = pd.DataFrame(nes)
    nes.to_csv(OUT / "gsea_nes_matrix_state_vs_homeostatic.csv")
    conc = []
    for lib in LIBS + ["all"]:
        sub = nes if lib == "all" else nes.loc[lib]
        for sa in [c for c in nes.columns if c.startswith("Astrocytes:")]:
            for sm in [c for c in nes.columns if c.startswith("Microglia:")]:
                d = sub[[sa, sm]].dropna()
                rho = stats.spearmanr(d[sa], d[sm])[0]
                conc.append(dict(library=lib, astro=sa.split(":")[1], micro=sm.split(":")[1], n_terms=len(d), spearman_nes=rho))
    pd.DataFrame(conc).to_csv(OUT / "gsea_pair_concordance.csv", index=False)

    # shared enriched terms for the key pairs
    sh = []
    for sa, sm in KEY_PAIRS:
        a = pd.read_csv(OUT / f"gsea_Astrocytes_{sa}_vs_homeostatic.csv")
        m = pd.read_csv(OUT / f"gsea_Microglia_{sm}_vs_homeostatic.csv")
        d = a.merge(m, on=["library", "Term"], suffixes=("_astro", "_micro"))
        d["astro"], d["micro"] = sa, sm
        d["shared_up"] = (d["FDR q-val_astro"] < 0.05) & (d["FDR q-val_micro"] < 0.05) & (d["NES_astro"] > 0) & (d["NES_micro"] > 0)
        d["shared_down"] = (d["FDR q-val_astro"] < 0.05) & (d["FDR q-val_micro"] < 0.05) & (d["NES_astro"] < 0) & (d["NES_micro"] < 0)
        d["discordant"] = (d["FDR q-val_astro"] < 0.05) & (d["FDR q-val_micro"] < 0.05) & (np.sign(d["NES_astro"]) != np.sign(d["NES_micro"]))
        d["only_astro"] = (d["FDR q-val_astro"] < 0.05) & ~(d["FDR q-val_micro"] < 0.05)
        d["only_micro"] = ~(d["FDR q-val_astro"] < 0.05) & (d["FDR q-val_micro"] < 0.05)
        sh.append(d.drop(columns=["Lead_genes_astro", "Lead_genes_micro"]))
    sh = pd.concat(sh)
    sh.to_csv(OUT / "gsea_shared_terms_key_pairs.csv", index=False)
    print(sh.groupby(["astro", "micro"])[["shared_up", "shared_down", "discordant", "only_astro", "only_micro"]].sum())

    # donor-group programs (MAST random-effect models, 05)
    dg = {}
    for ct, tag in [("Astrocytes", "astro"), ("Microglia", "micro")]:
        for comp in ["UPR_vs_Other", "Reactive_vs_Other", "PD_vs_Control"]:
            zs = []
            for reg in ["Putamen", "Caudate"]:
                d = pd.read_csv(DE / f"{ct}_{reg}__{comp}__MAST_RE.csv")
                d = d[~d["primerid"].isin(SEX)].drop_duplicates("primerid").set_index("primerid")
                p = d["p_hurdle"].clip(lower=1e-300)
                z = stats.norm.isf(p / 2) * np.sign(d["logFC"])
                zs.append(pd.Series(z, name=reg))
            z = pd.concat(zs, axis=1).dropna()
            dg[(tag, comp)] = z.sum(axis=1) / np.sqrt(z.shape[1])
    rows = []
    for ca in ["UPR_vs_Other", "Reactive_vs_Other", "PD_vs_Control"]:
        for cm in ["UPR_vs_Other", "Reactive_vs_Other", "PD_vs_Control"]:
            a, m = dg[("astro", ca)], dg[("micro", cm)]
            g = a.index.intersection(m.index)
            rows.append(dict(astro_contrast=ca, micro_contrast=cm, n_genes=len(g), spearman=stats.spearmanr(a[g], m[g])[0]))
    pd.DataFrame(rows).to_csv(OUT / "donor_group_astro_micro_correlation.csv", index=False)
    print(pd.DataFrame(rows))
    pd.DataFrame({f"{k[0]}__{k[1]}": v for k, v in dg.items()}).to_csv(OUT / "donor_group_stouffer_z.csv")
    dgn = {}
    for k, v in dg.items():
        if k[1] in ("UPR_vs_Other", "Reactive_vs_Other"):
            df = run_gsea(v, f"donorgroup_{k[0]}_{k[1]}", libs_cache)
            dgn[f"{k[0]}:{k[1]}"] = df.set_index(["library", "Term"])["NES"]
    pd.DataFrame(dgn).to_csv(OUT / "gsea_nes_matrix_donor_groups.csv")


if __name__ == "__main__":
    main()
