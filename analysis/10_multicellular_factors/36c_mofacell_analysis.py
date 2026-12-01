"""MOFAcell factors: what they capture and how much of each factor is a shared gene program (R1.15; 2026-10-21).

1. Factor scores vs donor programs and covariates (all donor x region units): PD vs control, UPR-high vs other and
   Reactive vs other samples (revised groups, script 03; Mann-Whitney U, AUC), region, sex, brain bank, age, PMI;
   Spearman correlation with the module scores used to define the groups (astro UPR m1 / Reactive m22, micro UPR m9 /
   Reactive m5) and with the fractions of AR1, AR2, MH_HSP, M1 and DAM within their population. BH within each family.
2. Gene sharing between cell types. For every factor and view, each gene expressed in the view (all filtered genes, not
   only the variable genes used by MOFA) is correlated with the factor score over the units of that view (Spearman on
   log-CPM). For each pair of views: Spearman correlation of these gene-factor correlations over the genes expressed in
   both views, and the number of genes shared by the 100 most positively associated genes of both views
   (hypergeometric p; universe = genes expressed in both views). The same for the MOFA weights over shared variable genes.
3. Pathway-level sharing: GSEA prerank (gseapy, Hallmark 2020, 1,000 permutations, seed 0) of the gene-factor
   correlations of each view for the UPR and Reactive factors; Spearman correlation of the NES between views.
4. Robustness: refits with other numbers of variable genes / factors / seeds (36b with arguments); the factor that
   best separates UPR-high (Reactive) samples, its correlation with the main factor and the astrocyte-microglia top-gene
   overlap.
Outputs results/36_mofacell/{factor_associations,factor_gene_correlations,factor_sharing,factor_gsea,
factor_gsea_sharing,refits}.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import mudata as md_
import gseapy as gp
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, GLIA_OBS, load_metadata

OUT = RESULTS / "36_mofacell"
TOP = 100
HALLMARK = Path.home() / ".cache" / "gseapy" / "Enrichr.MSigDB_Hallmark_2020.gmt"
PROGRAM_FACTORS = {"Reactive": "Factor2", "UPR": "Factor3"}   # set from the associations below (AUC 0.94 / 0.98)
STATES = {"AR1": "Astrocytes", "AR2": "Astrocytes", "MH_HSP": "Microglia", "M1": "Microglia", "DAM": "Microglia"}
PROGS = {"S5_scores_astro_mean_upr": "Astro UPR score", "S5b_scores_astro_m22_mean_reactive": "Astro Reactive score",
         "S5c_scores_micro_mean_upr": "Micro UPR score", "S5c_scores_micro_mean_reactive": "Micro Reactive score"}


def rank_rows(X):
    return np.apply_along_axis(stats.rankdata, 0, X)


def gene_factor_cor(x, f):
    """Spearman correlation of every column of x (units x genes) with f."""
    rx = rank_rows(x)
    rf = stats.rankdata(f)
    rx = (rx - rx.mean(0)) / (rx.std(0) + 1e-12)
    rf = (rf - rf.mean()) / rf.std()
    return (rx * rf[:, None]).mean(0)


def unit_table():
    u = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", index_col=0)
    meta = load_metadata()
    u["Subject"] = u.Subject.astype(str)
    u = u.join(meta[["pmi_h", "origin"]], on="Subject")
    o = pd.read_csv(GLIA_OBS, usecols=["Subject", "Region", "subpopulations", "population"])
    o["unit"] = o.Subject.astype(str) + "_" + o.Region
    for s, p in STATES.items():
        n = o[o.population == p].groupby("unit").size()
        k = o[o.subpopulations == s].groupby("unit").size().reindex(n.index).fillna(0)
        u[f"f_{s}"] = (k / n).where(n >= 20)
    return u


def associations(F, u):
    d = F.join(u, how="inner")
    rows = []
    for f in [c for c in F if c.startswith("Factor")]:
        def mwu(mask, name, fam):
            a, b = d.loc[mask, f].dropna(), d.loc[~mask, f].dropna()
            r = stats.mannwhitneyu(a, b)
            rows.append(dict(factor=f, test=name, family=fam, stat=r.statistic / (len(a) * len(b)), p=r.pvalue,
                             n=len(a) + len(b), kind="AUC"))
        cl = d.final_group.isin(["UPR", "Reactive", "Other"])
        mwu(d.Condition == "PD", "PD vs control", "design")
        g = d[cl]
        for k in ["UPR", "Reactive"]:
            a, b = g.loc[g.final_group == k, f], g.loc[g.final_group != k, f]
            r = stats.mannwhitneyu(a, b)
            rows.append(dict(factor=f, test=f"{k} vs other samples", family="design", stat=r.statistic / (len(a) * len(b)),
                             p=r.pvalue, n=len(g), kind="AUC"))
        mwu(d.Region == "Putamen", "putamen vs caudate", "covariate")
        mwu(d.sex == "M", "male vs female", "covariate")
        r = stats.kruskal(*[x[f].dropna() for _, x in d.groupby("origin")])
        rows.append(dict(factor=f, test="brain bank", family="covariate", stat=r.statistic, p=r.pvalue, n=len(d), kind="H"))
        for c, lab in [("age", "age"), ("pmi_h", "PMI"), ("n_Astrocytes", "astrocyte nuclei")]:
            q = d[[f, c]].dropna()
            r = stats.spearmanr(q[f], q[c])
            rows.append(dict(factor=f, test=lab, family="covariate", stat=r[0], p=r[1], n=len(q), kind="rho"))
        for c, lab in list(PROGS.items()) + [(f"f_{s}", f"{s} fraction") for s in STATES]:
            q = d[[f, c]].dropna()
            r = stats.spearmanr(q[f], q[c])
            rows.append(dict(factor=f, test=lab, family="program", stat=r[0], p=r[1], n=len(q), kind="rho"))
    A = pd.DataFrame(rows)
    A["q"] = np.nan
    for fam, x in A.groupby("family"):
        A.loc[x.index, "q"] = multipletests(x.p, method="fdr_bh")[1]
    return A


def sharing(mdata, F, L):
    views = list(mdata.mod)
    G, rows = {}, []
    for v in views:
        a = mdata.mod[v]
        X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
        f = F.loc[a.obs_names]
        for fac in F.columns:
            G[(v, fac)] = pd.Series(gene_factor_cor(X, f[fac].values), index=a.var_names.str.split(":", n=1).str[1])
    for fac in F.columns:
        for i, v1 in enumerate(views):
            for v2 in views[i + 1:]:
                a, b = G[(v1, fac)], G[(v2, fac)]
                sh = a.index.intersection(b.index)
                rho = stats.spearmanr(a[sh], b[sh])[0]
                ta, tb = a[sh].nlargest(TOP).index, b[sh].nlargest(TOP).index
                k = len(ta.intersection(tb))
                p = stats.hypergeom.sf(k - 1, len(sh), TOP, TOP)
                wa = L[(L.view == v1) & (L.factor == fac)].set_index("gene").weight
                wb = L[(L.view == v2) & (L.factor == fac)].set_index("gene").weight
                sw = wa[wa != 0].index.intersection(wb[wb != 0].index)   # genes used by MOFA in both views
                rw = stats.spearmanr(wa[sw], wb[sw])[0] if len(sw) > 20 else np.nan
                rows.append(dict(factor=fac, view1=v1, view2=v2, n_genes=len(sh), rho_gene_cor=rho, top_shared=k,
                                 top_expected=TOP * TOP / len(sh), p_top=p, shared_genes=";".join(sorted(ta.intersection(tb))),
                                 n_shared_hvg=len(sw), rho_weights=rw))
    S = pd.DataFrame(rows)
    GC = pd.concat({k: s for k, s in G.items()}, names=["view", "factor", "gene"]).rename("rho").reset_index()
    return S, GC


def gsea(GC):
    gs = {l.split("\t")[0]: [g for g in l.rstrip("\n").split("\t")[2:] if g] for l in open(HALLMARK)}
    rows = []
    for prog, fac in PROGRAM_FACTORS.items():
        for v, x in GC[GC.factor == fac].groupby("view"):
            rnk = x.set_index("gene").rho.dropna().sort_values(ascending=False)
            r = gp.prerank(rnk=rnk, gene_sets=gs, permutation_num=1000, min_size=10, max_size=500, seed=0,
                           outdir=None, threads=4, verbose=False).res2d
            r["program"], r["factor"], r["view"] = prog, fac, v
            rows.append(r)
    R = pd.concat(rows).rename(columns={"Term": "term", "FDR q-val": "fdr", "Lead_genes": "leading_edge"})
    R["NES"], R["fdr"] = R.NES.astype(float), R.fdr.astype(float)
    R = R[["program", "factor", "view", "term", "NES", "fdr", "leading_edge"]]
    sh = []
    for prog, x in R.groupby("program"):
        W = x.pivot(index="term", columns="view", values="NES")
        for i, v1 in enumerate(W):
            for v2 in W.columns[i + 1:]:
                q = W[[v1, v2]].dropna()
                sh.append(dict(program=prog, view1=v1, view2=v2, n_sets=len(q), rho_nes=stats.spearmanr(q[v1], q[v2])[0]))
    return R, pd.DataFrame(sh)


def refits(u):
    main_F = pd.read_csv(OUT / "factor_scores.csv", index_col=0)
    rows = []
    for d in sorted(OUT.glob("refit_*")):
        if not (d / "mofacell.h5mu").exists():
            continue
        F = pd.read_csv(d / "factor_scores.csv", index_col=0)
        F = F[[c for c in F if c.startswith("Factor")]]
        g = F.join(u[["final_group"]], how="inner")
        g = g[g.final_group.isin(["UPR", "Reactive", "Other"])]
        mdata = md_.read_h5mu(d / "mofacell.h5mu")
        for prog, mf in PROGRAM_FACTORS.items():
            auc = {f: stats.mannwhitneyu(g.loc[g.final_group == prog, f], g.loc[g.final_group != prog, f]).statistic /
                   ((g.final_group == prog).sum() * (g.final_group != prog).sum()) for f in F}
            best = max(auc, key=lambda f: abs(auc[f] - 0.5))
            sign = 1 if auc[best] >= 0.5 else -1
            r = stats.spearmanr(F[best].reindex(main_F.index), main_F[mf], nan_policy="omit")[0] * sign
            gc = {}
            for v in ["Astrocytes", "Microglia"]:
                a = mdata.mod[v]
                X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
                gc[v] = pd.Series(gene_factor_cor(X, sign * F.loc[a.obs_names, best].values),
                                  index=a.var_names.str.split(":", n=1).str[1])
            sh = gc["Astrocytes"].index.intersection(gc["Microglia"].index)
            k = len(gc["Astrocytes"][sh].nlargest(TOP).index.intersection(gc["Microglia"][sh].nlargest(TOP).index))
            rows.append(dict(refit=d.name, program=prog, factor=best, auc=max(auc[best], 1 - auc[best]),
                             rho_with_main=r, astro_micro_top_shared=k,
                             rho_gene_cor=stats.spearmanr(gc["Astrocytes"][sh], gc["Microglia"][sh])[0]))
    return pd.DataFrame(rows)


def main():
    F = pd.read_csv(OUT / "factor_scores.csv", index_col=0)
    F = F[[c for c in F if c.startswith("Factor")]]
    L = pd.read_csv(OUT / "loadings.csv.gz")
    u = unit_table()
    A = associations(F, u)
    A.to_csv(OUT / "factor_associations.csv", index=False)
    mdata = md_.read_h5mu(OUT / "mofacell.h5mu")
    S, GC = sharing(mdata, F, L)
    S.to_csv(OUT / "factor_sharing.csv", index=False)
    GC.to_csv(OUT / "factor_gene_correlations.csv.gz", index=False)
    R, RS = gsea(GC)
    R.to_csv(OUT / "factor_gsea.csv", index=False)
    RS.to_csv(OUT / "factor_gsea_sharing.csv", index=False)
    RF = refits(u)
    RF.to_csv(OUT / "refits.csv", index=False)
    pd.set_option("display.width", 250)
    print(RS.pivot_table(index=["view1", "view2"], columns="program", values="rho_nes").round(2).to_string())
    print(R[R.fdr < 0.05].pivot_table(index="term", columns=["program", "view"], values="NES").round(1).to_string())
    print(RF.round(3).to_string())
    print(A[A.family == "design"].pivot(index="factor", columns="test", values=["stat", "q"]).round(3).to_string())
    print(A[A.family == "covariate"].pivot(index="factor", columns="test", values="q").round(3).to_string())
    print(A[A.family == "program"].pivot(index="factor", columns="test", values="stat").round(2).to_string())
    am = S[(S.view1 == "Astrocytes") & (S.view2 == "Microglia")]
    print(am.drop(columns="shared_genes").round(3).to_string())
    print(S.groupby("factor")[["rho_gene_cor", "top_shared", "rho_weights"]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
