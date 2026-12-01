"""Reviewer 1, comment 6: is the 366-gene Xenium panel enough to resolve the glial subpopulations? (snRNA-seq side)

Replaces the earlier all-glia, donor-grouped restriction experiment (sc_exploration/6_*), whose all-gene ceiling was
uninformative for astrocytes. Expression: the stored log-expression matrix (adata.X) on which the subpopulations and
modules were defined; the 'counts' layer differs from it beyond normalisation (see CHANGELOG 2026-10-16) and gives much
weaker separation of the annotated states. Per population (astrocytes, microglia):
 A. Subpopulation classifiers (standardised log-expression, multinomial logistic regression, balanced class
    weights, <= 1,500 training cells per class per fold) on (i) all genes detected in >= 1% of the population's nuclei,
    (ii) the Xenium panel genes, (iii) 20 random gene sets of the panel's size matched for mean expression (20 bins).
    Two 5-fold cross-validation schemes: nuclei held out at random (stratified; can the genes separate the states?)
    and donors held out (stratified group k-fold; do they generalise to new donors?).
 B. Frequency recovery: out-of-fold predictions (donors held out) summarised per donor x region sample and compared
    with the annotated fractions (Spearman), panel vs all genes.
 C. Program modules and markers: astrocytic UPR (m1) / Reactive (m22) and microglial UPR (m9) / Reactive (m5) scores
    from all module genes vs only module genes on the panel (cell and sample correlation; AUROC for AR1, AR2, MH_HSP,
    M1); top-50 Wilcoxon markers per subpopulation on the panel.
Outputs results/26_panel_sufficiency/snrna_*.csv
"""
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.metrics import f1_score, balanced_accuracy_score, roc_auc_score
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

GLIA = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
PANEL = Path(__file__).resolve().parents[2] / "results/xenium_panel_sufficiency/common_genes.csv"
MOD = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/modules_sc")
OUT = RESULTS / "26_panel_sufficiency"; OUT.mkdir(parents=True, exist_ok=True)
POPS = ["Astrocytes", "Microglia"]
MODULES = {"Astrocytes": {"UPR m1": ("astrocytes", 1, "AR1"), "Reactive m22": ("astrocytes", 22, "AR2")},
           "Microglia": {"UPR m9": ("microglia", 9, "MH_HSP"), "Reactive m5": ("microglia", 5, "M1")}}
N_RANDOM, CAP, MIN_CLASS, SEED = 20, 1500, 30, 0


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def lognorm(m):
    m = sp.csr_matrix(m, dtype=np.float32)
    s = np.asarray(m.sum(1)).ravel(); s[s == 0] = 1
    m = sp.csr_matrix(m.multiply((1e4 / s)[:, None])); m.data = np.log1p(m.data)
    return m


def cap(idx, y, rng):
    out = []
    for c in np.unique(y[idx]):
        ci = idx[y[idx] == c]
        out.append(rng.choice(ci, CAP, replace=False) if len(ci) > CAP else ci)
    return np.concatenate(out)


def cv_predict(X, y, groups, scheme, rng):
    split = (StratifiedKFold(5, shuffle=True, random_state=SEED).split(X, y) if scheme == "cells"
             else StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(X, y, groups))
    pred = np.empty(len(y), dtype=object)
    for tr, te in split:
        tr = cap(tr, y, rng)
        dense = not sp.issparse(X)
        scl = StandardScaler(with_mean=dense).fit(X[tr])
        clf = LogisticRegression(max_iter=1000, class_weight="balanced", C=0.1)
        clf.fit(scl.transform(X[tr]), y[tr])
        pred[te] = clf.predict(scl.transform(X[te]))
    return pred.astype(str)


def main():
    rng = np.random.default_rng(SEED)
    panel = set(pd.read_csv(PANEL)["gene"])
    a = ad.read_h5ad(GLIA)
    clf_rows, freq_rows, mod_rows, mk_rows, oof = [], [], [], [], []
    for pop in POPS:
        b = a[a.obs.population == pop].copy()
        vc = b.obs.subpopulations.value_counts()
        b = b[b.obs.subpopulations.isin(vc[vc >= MIN_CLASS].index)].copy()
        y = b.obs.subpopulations.astype(str).to_numpy()
        donors = b.obs.Subject.astype(str).to_numpy()
        sample = (b.obs.Subject.astype(str) + "_" + b.obs.Region.astype(str)).to_numpy()
        counts = sp.csr_matrix(b.layers["counts"])
        Xlog = sp.csr_matrix(b.X, dtype=np.float32)              # stored expression the subpopulations were defined on
        det = np.asarray((Xlog > 0).mean(0)).ravel()
        genes = np.array(b.var_names)
        keep = det >= 0.01
        Xall = Xlog
        mean = np.asarray(Xall.mean(0)).ravel()
        p_idx = np.where(np.isin(genes, list(panel)))[0]
        log(f"{pop}: {b.n_obs} nuclei, classes {dict(vc[vc >= MIN_CLASS])}, panel genes present {len(p_idx)}")
        bins = pd.qcut(pd.Series(mean[keep]).rank(method="first"), 20, labels=False).to_numpy()
        kept_idx = np.where(keep)[0]
        bin_of = dict(zip(kept_idx, bins))
        pool = {k: [i for i in kept_idx if bin_of[i] == k and genes[i] not in panel] for k in range(20)}
        pbins = pd.Series([bin_of.get(i, 0) for i in p_idx]).value_counts()
        sets = {"all genes": kept_idx, "Xenium panel": p_idx}
        for r in range(N_RANDOM):
            sets[f"random {r + 1}"] = np.concatenate([rng.choice(pool[k], n, replace=False) for k, n in pbins.items()])
        for name, gi in sets.items():
            X = Xall[:, gi] if name == "all genes" else Xall[:, gi].toarray()
            for scheme in ["cells", "donors"]:
                t0 = time.time()
                pred = cv_predict(X, y, donors, scheme, rng)
                f1 = f1_score(y, pred, labels=sorted(set(y)), average=None)
                clf_rows.append(dict(population=pop, gene_set=name, kind=name.split(" ")[0] if name.startswith("random") else name,
                                     scheme=scheme, n_genes=len(gi), macro_f1=f1.mean(), balanced_acc=balanced_accuracy_score(y, pred),
                                     **{f"f1_{c}": v for c, v in zip(sorted(set(y)), f1)}))
                if not name.startswith("random"):
                    oof.append(pd.DataFrame(dict(population=pop, gene_set=name, scheme=scheme, sample=sample, true=y, pred=pred)))
                    if scheme == "donors":
                        tf = pd.crosstab(sample, y, normalize="index"); pf = pd.crosstab(sample, pred, normalize="index").reindex(index=tf.index, columns=tf.columns, fill_value=0)
                        for c in tf.columns:
                            rho, p = stats.spearmanr(tf[c], pf[c])
                            freq_rows.append(dict(population=pop, gene_set=name, subpopulation=c, n_samples=len(tf), spearman=rho, p=p,
                                                  mean_true=tf[c].mean(), mean_pred=pf[c].mean()))
                log(f"  {name:13s} {scheme:6s} macroF1 {clf_rows[-1]['macro_f1']:.3f} ({time.time() - t0:.0f}s)")
        # C. modules: scanpy score_genes (as in step 02) with all module genes vs only module genes on the panel
        m_ad = ad.AnnData(Xall[:, kept_idx], var=pd.DataFrame(index=genes[kept_idx]))
        for lab, (sub, n, target) in MODULES[pop].items():
            mg = [g for g in pd.read_csv(MOD / sub / f"module{n}.csv")["Gene"] if g in set(genes[kept_idx])]
            mp = [g for g in mg if g in panel]
            sc.tl.score_genes(m_ad, mg, ctrl_size=50, score_name="full", random_state=SEED)
            sc.tl.score_genes(m_ad, mp, ctrl_size=50, score_name="panel", random_state=SEED)
            full, pan = m_ad.obs.full.to_numpy(), m_ad.obs.panel.to_numpy()
            tgt = (y == target).astype(int)
            sdf = pd.DataFrame(dict(sample=sample, full=full, panel=pan)).groupby("sample").mean()
            mod_rows.append(dict(population=pop, module=lab, target=target, n_genes=len(mg), n_in_panel=len(mp),
                                 rho_cells=stats.spearmanr(full, pan)[0], rho_samples=stats.spearmanr(sdf.full, sdf.panel)[0],
                                 auroc_full=roc_auc_score(tgt, full), auroc_panel=roc_auc_score(tgt, pan)))
            log(f"  module {lab}: {mod_rows[-1]}")
        # markers
        sub_idx = np.concatenate([rng.choice(np.where(y == c)[0], min(2000, (y == c).sum()), replace=False) for c in sorted(set(y))])
        m = ad.AnnData(Xall[sub_idx][:, kept_idx], obs=pd.DataFrame({"g": y[sub_idx]}, dtype="category"),
                       var=pd.DataFrame(index=genes[kept_idx]))
        sc.tl.rank_genes_groups(m, "g", method="wilcoxon", n_genes=200)
        for c in sorted(set(y)):
            r = sc.get.rank_genes_groups_df(m, c)
            top = r[(r.logfoldchanges > 0.5) & (r.pvals_adj < 0.05)].head(50).names.tolist()
            mk_rows.append(dict(population=pop, subpopulation=c, n_markers=len(top), n_in_panel=sum(g in panel for g in top),
                                frac_in_panel=np.mean([g in panel for g in top]) if top else np.nan,
                                expected_frac=len(p_idx) / len(kept_idx), markers_in_panel=";".join(g for g in top if g in panel)))
    pd.DataFrame(clf_rows).to_csv(OUT / "snrna_classifier_cv.csv", index=False)
    pd.DataFrame(freq_rows).to_csv(OUT / "snrna_frequency_recovery.csv", index=False)
    pd.DataFrame(mod_rows).to_csv(OUT / "snrna_module_scores_panel.csv", index=False)
    pd.DataFrame(mk_rows).to_csv(OUT / "snrna_marker_coverage.csv", index=False)
    pd.concat(oof).to_csv(OUT / "snrna_oof_predictions.csv.gz", index=False)
    C = pd.DataFrame(clf_rows)
    print(C.groupby(["population", "scheme", "kind"]).macro_f1.agg(["mean", "min", "max"]).round(3).to_string(), flush=True)
    print(pd.DataFrame(freq_rows).round(3).to_string(), flush=True)
    print(pd.DataFrame(mk_rows).drop(columns="markers_in_panel").round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
