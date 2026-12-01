"""Reviewer 1, comment 6: can subpopulations learnt from snRNA-seq on the panel genes be recovered in the Xenium data?

Per population (astrocytes, microglia), using the genes shared by snRNA-seq and the Xenium panel:
 - snRNA-seq: the stored log-expression (adata.X, on which the subpopulations were defined); Xenium: per-cell
   normalisation on the panel genes (1e4) + log1p. Each gene is then standardised within its own modality (removes the platform-specific scale of each gene; the earlier transfer without this step assigned
   almost all Xenium microglia to DAM).
 1. Classifier transfer: multinomial logistic regression trained on all snRNA-seq nuclei of the population
    (<= 3,000 per class, balanced class weights), applied to every Xenium cell of the same population.
 2. Integration + label transfer: snRNA-seq nuclei and Xenium cells (<= 60,000, sampled per Xenium sample) in a joint
    PCA (30 components) corrected with Harmony for modality only (correcting for sample would remove the donor-level
    states); each Xenium cell takes the label with the highest share among its 30 nearest snRNA-seq neighbours relative
    to that label's frequency in the snRNA-seq reference (so abundant classes such as A0 do not win every vote).
Evaluation against the independent Xenium annotation (cell_subtype; ARP -> ARPs, WMA -> WMAs, MH-HSP -> MH_HSP):
per-cell balanced accuracy and per-class F1 (chance = 1 / number of classes), confusion matrices, and per sample x region
fractions (transferred vs Xenium-annotated; transferred vs snRNA-seq in the same donor x region).
Outputs results/26_panel_sufficiency/xenium_*.csv
"""
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import harmonypy
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import f1_score, balanced_accuracy_score, confusion_matrix
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

GLIA = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/complete_glia_with_patient_groups.h5ad"
XEN = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_for_sample_representation.h5ad"
OUT = RESULTS / "26_panel_sufficiency"; OUT.mkdir(parents=True, exist_ok=True)
POPS = ["Astrocytes", "Microglia"]
XMAP = {"ARP": "ARPs", "WMA": "WMAs", "MH-HSP": "MH_HSP"}
CAP_TRAIN, N_XEN_INT, K, SEED = 3000, 60000, 30, 0


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def norm_z(m):
    m = sp.csr_matrix(m, dtype=np.float32)
    s = np.asarray(m.sum(1)).ravel(); s[s == 0] = 1
    m = sp.csr_matrix(m.multiply((1e4 / s)[:, None])); m.data = np.log1p(m.data)
    x = m.toarray()
    return (x - x.mean(0)) / (x.std(0) + 1e-6)


def evaluate(method, pop, truth, pred, xsample, classes, rows, cms, fr_rows, snfreq):
    ok = np.isin(truth, classes)
    t, p = truth[ok], pred[ok]
    f1 = f1_score(t, p, labels=classes, average=None)
    rows.append(dict(population=pop, method=method, n_cells=ok.sum(), balanced_acc=balanced_accuracy_score(t, p),
                     chance=1 / len(classes), macro_f1=f1.mean(), **{f"f1_{c}": v for c, v in zip(classes, f1)}))
    cm = pd.DataFrame(confusion_matrix(t, p, labels=classes, normalize="true"), index=classes, columns=classes)
    cm["population"], cm["method"] = pop, method
    cms.append(cm.rename_axis("xenium_annotation").reset_index())
    tf = pd.crosstab(xsample, truth, normalize="index").reindex(columns=classes, fill_value=0)
    pf = pd.crosstab(xsample, pred, normalize="index").reindex(index=tf.index, columns=classes, fill_value=0)
    for c in classes:
        rho, pv = stats.spearmanr(tf[c], pf[c])
        r2 = dict(population=pop, method=method, subpopulation=c, n_samples=len(tf), rho_vs_xenium_annotation=rho, p_vs_xenium=pv)
        s = snfreq.reindex(index=pf.index)[c] if c in snfreq else None
        if s is not None and s.notna().sum() >= 5:
            okk = s.notna()
            r2.update(rho_vs_snrna=stats.spearmanr(pf[c][okk], s[okk])[0], p_vs_snrna=stats.spearmanr(pf[c][okk], s[okk])[1],
                      rho_xenium_annotation_vs_snrna=stats.spearmanr(tf[c][okk], s[okk])[0], n_matched=int(okk.sum()))
        fr_rows.append(r2)
    out = pd.concat({"xenium_annotation": tf, "transferred": pf}, axis=1)
    out.columns = [f"{a}|{b}" for a, b in out.columns]
    out["population"], out["method"] = pop, method
    return out.reset_index(names="sample_region")


def main():
    rng = np.random.default_rng(SEED)
    a = ad.read_h5ad(GLIA)
    x = ad.read_h5ad(XEN)
    x.var_names_make_unique()
    genes = [g for g in x.var_names if g in set(a.var_names)]
    log(f"shared genes: {len(genes)}; Xenium regions: {x.obs.region.unique().tolist()}")
    rows, cms, fr_rows, fr_tabs, cells = [], [], [], [], []
    for pop in POPS:
        b = a[a.obs.population == pop, genes]
        vc = b.obs.subpopulations.value_counts()
        b = b[b.obs.subpopulations.isin(vc[vc >= 30].index)]
        y = b.obs.subpopulations.astype(str).to_numpy()
        Xs = sp.csr_matrix(b.X, dtype=np.float32).toarray()      # stored snRNA-seq log-expression (adata.X), as annotated
        Xs = (Xs - Xs.mean(0)) / (Xs.std(0) + 1e-6)
        sn_sample = (b.obs.Subject.astype(str) + "_" + b.obs.Region.astype(str).str[0].str.upper()).to_numpy()   # P / C as in Xenium
        snfreq = pd.crosstab(sn_sample, y, normalize="index")
        xp = x[x.obs.level_2 == pop, genes]
        truth = xp.obs.cell_subtype.astype(str).replace(XMAP).to_numpy()
        xs_sample = (xp.obs["sample"].astype(str) + "_" + xp.obs.region.astype(str).str[0].str.upper()).to_numpy()
        Xx = norm_z(xp.layers["raw"])
        classes = sorted(set(y) & set(truth))
        log(f"{pop}: snRNA {len(y)} nuclei {sorted(set(y))}; Xenium {len(truth)} cells {sorted(set(truth))}; shared classes {classes}")
        # 1. classifier transfer
        tr = np.concatenate([rng.choice(np.where(y == c)[0], min(CAP_TRAIN, (y == c).sum()), replace=False) for c in sorted(set(y))])
        clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.1).fit(Xs[tr], y[tr])
        pred_clf = clf.predict(Xx)
        fr_tabs.append(evaluate("classifier", pop, truth, pred_clf, xs_sample, classes, rows, cms, fr_rows, snfreq))
        log(f"  classifier: bal.acc {rows[-1]['balanced_acc']:.3f} (chance {rows[-1]['chance']:.3f})")
        # 2. integration + kNN label transfer
        xi = np.concatenate([rng.choice(np.where(xs_sample == s)[0], min((xs_sample == s).sum(), N_XEN_INT // len(set(xs_sample))), replace=False)
                             for s in sorted(set(xs_sample))])
        J = np.vstack([Xs, Xx[xi]])
        meta = pd.DataFrame({"modality": ["snRNA"] * len(y) + ["Xenium"] * len(xi),
                             "sample": list(sn_sample) + list(xs_sample[xi])})
        pcs = PCA(30, random_state=SEED).fit_transform(J)
        H = np.asarray(harmonypy.run_harmony(pcs, meta, ["modality"], random_state=SEED).Z_corr)   # modality only: donor differences are biology
        H = H.T if H.shape[0] != len(meta) else H
        nn = NearestNeighbors(n_neighbors=K).fit(H[: len(y)])
        _, ind = nn.kneighbors(H[len(y):])
        cls = np.array(sorted(set(y))); prior = pd.Series(y).value_counts(normalize=True).reindex(cls).to_numpy()
        votes = np.stack([(y[ind] == c).mean(1) for c in cls], 1) / prior      # neighbour votes relative to class frequency
        pred_knn = cls[votes.argmax(1)]
        fr_tabs.append(evaluate("integration_knn", pop, truth[xi], pred_knn, xs_sample[xi], classes, rows, cms, fr_rows, snfreq))
        log(f"  integration + kNN: bal.acc {rows[-1]['balanced_acc']:.3f}")
        cells.append(pd.DataFrame(dict(population=pop, sample_region=xs_sample[xi], xenium_annotation=truth[xi],
                                       classifier=pred_clf[xi], integration_knn=pred_knn)))
    pd.DataFrame(rows).to_csv(OUT / "xenium_transfer_metrics.csv", index=False)
    pd.concat(cms).to_csv(OUT / "xenium_transfer_confusion.csv", index=False)
    pd.DataFrame(fr_rows).to_csv(OUT / "xenium_transfer_frequency.csv", index=False)
    pd.concat(fr_tabs).to_csv(OUT / "xenium_transfer_sample_fractions.csv", index=False)
    pd.concat(cells).to_csv(OUT / "xenium_transfer_cells.csv.gz", index=False)
    print(pd.DataFrame(rows).round(3).to_string(), flush=True)
    print(pd.DataFrame(fr_rows).round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
