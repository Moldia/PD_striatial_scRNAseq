"""External validation (R1.12, R2.4) — build each public PD dataset, find astrocytes/microglia, score UPR/Reactive modules.

Usage: python 06a_external_build_and_score.py <dataset>
datasets: xu2023_putamen | zhu2024_pfc | wang2024_sn | smajic2022_midbrain | kamath2022_sn | martirosyan2024_sn | fullard2024_multiregion

Same module gene lists and `sc.tl.score_genes` call as the striatal data (script 02) and the multiregion notebook.
Cell types: author labels when provided (Smajic, Martirosyan, Fullard), otherwise Leiden clusters labelled by canonical
marker scores (astro: AQP4/GJA1/SLC1A2/GFAP/ALDH1L1/SLC1A3; micro: P2RY12/CX3CR1/CSF1R/DOCK8/C3/TMEM119).
Output: results/06_external/<dataset>/cell_scores.parquet (+ celltype_qc.csv).
"""
import sys
import gzip
import tarfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, MODULES, MODULES_SC, DATA

X = DATA / "external_validation"
TMP = X / "_extracted"
MARKERS = {"Astrocytes": ["AQP4", "GJA1", "SLC1A2", "GFAP", "ALDH1L1", "SLC1A3"],
           "Microglia": ["P2RY12", "CX3CR1", "CSF1R", "DOCK8", "C3", "TMEM119"],
           "Oligodendrocytes": ["MBP", "PLP1", "MOBP", "ST18", "MOG"],
           "OPCs": ["PDGFRA", "VCAN", "PTPRZ1", "OLIG1"],
           "Neurons": ["RBFOX3", "SNAP25", "SYT1", "GAD1", "SLC17A7"],
           "Vascular": ["CLDN5", "FLT1", "PDGFRB", "RGS5"]}


def soft(acc):
    rows, cur = [], None
    for l in gzip.open(X / acc / f"{acc}_family.soft.gz", "rt"):
        if l.startswith("^SAMPLE"):
            cur = {"gsm": l.split("=")[1].strip()}; rows.append(cur)
        elif cur is not None and l.startswith("!Sample_title"):
            cur["title"] = l.split("=", 1)[1].strip()
        elif cur is not None and l.startswith("!Sample_organism_ch1"):
            cur["organism"] = l.split("=", 1)[1].strip()
        elif cur is not None and l.startswith("!Sample_characteristics_ch1"):
            kv = l.split("=", 1)[1].strip().split(":", 1)
            if len(kv) == 2:
                cur[kv[0].strip()] = kv[1].strip()
    return pd.DataFrame(rows)


def read_10x_prefixed(folder, prefix):
    """10x triplet stored as <prefix>_barcodes/features|genes/matrix files."""
    d = TMP / prefix
    d.mkdir(parents=True, exist_ok=True)
    for f in folder.glob(prefix + "_*"):
        name = f.name[len(prefix) + 1:]
        name = name.replace("genes.tsv", "features.tsv") if "genes.tsv" in name else name
        tgt = d / name
        if not tgt.exists():
            tgt.symlink_to(f)
    return sc.read_10x_mtx(d, var_names="gene_symbols", make_unique=True)


# ------------------------------------------------------------------ loaders (return counts AnnData + obs)
def load_xu2023_putamen():
    acc = "GSE161045"; raw = TMP / acc
    if not raw.exists():
        raw.mkdir(parents=True); tarfile.open(X / acc / f"{acc}_RAW.tar").extractall(raw)
    s = soft(acc)
    ads = []
    for _, r in s.iterrows():
        prefix = next(raw.glob(r.gsm + "_*_matrix.mtx.gz")).name.replace("_matrix.mtx.gz", "")
        a = read_10x_prefixed(raw, prefix)
        a.obs["donor"] = r.title; a.obs["region"] = "putamen"
        a.obs["condition"] = {"control": "Control", "PD": "PD", "AD": "AD"}.get(r.diagnosis, r.diagnosis)
        ads.append(a)
    return ad.concat(ads, index_unique="-", merge="same")


def load_zhu2024_pfc():
    acc = "GSE202210"; raw = TMP / acc
    if not raw.exists():
        raw.mkdir(parents=True); tarfile.open(X / acc / f"{acc}_RAW.tar").extractall(raw)
    s = soft(acc)
    ads = []
    for _, r in s.iterrows():
        prefix = next(raw.glob(r.gsm + "_*_matrix.mtx.gz")).name.replace("_matrix.mtx.gz", "")
        a = read_10x_prefixed(raw, prefix)
        a.obs["donor"] = r.title; a.obs["region"] = "prefrontal cortex"
        a.obs["condition"] = "PD" if "PD" in r.diagnosis or "Parkinson" in r.diagnosis else "Control"
        ads.append(a)
    return ad.concat(ads, index_unique="-", merge="same")


def load_wang2024_sn():
    acc = "GSE184950"; raw = TMP / acc
    s = soft(acc)
    if not raw.exists():
        raw.mkdir(parents=True); tarfile.open(X / acc / f"{acc}_RAW.tar").extractall(raw)
        for t in raw.glob("*.tar.gz"):
            dd = raw / t.name.replace(".tar.gz", ""); dd.mkdir(exist_ok=True)
            tarfile.open(t).extractall(dd)
    ads = []
    for _, r in s.iterrows():
        dd = next(p for p in raw.glob(r.gsm + "_*") if p.is_dir())
        mdir = next(p for p in dd.rglob("matrix.mtx.gz")).parent
        a = sc.read_10x_mtx(mdir, var_names="gene_symbols", make_unique=True)
        a.obs["donor"] = r.get("brain bank donor id", r.title); a.obs["region"] = "substantia nigra"
        ds = r.get("disease state", "")
        a.obs["condition"] = "Control" if "Control" in ds else ("PD" if "Parkinson" in ds else ds)
        a.obs["disease_detail"] = ds
        ads.append(a)
    return ad.concat(ads, index_unique="-", merge="same")


def load_smajic2022_midbrain():
    acc = "GSE157783"
    def tsv(name):
        t = tarfile.open(X / acc / f"{acc}_IPDCO_hg_midbrain_{name}.tar.gz")
        return t.extractfile(t.getmembers()[0])
    cells = pd.read_csv(tsv("cell"), sep="\t")
    ens = pd.read_csv(tsv("genes"), sep="\t")["gene"].astype(str).values      # Ensembl IDs, row order of UMI table
    # Ensembl -> symbol from a 10x features file (Xu 2023, GRCh38)
    fx = next((TMP / "GSE161045").glob("*features.tsv.gz"))
    f2s = pd.read_csv(fx, sep="\t", header=None); f2s[0] = f2s[0].str.split(".").str[0]  # drop Ensembl version
    f2s = f2s.drop_duplicates(0).set_index(0)[1]
    chunks, cols = [], None
    for ch in pd.read_csv(tsv("UMI"), sep="\t", chunksize=2000):            # header = cells, rows = genes (no index)
        cols = ch.columns
        chunks.append(sp.csr_matrix(ch.values.astype(np.float32)))
    M = sp.vstack(chunks).T.tocsr()            # cells x genes
    a = ad.AnnData(M, obs=pd.DataFrame(index=cols.astype(str)))
    a.var_names = [f2s.get(e, e) for e in ens[:M.shape[1]]]
    a.var_names_make_unique()
    cells = cells.set_index("barcode").reindex(a.obs_names)
    a.obs["donor"] = cells["patient"].astype(str).values
    a.obs["given_celltype"] = cells["cell_ontology"].astype(str).values
    a.obs["region"] = "midbrain"
    a.obs["condition"] = np.where(a.obs["donor"].str.upper().str.startswith(("PD", "IPD")), "PD", "Control")
    return a


def load_kamath2022_sn():
    acc = "GSE178265"
    s = soft(acc); s = s[s.organism == "Homo sapiens"]
    keep_s = s[(s["facs classification"] == "Negative")]          # DAPI/unsorted nuclei (glia-containing)
    meta = keep_s.set_index("title")
    bcd = pd.read_csv(X / acc / f"{acc}_Homo_bcd.tsv.gz", header=None)[0]
    feats = pd.read_csv(X / acc / f"{acc}_Homo_features.tsv.gz", header=None, sep="\t")[0].astype(str).values
    samp = bcd.str.split("_").str[0]
    keep = np.where(samp.isin(meta.index))[0]
    remap = -np.ones(len(bcd), dtype=np.int64); remap[keep] = np.arange(len(keep))
    rows, cols, vals = [], [], []
    import pyarrow.csv as pacsv
    opts = pacsv.ReadOptions(skip_rows=2, column_names=["g", "c", "v"], block_size=1 << 28)
    reader = pacsv.open_csv(X / acc / f"{acc}_Homo_matrix.mtx.gz", read_options=opts,
                            parse_options=pacsv.ParseOptions(delimiter=" "))
    for batch in reader:
        g = batch.column("g").to_numpy() - 1; c = batch.column("c").to_numpy() - 1; v = batch.column("v").to_numpy()
        nc = remap[c]; m = nc >= 0
        rows.append(nc[m].astype(np.int32)); cols.append(g[m].astype(np.int32)); vals.append(v[m].astype(np.float32))
    M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(len(keep), len(feats)))
    a = ad.AnnData(M, obs=pd.DataFrame(index=bcd.values[keep]))
    a.var_names = feats; a.var_names_make_unique()
    st = samp.values[keep]
    a.obs["sample"] = st
    a.obs["region"] = meta.loc[st, "tissue"].values
    a.obs["condition"] = np.where(meta.loc[st, "disease"].values == "Ctrl", "Control", "PD")
    a.obs["disease_detail"] = meta.loc[st, "status"].values
    a.obs["donor"] = pd.Series(st).str.extract(r"(?:CN|SN|rSNxi|SNxi)?(\d{3,5})")[0].fillna(pd.Series(st)).values
    return a


def load_martirosyan2024_sn():
    a = sc.read_h5ad(DATA / "published_datasets" / "adata_martirosyan.h5ad")
    a.obs["donor"] = a.obs["Sample ID"].astype(str)
    a.obs["given_celltype"] = a.obs["cell_type"].astype(str).map({"Astro": "Astrocytes", "Micro": "Microglia"}).fillna("other")
    dx = a.obs["Clinical diagnosis"].astype(str)
    a.obs["condition"] = np.where(dx.str.contains("Parkinson|PD", case=False), "PD", "Control")
    a.obs["region"] = "substantia nigra"
    return a


# ------------------------------------------------------------------ processing
def annotate_by_markers(a):
    b = a.copy()
    sc.pp.filter_cells(b, min_genes=200)
    b.var["mt"] = b.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(b, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    b = b[b.obs.pct_counts_mt < 10].copy()
    sc.pp.normalize_total(b, target_sum=1e4); sc.pp.log1p(b)
    sc.pp.highly_variable_genes(b, n_top_genes=3000, batch_key=None)
    sc.pp.pca(b, n_comps=30, mask_var="highly_variable")
    sc.pp.neighbors(b, n_neighbors=15); sc.tl.leiden(b, resolution=1.0, key_added="leiden", flavor="igraph", n_iterations=2)
    for ct, genes in MARKERS.items():
        sc.tl.score_genes(b, [g for g in genes if g in b.var_names], score_name=f"mk_{ct}")
    mk = b.obs.groupby("leiden")[[f"mk_{c}" for c in MARKERS]].mean()
    lab = mk.idxmax(axis=1).str.replace("mk_", "")
    b.obs["given_celltype"] = b.obs["leiden"].map(lab).astype(str)
    mk.assign(label=lab).to_csv(OUTD / "celltype_qc.csv")
    return b


def score(b):
    out = []
    for ct, mods in MODULES.items():
        sub = b[b.obs["given_celltype"] == ct].copy()
        if sub.n_obs < 50:
            continue
        sub_dir = "astrocytes" if ct == "Astrocytes" else "microglia"
        todo = {"upr": mods["upr"], "reactive": mods["reactive"]}
        if ct == "Astrocytes":
            todo["reactive_m22"] = 22
        for name, num in todo.items():
            genes = pd.read_csv(MODULES_SC / sub_dir / f"module{num}.csv")["Gene"].tolist()
            present = [g for g in genes if g in sub.var_names]
            sc.tl.score_genes(sub, present, score_name=f"score_{name}", random_state=0)
            out.append(("_genes", ct, name, len(genes), len(present)))
        df = sub.obs[["donor", "region", "condition", "given_celltype"] + [c for c in sub.obs if c.startswith("score_")]
                     + [c for c in ["disease_detail", "sample"] if c in sub.obs]].copy()
        df["dataset"] = DATASET
        out.append(df)
    cells = pd.concat([o for o in out if isinstance(o, pd.DataFrame)])
    genes = pd.DataFrame([o[1:] for o in out if isinstance(o, tuple)], columns=["celltype", "score", "n_genes", "n_present"])
    return cells, genes


if __name__ == "__main__":
    DATASET = sys.argv[1]
    OUTD = RESULTS / "06_external" / DATASET
    OUTD.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    if DATASET == "fullard2024_multiregion":
        rows = []
        for ct, f, cols in [("Astrocytes", "astro_with_modules.h5ad", {"upr_m1_score": "score_upr", "reactive_m3_score": "score_reactive"}),
                            ("Microglia", "micro_with_modules.h5ad", {"upr_m9_score": "score_upr", "reactive_m5_score": "score_reactive"})]:
            o = ad.read_h5ad(DATA / "multiregion_sc" / f, backed="r").obs
            extra = [c for c in ["n_counts", "n_genes", "PMI", "RIN", "Brain_bank", "sex", "path_braak_lb"] if c in o]
            df = o[["donor_id", "tissue", "disease"] + list(cols) + extra].rename(
                columns={"donor_id": "donor", "tissue": "region", **cols})
            df["condition"] = np.where(df["disease"].astype(str) == "normal", "Control", "PD")
            df["given_celltype"] = ct; df["dataset"] = DATASET
            rows.append(df.drop(columns="disease"))
        cells = pd.concat(rows)
        genes = pd.DataFrame({"note": ["scores computed in analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb (same modules)"]})
    else:
        a = globals()[f"load_{DATASET}"]()
        print(DATASET, a.shape, a.obs.condition.value_counts().to_dict(), flush=True)
        if "given_celltype" in a.obs:
            b = a.copy()
            if float(b.X[:1000].max()) > 50:          # raw counts -> normalise
                sc.pp.normalize_total(b, target_sum=1e4); sc.pp.log1p(b)
        else:
            b = annotate_by_markers(a)
        print(b.obs["given_celltype"].value_counts().to_dict(), flush=True)
        cells, genes = score(b)
    for c in cells.columns:
        if str(cells[c].dtype) == "category":
            cells[c] = cells[c].astype(str)
    cells.to_parquet(OUTD / "cell_scores.parquet")
    genes.to_csv(OUTD / "module_gene_overlap.csv", index=False)
    print(cells.groupby(["given_celltype", "condition"]).donor.nunique().to_string(), flush=True)
