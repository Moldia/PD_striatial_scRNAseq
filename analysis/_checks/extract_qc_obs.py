import h5py, numpy as np, pandas as pd
D = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/"
def col(o, k):
    x = o[k]
    if isinstance(x, h5py.Group):  # categorical
        cats = x["categories"][()]; codes = x["codes"][()]
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in cats], dtype=object)
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
    v = x[()]
    return np.array([c.decode() for c in v], dtype=object) if v.dtype.kind in "OS" else v
for f in ["adata_all_combined_final", "adata_all_combined"]:
    o = h5py.File(D + f + ".h5ad", "r")["obs"]
    df = pd.DataFrame({k: col(o, k) for k in o.keys() if k != "_index"}, index=col(o, o.attrs["_index"]))
    df.to_csv(f"scratch/{f}_obs.csv.gz")
    print("==", f, df.shape, flush=True)
    print(df.describe().T.to_string(), flush=True)
    for k in ["Type_artifact", "NeuN", "Class", "Pool", "Region", "Condition"]:
        print(df[k].value_counts(dropna=False).head(12).to_dict(), flush=True)
    print("subjects", df.Subject.nunique(), "samples", df["sample"].nunique(), flush=True)
