import pandas as pd, anndata as ad
D='/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/'
o=pd.read_csv(D+'Glia_OBS_1125_v2.csv',index_col=0)
print(o.shape); print(list(o.columns))
for c in ['population','subpopulations','Region','Disease','Condition','Subject']:
    if c in o: print(c, o[c].nunique(), o[c].value_counts().head(40).to_dict())
a=ad.read_h5ad(D+'complete_glia_with_patient_groups.h5ad',backed='r')
print(a.shape, list(a.obs.columns)); print(list(a.layers.keys()), a.raw is not None)
for f in ['adata_all_combined_filt_liana_final.h5ad']:
    b=ad.read_h5ad(D+f,backed='r'); print(f,b.shape,list(b.obs.columns)[:40],list(b.layers.keys()))
    for c in b.obs.columns:
        if b.obs[c].dtype.name=='category' and b.obs[c].nunique()<40: print(c,b.obs[c].value_counts().to_dict())
