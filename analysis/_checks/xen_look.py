import pandas as pd
c=pd.read_parquet('results/27_spatial_multipanel/cells.parquet')
print(c.shape); print(c.groupby(['cell_class','population']).size().to_string())
print(c[c.population.isin(['Vascular','Lymphocytes','PM','Fibroblasts','Microglia','Astrocytes'])].groupby(['population','subtype']).size().to_string())
print(c.domain.value_counts())
r=pd.read_csv('results/27_spatial_multipanel/replicates.csv'); print(r.head(), r.shape)
m=pd.read_csv('results/08_composition/composition_clr_mwu_bh.csv'); print(m.head(), m.shape); print(m.iloc[:,:3].drop_duplicates().head(60).to_string())
