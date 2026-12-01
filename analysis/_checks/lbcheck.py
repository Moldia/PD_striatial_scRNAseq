import sys; sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
import pandas as pd
from scipy import stats
from common import load_metadata, load_cell_obs
m=load_metadata(); m.index=m.index.astype(str)
cols=[c for c in m.columns if c.startswith("lb_density")]
print(cols)
x=m[m[cols].notna().any(axis=1)]
print("any lb_density:", len(x), x.condition.value_counts().to_dict())
for c in cols: print(c, m[c].notna().sum(), m.loc[m[c].notna(),"condition"].value_counts().to_dict())
o=load_cell_obs()
n=o.groupby(["Subject","Region"]).size().unstack().fillna(0)
for c,r in [("lb_density_pu","Putamen"),("lb_density_cn","Caudate"),("lb_density","Putamen"),("lb_density","Caudate")]:
    if c not in m: continue
    ids=[s for s in m.index[m[c].notna()] if s in n.index and n.loc[s,r]>=50]
    print(c, r, len(ids), m.loc[ids,"condition"].value_counts().to_dict())
print(m.groupby("condition").age.describe())
print(stats.mannwhitneyu(m.age[m.condition=="PD"].dropna(), m.age[m.condition=="Control"].dropna()))
