import sys; sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
import pandas as pd
from scipy import stats
from common import anon
U=pd.read_csv('results/03_classification/unit_classification_all_schemes.csv',index_col=0)
u=U[U.final_group=='UPR'][['Subject','Region','Condition','f_AR1','n_Astrocytes','S0_original','flag_incidental_lbd_control','age','sex']]
u.insert(0,'code',u.Subject.map(anon)); print(u.sort_values(['Condition','code']).to_string())
d=U.groupby('Subject').agg(cond=('Condition','first'),upr=('final_group',lambda s:(s=='UPR').any()),rea=('final_group',lambda s:(s=='Reactive').any()))
for g in ['upr','rea']:
    t=pd.crosstab(d[g],d.cond); print(t); print(g, stats.fisher_exact(t.values))
src=open('analysis/06_donor_stratification/04_group_sensitivity_and_v1_comparison.py').read()
i=src.index('V1 = '); v1=eval(src[i+5:src.index('}',i)+1])
v=pd.Series(v1).dropna(); dd=d.reindex(v.index)
t=pd.crosstab(v,dd.cond); print('v1 donor-level\n',t)
for g in ['UPR','Reactive']:
    x=t.loc[[g,'Other']]; print(g, stats.fisher_exact(x.values))
