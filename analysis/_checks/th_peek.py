import sys; sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
import pandas as pd
from common import *
from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)
m=load_metadata(cohort_only=False)
print(m.shape); print([c for c in m.columns if any(k in c.lower() for k in ['lb','th','tyros','pallor','nigra','area','barba','ihc'])])
ids=[raw('A2'),raw('A3'),raw('A5'),raw('A7'),raw('A9'),raw('B8'),raw('C1'),raw('C2'),raw('N1'),raw('X1'),raw('C3'),raw('N3'),raw('C4'),raw('C5'),raw('N4'),raw('C10')]
cols=['Disease','condition','In original 56-donor cohort','Origin','age','sex','lbd_braak','sn_pallor','lb_density','lb_density_pu','lb_density_cn','disease_duration','flag_incidental_lbd_control']
print(m.reindex(ids)[cols].to_string())
print(m[m.lb_density.notna()|m.lb_density_pu.notna()][cols].to_string())
o=load_cell_obs(); print(o[o.Subject.isin(ids)].groupby(['Subject','Region']).size().unstack())
