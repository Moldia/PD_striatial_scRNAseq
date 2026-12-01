"""State-level PD association by region and cell type, comparable across cohorts.
 - this study: annotated subpopulations (donor x region fractions among the cells of each population; putamen and caudate separately)
 - Fullard, Menon: classifier-transferred states (results/14_fullard_projection, results/31_menon2026_label_transfer unit fractions), per region.
Effect size = Cohen's d of the donor-level fraction (PD minus control), with SE; Mann-Whitney p. Output results/34_region_celltype/state_fractions_by_region.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA
OUT = RESULTS / "34_region_celltype"; OUT.mkdir(parents=True, exist_ok=True)
STATES = {"Astrocytes": ["AR1", "AR2", "A0", "ARPs", "WMAs"], "Microglia": ["MH_HSP", "M1", "DAM", "MH"]}

def effect(a, b):
    n1, n2 = len(a), len(b)
    sd = np.sqrt(((n1 - 1) * a.var() + (n2 - 1) * b.var()) / (n1 + n2 - 2)); d = (a.mean() - b.mean()) / sd
    se = np.sqrt(1 / n1 + 1 / n2 + d ** 2 / (2 * (n1 + n2)))
    return d, se, stats.mannwhitneyu(a, b).pvalue, a.mean(), b.mean()

rows = []
g = pd.read_csv(DATA / "Glia_OBS_1125_v2.csv", usecols=["Condition", "Region", "Subject", "subpopulations", "population"])
for ct, sts in STATES.items():
    x = g[g.population == ct]
    ct_tab = pd.crosstab([x.Subject, x.Region, x.Condition], x.subpopulations)
    ct_tab = ct_tab[ct_tab.sum(1) >= 30]; fr = ct_tab.div(ct_tab.sum(1), axis=0).reset_index()
    for reg, d in fr.groupby("Region"):
        for s in sts:
            if s in d:
                a, b = d.loc[d.Condition == "PD", s], d.loc[d.Condition == "Control", s]
                dd, se, p, ma, mb = effect(a, b)
                rows.append(dict(dataset="this study (annotated)", region=reg, celltype=ct, state=s, n_pd=len(a), n_ctrl=len(b), mean_pd=ma, mean_ctrl=mb, d=dd, se=se, p=p))
for name, path in [("Fullard 2024 (transferred)", RESULTS / "14_fullard_projection"), ("Menon 2026 (transferred)", RESULTS / "31_menon2026_label_transfer")]:
    for ct, sts in STATES.items():
        fr = pd.read_csv(path / f"{ct}_fullard_transfer_unit_fractions.csv", index_col=0)
        for reg, d in fr.groupby("tissue"):
            for s in sts:
                if s in d:
                    a, b = d.loc[d.PD.astype(bool), s], d.loc[~d.PD.astype(bool), s]
                    if len(a) > 2 and len(b) > 2:
                        dd, se, p, ma, mb = effect(a, b)
                        rows.append(dict(dataset=name, region=reg, celltype=ct, state=s, n_pd=len(a), n_ctrl=len(b), mean_pd=ma, mean_ctrl=mb, d=dd, se=se, p=p))
R = pd.DataFrame(rows); R.to_csv(OUT / "state_fractions_by_region.csv", index=False)
pd.set_option("display.width", 250, "display.max_rows", 300)
print(R[R.state.isin(["AR1", "AR2", "MH_HSP", "M1"])].round(3).to_string(index=False))
