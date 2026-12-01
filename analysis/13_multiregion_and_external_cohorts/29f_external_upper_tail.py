"""Reviewer 1, comment 11: PD association of the transferred states in the external datasets of 29e, tested as in R1.12:
fraction of PD donors above the 90th percentile of control donors (one-sided binomial test against 10%), plus the
Mann–Whitney U test of 29e. Output results/29_annotation_benchmark/external/upper_tail.csv"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS
IN = RESULTS / "29_annotation_benchmark" / "external"
rows = []
for ds in ["menon2026_putamen", "smajic2022_midbrain"]:
    for pop, states in [("Astrocytes", ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"]), ("Microglia", ["MH", "MH_HSP", "DAM", "M1"])]:
        f = pd.read_csv(IN / f"{ds}_{pop}_donor_fractions.csv", index_col=0)
        for s in states:
            c, p = f.loc[f.condition == "Control", s], f.loc[f.condition == "PD", s]
            q = c.quantile(0.9); k = int((p > q).sum())
            rows.append(dict(dataset=ds, population=pop, state=s, n_PD=len(p), n_Control=len(c), control_q90=q,
                             frac_PD_above_q90=k / len(p), p_binom=stats.binomtest(k, len(p), 0.1, alternative="greater").pvalue,
                             p_mwu=stats.mannwhitneyu(p, c).pvalue))
D = pd.DataFrame(rows); D.to_csv(IN / "upper_tail.csv", index=False); print(D.round(4).to_string())
