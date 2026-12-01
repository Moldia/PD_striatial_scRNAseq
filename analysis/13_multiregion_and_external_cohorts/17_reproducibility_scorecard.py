"""Which part of the UPR / Reactive effect reproduces in each dataset? (user question; R1.12, R2.4)

Decomposes "the effect" into properties, computed identically in every dataset from donor x region pseudobulk
module z-scores (script 16, cell-type-specific modules):
  P1 coherence        module genes co-vary within the cell type (z vs random sets; from script 16)
  P2 multicellular    astrocyte and microglia scores of the SAME programme co-vary across units (Spearman)
  P3 separation       UPR vs Reactive score across units within a cell type (Spearman; ~0 or negative expected)
  P4 PD tail          fraction of PD units above control 90th percentile (binomial vs 10%)
  P5 PD mean          PD - control mean (MWU)
  P6 region (Fullard) donor consistency across 5 regions vs donor-shuffle null
Programmes: UPR = astro m1 / micro m9; Reactive = astro m22 (and m3) / micro m5.
Outputs results/17_reproducibility/scorecard_long.csv, fullard_region_detail.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS

IN = RESULTS / "16_module_consistency"
OUT = RESULTS / "17_reproducibility"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(0)
PROG = {"UPR": {"Astrocytes": "UPR (m1)", "Microglia": "UPR (m9)"},
        "Reactive": {"Astrocytes": "Reactive alt (m22)", "Microglia": "Reactive (m5)"},
        "Reactive (astro m3)": {"Astrocytes": "Reactive (m3)", "Microglia": "Reactive (m5)"}}


def wide(u):
    return u.pivot_table(index=["unit", "condition", "region"], columns=["celltype", "module"], values="score_z").reset_index()


def main():
    rows = []
    files = sorted(IN.glob("*__unit_scores.csv"))
    for f in files:
        ds = f.name.split("__")[0]
        u = pd.read_csv(f)
        coh = pd.read_csv(IN / f"{ds}__coherence.csv").set_index(["celltype", "module"])
        W = wide(u)
        for prog, mods in PROG.items():
            for ct, mod in mods.items():
                if (ct, mod) not in W.columns:
                    continue
                x = W[[("condition", ""), ("region", ""), (ct, mod)]].dropna()
                x.columns = ["condition", "region", "s"]
                base = dict(dataset=ds, programme=prog, celltype=ct, module=mod)
                if (ct, mod) in coh.index:
                    rows.append({**base, "property": "P1 coherence (z)", "value": coh.loc[(ct, mod), "z_vs_null"],
                                 "p": coh.loc[(ct, mod), "p_emp"], "n": coh.loc[(ct, mod), "n_metacells"]})
                pdv, cv = x[x.condition == "PD"].s, x[x.condition == "Control"].s
                if len(pdv) > 2 and len(cv) > 2:
                    k = int((pdv > cv.quantile(0.9)).sum())
                    rows.append({**base, "property": "P4 PD upper tail (frac)", "value": k / len(pdv),
                                 "p": stats.binomtest(k, len(pdv), 0.1, alternative="greater").pvalue, "n": len(pdv)})
                    rows.append({**base, "property": "P5 PD mean shift (z)", "value": pdv.mean() - cv.mean(),
                                 "p": stats.mannwhitneyu(pdv, cv).pvalue, "n": len(x)})
                other = mods["Microglia" if ct == "Astrocytes" else "Astrocytes"]
                oc = "Microglia" if ct == "Astrocytes" else "Astrocytes"
                if ct == "Astrocytes" and (oc, other) in W.columns:
                    y = W[[(ct, mod), (oc, other)]].dropna()
                    if len(y) > 5:
                        r, p = stats.spearmanr(y.iloc[:, 0], y.iloc[:, 1])
                        rows.append({**base, "celltype": "astro~micro", "property": "P2 multicellular (ρ astro vs micro)",
                                     "value": r, "p": p, "n": len(y)})
            # P3 separation within cell type
        for ct in ["Astrocytes", "Microglia"]:
            mu, mr = PROG["UPR"][ct], PROG["Reactive"][ct]
            if (ct, mu) in W.columns and (ct, mr) in W.columns:
                y = W[[(ct, mu), (ct, mr)]].dropna()
                if len(y) > 5:
                    r, p = stats.spearmanr(y.iloc[:, 0], y.iloc[:, 1])
                    rows.append(dict(dataset=ds, programme="UPR vs Reactive", celltype=ct, module=f"{mu} vs {mr}",
                                     property="P3 separation (ρ UPR vs Reactive)", value=r, p=p, n=len(y)))
        # P6 region consistency (Fullard)
        if ds in ("fullard2024_multiregion", "menon2026"):
            det = []
            for prog, mods in PROG.items():
                for ct, mod in mods.items():
                    x = u[(u.celltype == ct) & (u.module == mod)].copy()
                    x["donor"] = x.unit.str.split("|").str[0]
                    x["z"] = x.groupby("region").score_z.transform(lambda v: (v - v.mean()) / v.std())
                    piv = x.pivot_table(index="donor", columns="region", values="z")
                    def mr(pv):
                        rr = []
                        for i, a in enumerate(pv.columns):
                            for b in pv.columns[i + 1:]:
                                q = pv[[a, b]].dropna()
                                if len(q) > 5: rr.append(stats.spearmanr(q[a], q[b])[0])
                        return np.mean(rr)
                    real = mr(piv)
                    null = []
                    for _ in range(200):
                        pp = piv.copy()
                        for c in pp.columns: pp[c] = RNG.permutation(pp[c].values)
                        null.append(mr(pp))
                    rows.append(dict(dataset=ds, programme=prog, celltype=ct, module=mod,
                                     property="P6 cross-region donor consistency (ρ)", value=real,
                                     p=(1 + np.sum(np.array(null) >= real)) / 201, n=piv.shape[0]))
                    for reg, g in x.groupby("region"):
                        a_, b_ = g[g.condition == "PD"].score_z, g[g.condition == "Control"].score_z
                        det.append(dict(programme=prog, celltype=ct, module=mod, region=reg, n_pd=len(a_), n_ctrl=len(b_),
                                        mean_diff=a_.mean() - b_.mean(), p_mwu=stats.mannwhitneyu(a_, b_).pvalue,
                                        frac_pd_above_ctrl_p90=float((a_ > b_.quantile(0.9)).mean())))
            pd.DataFrame(det).to_csv(OUT / ("fullard_region_detail.csv" if ds.startswith("fullard") else f"{ds}_region_detail.csv"), index=False)
    S = pd.DataFrame(rows)
    S.to_csv(OUT / "scorecard_long.csv", index=False)
    pd.set_option("display.width", 250)
    print(S.pivot_table(index=["property", "programme", "celltype"], columns="dataset", values="value").round(2).to_string())


if __name__ == "__main__":
    main()
