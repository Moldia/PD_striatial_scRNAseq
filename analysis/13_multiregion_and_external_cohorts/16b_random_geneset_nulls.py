"""Random-gene-set nulls for the correlation-type properties of script 17 (P2 multicellular, P3 separation,
P6 cross-region consistency). Correlations across donor x region units can arise from donor-level technical
quality alone; a property only counts if the real modules beat expression-matched random gene sets of the same size.

For each dataset: pseudobulk z per cell type (as in script 16); N_RAND random gene sets matched to each module
(size + expression bin); compute the same statistics on the random sets.
Output: results/16_module_consistency/<dataset>__random_nulls.csv (one row per random draw x statistic)
Usage: python 16b_random_geneset_nulls.py <dataset>
"""
import sys
import importlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
m16 = importlib.import_module("16_module_consistency_and_reactive")
from common import RESULTS

N_RAND = 100
RNG = np.random.default_rng(1)
PROG = {"UPR": {"Astrocytes": 1, "Microglia": 9}, "Reactive": {"Astrocytes": 22, "Microglia": 5}}


def matched(genes, var, meanexpr, bins):
    out = []
    for g in genes:
        cand = bins.index[bins == bins[g]]
        out.append(RNG.choice(cand))
    return list(dict.fromkeys(out))


def main(dataset):
    pb = {}
    for ct in ["Astrocytes", "Microglia"]:
        X, var, obs = m16.load(dataset, ct)
        var = pd.Index(var)
        P, meta = m16.pseudobulk(X, obs)
        expressed = P.mean(0) > 1
        Pz = pd.DataFrame((P - P.mean(0)) / (P.std(0) + 1e-9), index=meta.index, columns=var)
        me = pd.Series(P.mean(0), index=var)[expressed]
        bins = pd.qcut(me.rank(method="first"), 20, labels=False)
        pb[ct] = dict(Pz=Pz, meta=meta, bins=bins, me=me)
    rows = []
    for draw in range(N_RAND + 1):          # draw 0 = real modules
        sc = {}
        for ct in pb:
            for prog, mods in PROG.items():
                genes = [g for g in m16.module_genes(ct, mods[ct]) if g in pb[ct]["bins"].index]
                gs = genes if draw == 0 else matched(genes, None, pb[ct]["me"], pb[ct]["bins"])
                sc[(ct, prog)] = pb[ct]["Pz"][gs].mean(1)
        lab = "real" if draw == 0 else "random"
        for prog in PROG:   # P2 coupling
            a, m = sc[("Astrocytes", prog)], sc[("Microglia", prog)]
            idx = a.index.intersection(m.index)
            if len(idx) > 5:
                rows.append(dict(dataset=dataset, draw=draw, kind=lab, stat=f"P2 coupling {prog}",
                                 value=stats.spearmanr(a[idx], m[idx])[0]))
        for ct in pb:       # P3 separation
            rows.append(dict(dataset=dataset, draw=draw, kind=lab, stat=f"P3 separation {ct}",
                             value=stats.spearmanr(sc[(ct, "UPR")], sc[(ct, "Reactive")])[0]))
        if dataset in ("fullard2024_multiregion", "menon2026"):   # P6 cross-region donor consistency
            for ct in pb:
                for prog in PROG:
                    s = sc[(ct, prog)].to_frame("s")
                    s["donor"] = s.index.str.split("|").str[0]; s["region"] = s.index.str.split("|").str[1]
                    s["z"] = s.groupby("region").s.transform(lambda v: (v - v.mean()) / v.std())
                    piv = s.pivot_table(index="donor", columns="region", values="z")
                    rr = []
                    for i, x in enumerate(piv.columns):
                        for y in piv.columns[i + 1:]:
                            q = piv[[x, y]].dropna()
                            if len(q) > 5: rr.append(stats.spearmanr(q[x], q[y])[0])
                    rows.append(dict(dataset=dataset, draw=draw, kind=lab, stat=f"P6 region consistency {ct} {prog}",
                                     value=float(np.mean(rr))))
        if draw % 20 == 0:
            print(dataset, draw, flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(m16.OUT / f"{dataset}__random_nulls.csv", index=False)
    real = R[R.kind == "real"].set_index("stat").value
    rnd = R[R.kind == "random"].groupby("stat").value
    summ = pd.DataFrame({"real": real, "null_mean": rnd.mean(), "null_q05": rnd.quantile(0.05), "null_q95": rnd.quantile(0.95)})
    summ["p_greater"] = [(1 + (R[(R.kind == "random") & (R.stat == s)].value >= real[s]).sum()) / (1 + N_RAND) for s in summ.index]
    summ["p_less"] = [(1 + (R[(R.kind == "random") & (R.stat == s)].value <= real[s]).sum()) / (1 + N_RAND) for s in summ.index]
    summ.to_csv(m16.OUT / f"{dataset}__random_nulls_summary.csv")
    print(summ.round(3).to_string(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
