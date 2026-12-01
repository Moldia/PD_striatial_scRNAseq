"""Summarise covariate-aware DE (outputs of 05b) — R1.9, R3 P22, Fig 4 partition claim.

Outputs results/05_de/summary/:
  deg_counts.csv               n DEGs per dataset x comparison x method (MAST: padj<0.05 & |log2FC|>LFC; edgeR: FDR<0.05 & |logFC|>LFC)
  method_concordance.csv       overlap/sign agreement MAST_fixed vs MAST_RE vs edgeR, and vs the original Wilcoxon lists
  pd_deg_partition.csv         share of PD-vs-Control DEGs that are also UPR-vs-Other and/or Reactive-vs-Other DEGs
figures/05_de/*.pdf|png
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, DATA
from style import apply_style, GROUP_COLORS
apply_style()

IN = RESULTS / "05_de" / "out"
OUT = RESULTS / "05_de" / "summary"
FIG = FIGURES / "05_de"
LFC = 0.25
ORIG = DATA / "DEGs"   # original Wilcoxon lists (Juanma, 0226): pval<0.05, |LFC|>0.5


def load_all():
    rows = []
    # MAST outputs (05b) + edgeR pseudobulk outputs (05d, run separately)
    for f in list(IN.glob("*MAST*.csv")) + list((IN.parent / "out_edger").glob("*.csv")):
        d = pd.read_csv(f)
        rows.append(d)
    if not rows:
        return pd.DataFrame()
    d = pd.concat(rows, ignore_index=True)
    d["sig"] = (d["padj"] < 0.05) & (d["logFC"].abs() > LFC)
    return d


def original_lists():
    out = {}
    for ct, folder in [("Astrocytes", "astrocytes_PD"), ("Microglia", "microglia_PD")]:
        for region in ["Putamen", "Caudate"]:
            up = pd.read_csv(ORIG / folder / f"DEGs_{ct}_{region}_PDUpreg_0226.csv", index_col=0)
            dn = pd.read_csv(ORIG / folder / f"DEGs_{ct}_{region}_Downreg_0226.csv", index_col=0)
            out[f"{ct}_{region}"] = (set(up["names"]), set(dn["names"]))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    d = load_all()
    if d.empty:
        print("no DE outputs yet")
        return
    counts = (d.groupby(["dataset", "comparison", "method"])
               .agg(n_tested=("primerid", "size"), n_DEG=("sig", "sum"),
                    n_up=("logFC", lambda s: int(((s > LFC) & d.loc[s.index, "sig"]).sum())),
                    n_down=("logFC", lambda s: int(((s < -LFC) & d.loc[s.index, "sig"]).sum())))
               .reset_index())
    counts.to_csv(OUT / "deg_counts.csv", index=False)

    # method concordance -------------------------------------------------------------------------------------
    orig = original_lists()
    conc = []
    for (ds, comp), g in d.groupby(["dataset", "comparison"]):
        sets = {m: set(x.loc[x.sig, "primerid"]) for m, x in g.groupby("method")}
        signs = {m: x.set_index("primerid")["logFC"] for m, x in g.groupby("method")}
        ms = list(sets)
        for i, a in enumerate(ms):
            for b in ms[i + 1:]:
                inter = sets[a] & sets[b]
                agree = np.mean([np.sign(signs[a][gname]) == np.sign(signs[b][gname]) for gname in inter]) if inter else np.nan
                conc.append(dict(dataset=ds, comparison=comp, a=a, b=b, n_a=len(sets[a]), n_b=len(sets[b]),
                                 n_both=len(inter), jaccard=len(inter) / max(1, len(sets[a] | sets[b])), sign_agreement=agree))
        if comp == "PD_vs_Control" and ds in orig:
            up, dn = orig[ds]
            for m in ms:
                x = g[g.method == m].set_index("primerid")
                tested_orig = [gn for gn in (up | dn) if gn in x.index]
                rec = [gn for gn in tested_orig if x.loc[gn, "sig"]]
                same_sign = [gn for gn in rec if (gn in up) == (x.loc[gn, "logFC"] > 0)]
                conc.append(dict(dataset=ds, comparison=comp, a="original_Wilcoxon", b=m, n_a=len(up | dn), n_b=len(sets[m]),
                                 n_both=len(rec), jaccard=len(rec) / max(1, len((up | dn) | sets[m])),
                                 sign_agreement=len(same_sign) / max(1, len(rec)),
                                 frac_original_tested=len(tested_orig) / max(1, len(up | dn)),
                                 frac_original_recovered=len(rec) / max(1, len(tested_orig))))
    pd.DataFrame(conc).to_csv(OUT / "method_concordance.csv", index=False)

    # Fig 4 partition: PD DEGs explained by UPR / Reactive programmes ------------------------------------------
    part = []
    for (ds, m), g in d.groupby(["dataset", "method"]):
        s = {c: set(x.loc[x.sig, "primerid"]) for c, x in g.groupby("comparison")}
        pdg = s.get("PD_vs_Control", set())
        if not pdg:
            continue
        u, r = s.get("UPR_vs_Other", set()), s.get("Reactive_vs_Other", set())
        part.append(dict(dataset=ds, method=m, n_PD_DEG=len(pdg), UPR_only=len(pdg & u - r), Reactive_only=len(pdg & r - u),
                         both=len(pdg & u & r), neither=len(pdg - u - r),
                         frac_explained=len(pdg & (u | r)) / len(pdg),
                         n_UPR_DEG=len(u), n_Reactive_DEG=len(r), UPR_Reactive_overlap=len(u & r),
                         jaccard_UPR_Reactive=len(u & r) / max(1, len(u | r))))
    part = pd.DataFrame(part)
    part.to_csv(OUT / "pd_deg_partition.csv", index=False)

    # UPR vs Reactive programme DEG overlap (independent of PD DEGs) -------------------------------------------
    ov = []
    for (ds, m), g in d.groupby(["dataset", "method"]):
        s = {c: x for c, x in g.groupby("comparison")}
        if "UPR_vs_Other" not in s or "Reactive_vs_Other" not in s:
            continue
        u = s["UPR_vs_Other"].set_index("primerid"); r = s["Reactive_vs_Other"].set_index("primerid")
        su, sr = set(u.index[u.sig]), set(r.index[r.sig])
        both = su & sr
        same = np.mean([np.sign(u.loc[x, "logFC"]) == np.sign(r.loc[x, "logFC"]) for x in both]) if both else np.nan
        common = u.index.intersection(r.index)
        rho = pd.Series(u.loc[common, "logFC"]).corr(pd.Series(r.loc[common, "logFC"]), method="spearman")
        ov.append(dict(dataset=ds, method=m, n_UPR_DEG=len(su), n_Reactive_DEG=len(sr), n_shared=len(both),
                       jaccard=len(both) / max(1, len(su | sr)), shared_same_direction=same,
                       spearman_logFC_all_genes=rho))
    pd.DataFrame(ov).to_csv(OUT / "upr_vs_reactive_deg_overlap.csv", index=False)

    # figures ----------------------------------------------------------------------------------------------
    for m, g in counts.groupby("method"):
        piv = g.pivot(index="dataset", columns="comparison", values="n_DEG").fillna(0)
        ax = piv.plot.barh(figsize=(7, 0.45 * len(piv) + 1.5))
        ax.set_xlabel(f"n DEGs ({m})")
        plt.tight_layout()
        plt.savefig(FIG / f"deg_counts_{m}.pdf"); plt.savefig(FIG / f"deg_counts_{m}.png", dpi=150)
        plt.close()
    if not part.empty:
        for m, g in part.groupby("method"):
            g = g.set_index("dataset")[["UPR_only", "Reactive_only", "both", "neither"]]
            frac = g.div(g.sum(axis=1), axis=0)
            ax = frac.plot.barh(stacked=True, color=[GROUP_COLORS["UPR"], GROUP_COLORS["Reactive"], "#8c8c8c", "#e0e0e0"],
                                figsize=(7, 0.45 * len(frac) + 1.5))
            ax.set_xlabel(f"fraction of PD-vs-Control DEGs ({m})")
            plt.tight_layout()
            plt.savefig(FIG / f"pd_deg_partition_{m}.pdf"); plt.savefig(FIG / f"pd_deg_partition_{m}.png", dpi=150)
            plt.close()
    pd.set_option("display.width", 250)
    print(counts.to_string())
    print(part.round(3).to_string())


if __name__ == "__main__":
    main()
