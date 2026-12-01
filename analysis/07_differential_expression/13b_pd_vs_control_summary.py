"""Summarise why PD-vs-Control pseudobulk finds ~no DEGs (R1.9; user question).
 1. variant DEG counts / BCV / pi0 (from 13a)
 2. dilution: genome-wide correlation of PD-vs-Control logFC with PD-Reactive-vs-Control and PD-UPR-vs-Control logFC
 3. fate of the original Wilcoxon PD DEGs (Juanma 0226 lists, astro/micro): direction agreement and p in pseudobulk,
    and how many are significant when PD programme units are compared with controls
 4. expected dilution: |logFC_PDall| / |logFC_PDprogramme| for programme DEGs vs the share of PD units carrying a programme
Outputs results/13_pd_vs_control/summary_*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA

IN = RESULTS / "13_pd_vs_control"


def main():
    summ = pd.concat([pd.read_csv(f) for f in IN.glob("*__summary.csv")])
    summ.to_csv(IN / "summary_variants.csv", index=False)
    rows, wil, dil = [], [], []
    for ds in sorted(summ.dataset.unique()):
        r = {v: pd.read_csv(IN / f"{ds}__{v}.csv").set_index("gene") for v in
             ["V1_full", "V4_PDupr_vs_ctrl", "V5_PDreactive_vs_ctrl", "V3_PDother_vs_ctrl"] if (IN / f"{ds}__{v}.csv").exists()}
        full = r["V1_full"]
        for v in ["V4_PDupr_vs_ctrl", "V5_PDreactive_vs_ctrl", "V3_PDother_vs_ctrl"]:
            if v not in r:
                continue
            g = full.index.intersection(r[v].index)
            rho = full.loc[g, "logFC"].corr(r[v].loc[g, "logFC"], method="spearman")
            sig = r[v].index[(r[v].FDR < 0.05)].intersection(g)
            ratio = (full.loc[sig, "logFC"].abs() / r[v].loc[sig, "logFC"].abs()).median() if len(sig) else np.nan
            same = (np.sign(full.loc[sig, "logFC"]) == np.sign(r[v].loc[sig, "logFC"])).mean() if len(sig) else np.nan
            rows.append(dict(dataset=ds, variant=v, spearman_logFC_vs_PDall=rho, n_sig_variant=len(sig),
                             median_attenuation_PDall_over_variant=ratio, same_direction_in_PDall=same,
                             median_p_PDall_of_those=full.loc[sig, "PValue"].median() if len(sig) else np.nan))
        ct, region = ds.split("_")
        if ct in ("Astrocytes", "Microglia"):
            folder = "astrocytes_PD" if ct == "Astrocytes" else "microglia_PD"
            up = pd.read_csv(DATA / "DEGs" / folder / f"DEGs_{ct}_{region}_PDUpreg_0226.csv", index_col=0)
            dn = pd.read_csv(DATA / "DEGs" / folder / f"DEGs_{ct}_{region}_Downreg_0226.csv", index_col=0)
            for lab, lst in [("up", up), ("down", dn)]:
                genes = [x for x in lst["names"] if x in full.index]
                top = [x for x in lst.sort_values("logfoldchanges", key=abs, ascending=False)["names"] if x in full.index][:50]
                for name, gs in [("all", genes), ("top50_by_LFC", top)]:
                    if not gs:
                        continue
                    lf = full.loc[gs, "logFC"]
                    rec = {"dataset": ds, "direction": lab, "set": name, "n_wilcoxon": len(lst), "n_tested_pb": len(gs),
                           "frac_same_direction_pb": float(((lf > 0) if lab == "up" else (lf < 0)).mean()),
                           "n_FDR05_pb_PDall": int((full.loc[gs, "FDR"] < 0.05).sum()),
                           "n_p05_pb_PDall": int((full.loc[gs, "PValue"] < 0.05).sum())}
                    for v, short in [("V4_PDupr_vs_ctrl", "PDupr"), ("V5_PDreactive_vs_ctrl", "PDreactive")]:
                        if v in r:
                            gg = [x for x in gs if x in r[v].index]
                            rec[f"n_FDR05_{short}_vs_ctrl"] = int((r[v].loc[gg, "FDR"] < 0.05).sum())
                    wil.append(rec)
    pd.DataFrame(rows).to_csv(IN / "summary_dilution.csv", index=False)
    pd.DataFrame(wil).to_csv(IN / "summary_original_wilcoxon_genes.csv", index=False)
    pd.set_option("display.width", 250)
    print(pd.DataFrame(rows).round(3).to_string())
    print(pd.DataFrame(wil).round(3).to_string())


if __name__ == "__main__":
    main()
