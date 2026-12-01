"""Merge the MAST_RE gene chunks of 05e into the standard results/05_de/out/<tag>__MAST_RE.csv (BH over all genes).
Only merges a dataset when all of its chunks are present; reports missing chunks otherwise."""
import re
import sys
from pathlib import Path
import pandas as pd
from statsmodels.stats.multitest import multipletests

OUT = Path(__file__).resolve().parents[2] / "results" / "05_de" / "out"
CH = OUT / "chunks"


def main():
    files = sorted(CH.glob("*__MAST_RE__chunk*_of_*.csv"))
    groups = {}
    for f in files:
        m = re.match(r"(.+)__MAST_RE__chunk(\d+)_of_(\d+)\.csv", f.name)
        groups.setdefault((m.group(1), int(m.group(3))), {})[int(m.group(2))] = f
    for (tag, n), parts in sorted(groups.items()):
        missing = sorted(set(range(n)) - set(parts))
        if missing:
            print(f"{tag}: missing chunks {missing}", flush=True)
            continue
        d = pd.concat([pd.read_csv(parts[k]) for k in range(n)], ignore_index=True)
        ok = d.p_hurdle.notna()
        d["padj"] = float("nan")
        d.loc[ok, "padj"] = multipletests(d.loc[ok, "p_hurdle"], method="fdr_bh")[1]
        d = d.sort_values("p_hurdle")
        d.to_csv(OUT / f"{tag}__MAST_RE.csv", index=False)
        print(f"{tag}: {len(d)} genes, {int(((d.padj < 0.05) & (d.logFC.abs() > 0.25)).sum())} DEGs (padj<0.05,|log2FC|>0.25)", flush=True)


if __name__ == "__main__":
    sys.exit(main())
