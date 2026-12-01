"""Menon et al. 2026 (bioRxiv 10.64898/2026.03.05.709922; CELLxGENE collection 16876983-d454-43db-a8ec-77fafca9bf38).

Step 1: read only the cell metadata (obs) of the 4.5 M-nucleus RNA h5ad and save it, so the usable fields (region, donor,
diagnosis, pathology staging) can be inspected before extracting astrocytes/microglia.
Output: results/30_menon2026/obs.parquet, obs_summary.txt
"""
import sys
from pathlib import Path
import h5py
import pandas as pd
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, DATA

try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

OUT = RESULTS / "30_menon2026"
OUT.mkdir(parents=True, exist_ok=True)
H5 = DATA / "external_validation" / "menon2026" / "menon2026_complete_rna.h5ad"

with h5py.File(H5, "r") as f:
    print("top-level:", list(f.keys()))
    obs = read_elem(f["obs"])
    print("X:", f["X"].attrs.get("encoding-type"), f["X"].attrs.get("shape"), "| raw:", "raw" in f, "| layers:", list(f.get("layers", {}).keys()))
    print("var cols:", read_elem(f["var"]).columns.tolist()[:20])
obs.to_parquet(OUT / "obs.parquet")
lines = [f"shape {obs.shape}", f"columns {obs.columns.tolist()}"]
for c in obs.columns:
    n = obs[c].nunique()
    lines.append(f"\n## {c} ({obs[c].dtype}, {n} unique)")
    if n <= 40:
        lines.append(obs[c].value_counts(dropna=False).to_string())
    else:
        lines.append(obs[c].head(5).to_string())
(OUT / "obs_summary.txt").write_text("\n".join(lines))
print("\n".join(lines))
