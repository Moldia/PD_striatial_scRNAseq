"""Regenerate the cross-dataset figures of script 10 with Menon 2026 included (scorecard, astrocyte-microglia coupling, module heatmaps, reactive deep dive),
written to figures/34_integrated (the originals in figures/10_report are not touched)."""
import sys
from pathlib import Path
import importlib
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import FIGURES
m = importlib.import_module("10_report_figures")
out = FIGURES / "34_integrated"; out.mkdir(parents=True, exist_ok=True)
m.FIG = out
for f in [m.fig_module_heatmaps, m.fig_reactive, m.fig_scorecard, m.fig_multicellular]:
    try: f()
    except Exception as e: print("FAILED", f.__name__, repr(e))
