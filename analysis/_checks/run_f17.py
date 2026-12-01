import sys; sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
import importlib.util
spec = importlib.util.spec_from_file_location("rf", "analysis/16_figures_tables_reports/10_report_figures.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
m.fig_module_heatmaps(); m.fig_module_heatmaps(measured_only=True)
