import sys; sys.path.insert(0, "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/scripts")
import importlib.util
spec = importlib.util.spec_from_file_location("rf", "/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/scripts/10_report_figures.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
m.fig_module_heatmaps(); m.fig_module_heatmaps(measured_only=True)
