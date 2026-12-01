import sys; sys.argv=['x']; sys.path.insert(0,'scripts')
import importlib.util
spec=importlib.util.spec_from_file_location('rf','scripts/10_report_figures.py'); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
m.fig_de_orthogonal()
