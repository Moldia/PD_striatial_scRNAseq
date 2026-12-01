"""Response Figure 1 (metadata assembly), re-rendered for Adobe Illustrator.

Runs the figure code S.M.S. wrote for the metadata consolidation
(genetics_uk_import/reports_uk/metadata_consolidation/code/build_response_figure.py, left unchanged) with three
substitutions: the Mac paths point to the copies in genetics_uk_import/reports_uk (Human_Samples_Combined_Metadata_v2.xlsx
there is identical to the project-root sheet), the DejaVu font is replaced by the revision style (Arial, embedded as
editable TrueType text instead of Type 3 glyphs), and the outputs go to revision/ instead of the imported folder.
Outputs figures/response_figures/Response_Figure_01_metadata_assembly.{pdf,png},
results/55_response_fig1/cohort56_coverage_original_vs_consolidated.csv
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES
from style import apply_style

REV = Path(__file__).resolve().parents[2]
SRC = REV / "genetics_uk_import" / "reports_uk" / "metadata_consolidation" / "code" / "build_response_figure.py"
OUT = RESULTS / "55_response_fig1"; OUT.mkdir(parents=True, exist_ok=True)
FIG = FIGURES / "response_figures"
STEM = "Response_Figure_01_metadata_assembly"

code = SRC.read_text()
subs = [
    ("REPORTS = '/Users/sergio/Documents/projects/pd-striatum/reports_uk'", f"REPORTS = {str(SRC.parents[2])!r}"),
    ("OUTDIR = f'{REPORTS}/metadata_consolidation/figures_response'", f"OUTDIR = {str(FIG)!r}"),
    ("f'{REPORTS}/metadata_consolidation/data/cohort56_coverage_original_vs_consolidated.csv'",
     repr(str(OUT / "cohort56_coverage_original_vs_consolidated.csv"))),
    ("plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5, 'axes.edgecolor': '#444444'})",
     "plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': '#444444'})"),
    ("f'{OUTDIR}/ResponseFig_metadata_assembly.{ext}'", f"f'{{OUTDIR}}/{STEM}.{{ext}}'"),
]
for a, b in subs:
    assert code.count(a) == 1, a
    code = code.replace(a, b)
apply_style()
matplotlib.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})
exec(compile(code, str(SRC), "exec"), {"__name__": "__main__"})
