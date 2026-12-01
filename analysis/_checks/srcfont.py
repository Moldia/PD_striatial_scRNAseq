import fitz, sys
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
import importlib.util
spec = importlib.util.spec_from_file_location("a", "analysis/16_figures_tables_reports/25_assemble_response_figures.py"); a = importlib.util.module_from_spec(spec); spec.loader.exec_module(a)
for name in ["10_de_counts_and_dilution", "17_classification_robustness", "18_multicellular_programs", "21_genetics_carriers"]:
    for row in a.SPEC[name]:
        items = [a.prepare(b) for b in row]; h = min(c.height for _, c, _ in items)
        for b, (doc, clip, _) in zip(row, items):
            s = h / clip.height
            sizes = sorted({round(sp["size"], 1) for bl in doc[0].get_text("dict", clip=clip)["blocks"] for l in bl.get("lines", []) for sp in l["spans"] if sp["text"].strip()})
            low = [x for x in sizes if x * s < 4.95]
            if low: print(name, b["f"], "scale %.2f" % s, "src sizes <5 after scaling:", low, "min src", sizes[0])
