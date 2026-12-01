"""Check that figure PDFs are editable in Adobe Illustrator and use the manuscript font.

For every PDF under the given folders: lists embedded fonts, flags Type 3 fonts (glyphs drawn as procedures, not
editable as text), PDFs with no extractable text (text converted to outlines), and any font other than Arial.
Usage: python 99_check_figure_pdfs.py <folder> [<folder> ...]   (run with the deck_rev env, which has pymupdf)
Output: revision/results/99_figure_checks/pdf_font_audit.csv (+ summary on stdout)
"""
import sys
from pathlib import Path
import csv
import fitz  # pymupdf

OUT = Path(__file__).resolve().parents[2] / "results" / "99_figure_checks"
OUT.mkdir(parents=True, exist_ok=True)
EXPECTED = "Arial"   # embedded names: ArialMT, Arial-BoldMT, Arial-ItalicMT, ...


def audit(pdf):
    doc = fitz.open(pdf)
    fonts, text_chars = set(), 0
    for page in doc:
        for f in page.get_fonts(full=True):
            # (xref, ext, type, basefont, name, encoding, ...)
            fonts.add((f[2], f[3].split("+")[-1]))
        text_chars += len(page.get_text().strip())
    types = sorted({t for t, _ in fonts})
    names = sorted({n for _, n in fonts})
    issues = []
    if "Type3" in types:
        issues.append("Type3 font (not editable)")
    if text_chars == 0:
        issues.append("no extractable text (outlined or image-only)")
    other = [n for n in names if not n.startswith(EXPECTED)]
    if other:
        issues.append("non-manuscript font: " + ",".join(other))
    return dict(pdf=str(pdf), font_types=";".join(types), fonts=";".join(names), n_text_chars=text_chars,
                status="OK" if not issues else "CHECK", issues="; ".join(issues))


def main(folders):
    rows = []
    for d in folders:
        for pdf in sorted(Path(d).rglob("*.pdf")):
            try:
                rows.append(audit(pdf))
            except Exception as e:  # unreadable file
                rows.append(dict(pdf=str(pdf), font_types="", fonts="", n_text_chars=0, status="ERROR", issues=str(e)))
    with open(OUT / "pdf_font_audit.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    n_ok = sum(r["status"] == "OK" for r in rows)
    print(f"{n_ok}/{len(rows)} PDFs OK")
    for r in rows:
        if r["status"] != "OK":
            print(r["status"], r["pdf"], "|", r["issues"])


if __name__ == "__main__":
    main(sys.argv[1:])
