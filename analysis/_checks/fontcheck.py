import fitz, glob, re
for f in sorted(glob.glob("figures/response_figures/Response_Figure_*.pdf")):
    p = fitz.open(f)[0]; small, bold = [], []
    for b in p.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                t = s["text"].strip()
                if t and s["size"] < 4.95: small.append((round(s["size"], 1), t[:25]))
                if re.fullmatch(r"[A-Pa-p]", t) and "Bold" in s["font"] and s["size"] > 7: bold.append(t)
    if small or bold: print(f.split("/")[-1], "| small:", small[:8], "| bold letters:", bold)
