"""Build a self-contained HTML version of reports/REVISION_REPORT.md (figures embedded as base64, TOC sidebar).
Output: reports/REVISION_REPORT.html — a single file that can be opened or sent without the repo.
"""
import base64
import re
import sys
from pathlib import Path
import markdown

REV = Path(__file__).resolve().parents[1]
MD = REV / "reports" / "REVISION_REPORT.md"
OUT = REV / "reports" / "REVISION_REPORT.html"

CSS = """
:root{--bg:#ffffff;--fg:#1f2328;--muted:#59636e;--line:#d1d9e0;--soft:#f6f8fa;--accent:#2f7d62;--upr:#429d78;--reac:#ae54a0}
@media (prefers-color-scheme: dark){:root:not([data-theme="light"]){--bg:#0d1117;--fg:#e6edf3;--muted:#9198a1;--line:#30363d;--soft:#161b22;--accent:#5cc79b}}
:root[data-theme="dark"]{--bg:#0d1117;--fg:#e6edf3;--muted:#9198a1;--line:#30363d;--soft:#161b22;--accent:#5cc79b}
*{box-sizing:border-box} body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.55 -apple-system,Segoe UI,Helvetica,Arial,sans-serif}
.wrap{display:grid;grid-template-columns:270px minmax(0,1fr);gap:0}
nav{position:sticky;top:0;height:100vh;overflow:auto;border-right:1px solid var(--line);padding:18px 14px;background:var(--soft);font-size:13px}
nav a{display:block;color:var(--muted);text-decoration:none;padding:2px 4px;border-radius:4px}
nav a:hover{color:var(--fg);background:var(--line)} nav .h1{font-weight:600;color:var(--fg);margin-top:8px}
nav .h3{padding-left:14px}
main{padding:28px 40px 80px;max-width:1150px}
h1{font-size:26px;border-bottom:2px solid var(--line);padding-bottom:6px;margin-top:44px}
h2{font-size:20px;margin-top:34px} h3{font-size:16.5px;margin-top:30px;padding-top:10px;border-top:1px solid var(--line)}
table{border-collapse:collapse;margin:12px 0;font-size:13.5px;display:block;overflow-x:auto}
th,td{border:1px solid var(--line);padding:5px 9px;text-align:left} th{background:var(--soft)}
code{background:var(--soft);padding:1px 5px;border-radius:4px;font-size:12.5px}
img{max-width:100%;height:auto;background:#fff;border:1px solid var(--line);border-radius:6px;padding:6px;margin:10px 0 2px}
p em:only-child{display:block;color:var(--muted);font-size:13px;margin-bottom:14px}
blockquote{border-left:3px solid var(--accent);margin:0;padding:2px 14px;color:var(--muted)}
.toggle{position:fixed;top:12px;right:16px;border:1px solid var(--line);background:var(--soft);color:var(--fg);border-radius:6px;padding:4px 10px;cursor:pointer;font-size:12px}
@media (max-width:900px){.wrap{grid-template-columns:1fr} nav{position:static;height:auto;max-height:40vh} main{padding:16px}}
"""


def embed(match):
    alt, src = match.group(1), match.group(2)
    p = (MD.parent / src).resolve()
    if not p.exists():
        return f"*[missing figure: {src}]*"
    b64 = base64.b64encode(p.read_bytes()).decode()
    return f"![{alt}](data:image/png;base64,{b64})"


def main():
    text = MD.read_text()
    text = re.sub(r"!\[([^\]]*)\]\(([^)]+\.png)\)", embed, text)
    html = markdown.markdown(text, extensions=["tables", "toc", "fenced_code", "sane_lists"])
    # sidebar TOC from h1/h3 ids produced by the toc extension
    items = re.findall(r'<h([123]) id="([^"]+)">(.*?)</h\1>', html)
    nav = "".join(f'<a class="h{l}" href="#{i}">{re.sub("<[^>]+>", "", t)}</a>' for l, i, t in items)
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PD Striatum Revision</title><style>{CSS}</style></head>
<body><button class="toggle" onclick="var r=document.documentElement;r.dataset.theme=(r.dataset.theme==='dark'?'light':'dark')">theme</button>
<div class="wrap"><nav><div style="font-weight:700;margin-bottom:6px">PD striatum revision</div>{nav}</nav><main>{html}</main></div></body></html>"""
    OUT.write_text(page)
    print(f"wrote {OUT} ({OUT.stat().st_size/1e6:.1f} MB), {len(items)} sections")


if __name__ == "__main__":
    main()
