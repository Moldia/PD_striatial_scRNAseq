"""Check that the published copies behave like the originals (run with the private key in place)."""
import ast, importlib.util, json, sys, subprocess
from pathlib import Path
PROJ = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum")
W = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_repos_integration")
bad = 0

def load(path, name):
    sys.path.insert(0, str(Path(path).parent))
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    sys.path.pop(0); return m

# 1. common.py: every public attribute equal to the original (except the new loader helpers)
o = load(PROJ / "revision/scripts/common.py", "common_orig")
for repo in ["PD_striatial_scRNAseq", "PD_striatal_xenium"]:
    n = load(W / repo / ("analysis/_shared/common.py" if repo.endswith("RNAseq") else "notebooks/_shared/common.py"), f"common_{repo}")
    for k in dir(o):
        if k.startswith("__"): continue
        vo, vn = getattr(o, k), getattr(n, k, "MISSING")
        if callable(vo) and not isinstance(vo, type): continue
        if k in ("REV", "RESULTS", "FIGURES", "CELL_SCORES"): continue   # repository root in the published layout (by design)
        same = (vo == vn) if not hasattr(vo, "equals") else vo.equals(vn)
        if not (same is True or (hasattr(same, "all") and same.all())):
            print("DIFF common", repo, k); bad += 1
    assert all(n.anon(n.raw(c)) == c for c in n.ANON_DONOR_IDS.values())
    print("common.py", repo, "OK; new names:", sorted(set(dir(n)) - set(dir(o))))

# 2. every published .py using raw(...) defines or imports raw; every .py compiles
for repo in ["PD_striatial_scRNAseq", "PD_striatal_xenium"]:
    for f in (W / repo).rglob("*.py"):
        if ".git" in f.parts: continue
        t = f.read_text()
        try: tree = ast.parse(t)
        except SyntaxError: print("pre-existing syntax error (not synced):", f.relative_to(W)); continue
        uses = any(isinstance(x, ast.Call) and getattr(x.func, "id", None) == "raw" for x in ast.walk(tree))
        defines = "def raw(" in t or "from common import raw" in t or "raw = {" in t
        if uses and not defines: print("raw undefined:", f); bad += 1
    # notebooks: code cells parse (magics removed)
    for f in (W / repo).rglob("*.ipynb"):
        if ".git" in f.parts: continue
        nb = json.loads(f.read_text())
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] != "code": continue
            src = "".join(c["source"])
            if "raw(" not in src: continue
            lines = [l for l in src.splitlines() if not l.lstrip().startswith(("%", "!"))]
            try: ast.parse("\n".join(lines))
            except SyntaxError as e: print("nb syntax", f.name, i, e); bad += 1
# 3. R files parse
for repo in ["PD_striatial_scRNAseq"]:
    for f in (W / repo).rglob("*.R"):
        r = subprocess.run([str(Path.home() / ".local/share/mamba/envs/mast_rev/bin/Rscript"), "-e", f"invisible(parse('{f}'))"], capture_output=True, text=True)
        if r.returncode: print("R parse", f, r.stderr[-300:]); bad += 1
# 4. R raw() lookup works
r = subprocess.run([str(Path.home() / ".local/share/mamba/envs/mast_rev/bin/Rscript"), "-e",
    'k <- read.delim("/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/config/donor_codes.tsv", colClasses="character"); raw <- function(code) k$raw_id[match(code, k$code)]; cat(raw("E8") == k$raw_id[k$code == "E8"], paste0(raw("A7"), "_Caudate") == paste0(k$raw_id[k$code == "A7"], "_Caudate"))'],
    capture_output=True, text=True); print("R lookup:", r.stdout)
print("problems:", bad); sys.exit(bool(bad))
