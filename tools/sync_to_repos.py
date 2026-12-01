#!/usr/bin/env python
"""Copy the PD-striatum analysis code from the working project into the two public repositories.

Re-runnable: the project folder (`pd_striatum/`) stays the working copy; this script rebuilds the
code part of both repositories from it, so later changes can be synced the same way.

What it does, per file:
  1. copy code / documentation files (never data, results, figures, logs, metadata sheets);
  2. keep raw brain-bank donor IDs out of the public repositories (decision 2026-12-01):
       - Python/R string literals that are a raw ID become a lookup  raw('E8')  through the
         private key file config/donor_codes.tsv (git-ignored); the code runs unchanged when the key
         is present;
       - raw IDs in comments, docstrings, Markdown and other text become the manuscript code (E8);
       - notebook outputs are removed when they show a raw ID (the code cells are kept);
  3. verify: code files still compile, literal substitutions are reversible to the original
     (checked by substituting the key back), and no raw ID is left anywhere;
  4. write PROVENANCE.tsv (source path, md5 before/after, transformations) into each repository.

Usage:  python -I sync_to_repos.py [--dry]
"""
import argparse
import ast
import csv
import hashlib
import json
import py_compile
import re
import shutil
import sys
import tempfile
from pathlib import Path

PROJ = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum")
WORK = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_repos_integration")
KEY_TSV = WORK / "_private" / "donor_codes.tsv"
# Output: a staging folder in the mirror (project) layout; restructure.py then places the files in the
# analysis-oriented layout of the repositories.
import os as _os
STAGE = Path(_os.environ.get("PD_SYNC_STAGE", WORK / "_stage"))
SC_REPO = STAGE / "PD_striatial_scRNAseq"
XE_REPO = STAGE / "PD_striatal_xenium"
XEN_LOCAL = PROJ / "st_exploration" / "PD_striatal_xenium"   # local working copy of the Xenium repo

CODE_EXT = {".py", ".R", ".sh", ".sbatch", ".html"}
TEXT_EXT = {".md", ".txt", ".yml", ".yaml", ".json"}
NB_EXT = {".ipynb"}

# ----------------------------------------------------------------------------------------------- key
KEY = {}
with open(KEY_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        KEY[r["raw_id"]] = r["code"]
RAW_IDS = sorted(KEY, key=len, reverse=True)
_ALT = "|".join(re.escape(x) for x in RAW_IDS)
# a raw ID as a token: not preceded by alnum/./#, not followed by a digit/. (allows <ID>C, <ID>_Caudate)
ID_RE = re.compile(r"(?<![A-Za-z0-9.#/])(" + _ALT + r")(?![0-9.])")
# a quoted string literal that is exactly a raw ID, optionally with a region letter (C/P)
LIT_RE = re.compile(r"""(?P<q>['"])(?P<id>""" + _ALT + r""")(?P<suf>(?:[CP]|_[A-Za-z]+)?)(?P=q)""")


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def text_sub(s):
    """raw IDs in free text -> manuscript codes."""
    return ID_RE.sub(lambda m: KEY[m.group(1)], s)


def lit_sub(code, lang="py"):
    """quoted raw-ID literals -> raw('CODE') lookups (+ region suffix). Returns (code, n)."""
    def rep(m):
        q, i, suf = m.group("q"), m.group("id"), m.group("suf")
        call = f"raw({q}{KEY[i]}{q})"
        if suf:
            call = f"{call} + {q}{suf}{q}" if lang == "py" else f"paste0({call}, {q}{suf}{q})"
        return call
    return LIT_RE.subn(rep, code)


def lit_unsub(code, lang="py"):
    """inverse of lit_sub (for verification)."""
    inv = {v: k for k, v in KEY.items()}
    if lang == "py":
        pat = re.compile(r"""raw\((?P<q>['"])(?P<c>[A-Z]\d+)(?P=q)\)(?: \+ (?P=q)(?P<suf>[CP]|_[A-Za-z]+)(?P=q))?""")
    else:
        pat = re.compile(r"""(?:paste0\()?raw\((?P<q>['"])(?P<c>[A-Z]\d+)(?P=q)\)(?:, (?P=q)(?P<suf>[CP]|_[A-Za-z]+)(?P=q)\))?""")
    return pat.sub(lambda m: f"{m.group('q')}{inv[m.group('c')]}{m.group('suf') or ''}{m.group('q')}", code)


# --------------------------------------------------------------------------- per-file manual patches
# (old, new) pairs applied before the generic passes; each old must occur exactly once.
# Exact (old, new) text patches applied before the generic passes; each old must occur exactly once.
# They quote raw IDs, so they live in the private folder next to the key: _private/manual_patches.json
# ({"repo/path": [[old, new], ...]}; old = null means "replace the ANON_DONOR_IDS literal of common.py").
MANUAL = {k: [tuple(x) for x in v] for k, v in json.load(open(KEY_TSV.parent / "manual_patches.json")).items()}

PY_RAW_IMPORT = "from common import raw  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)\n"
R_RAW_FUN = ('raw <- local({  # public repository: raw donor IDs come from the private key (docs/DONOR_IDS.md)\n'
             '  k <- read.delim(Sys.getenv("PD_DONOR_CODES", "{PROJECT}/config/donor_codes.tsv"), colClasses = "character")\n'
             '  function(code) k$raw_id[match(code, k$code)]\n'
             '})\n')
PY_RAW_STANDALONE = (
    "# public repository: raw brain-bank donor IDs are looked up in the private key config/donor_codes.tsv (docs/DONOR_IDS.md)\n"
    "import csv as _csv, pathlib as _pl\n"
    "_key = next(p / 'config' / 'donor_codes.tsv' for p in _pl.Path(__file__).resolve().parents if (p / 'config' / 'donor_codes.tsv').exists())\n"
    "raw = {r['code']: r['raw_id'] for r in _csv.DictReader(open(_key), delimiter='\\t')}.__getitem__\n")
NB_RAW_SNIPPET = (
    "# public repository: raw brain-bank donor IDs are looked up in the private key config/donor_codes.tsv (docs/DONOR_IDS.md)\n"
    "import csv as _csv, pathlib as _pl\n"
    "_key = next(p / 'config' / 'donor_codes.tsv' for p in [_pl.Path.cwd(), *_pl.Path.cwd().parents] if (p / 'config' / 'donor_codes.tsv').exists())\n"
    "raw = {r['code']: r['raw_id'] for r in _csv.DictReader(open(_key), delimiter='\\t')}.__getitem__\n")

COMMON_OLD_START = "ANON_DONOR_IDS = {"
COMMON_NEW = '''import csv as _csv
import os as _os
# The key brain-bank ID -> manuscript code is not part of the public repository (docs/DONOR_IDS.md).
# Default location: <PROJECT>/config/donor_codes.tsv (columns raw_id, code); override with PD_DONOR_CODES.
DONOR_CODES_TSV = Path(_os.environ.get("PD_DONOR_CODES", PROJECT / "config" / "donor_codes.tsv"))
if DONOR_CODES_TSV.exists():
    with open(DONOR_CODES_TSV) as _f:
        _KEY_ROWS = list(_csv.DictReader(_f, delimiter="\\t"))
else:   # steps that label donors (anon/raw) raise KeyError; all other steps run
    import warnings as _w
    _w.warn(f"donor-code key not found ({DONOR_CODES_TSV}); donor labels unavailable (docs/DONOR_IDS.md)")
    _KEY_ROWS = []
ANON_DONOR_IDS = {r["raw_id"]: r["code"] for r in _KEY_ROWS if not r["code"].startswith("X")}  # X* = donors outside the study
_RAW_BY_CODE = {r["code"]: r["raw_id"] for r in _KEY_ROWS}


def raw(code):
    """Brain-bank ID of a manuscript code ('E8' -> internal table key); inverse of anon()."""
    return _RAW_BY_CODE[code]
'''


def patch_common(text):
    i = text.index(COMMON_OLD_START)
    j = text.index("}", i) + 1
    old_block = text[i:j]
    assert ast.literal_eval(old_block.split("=", 1)[1].strip()) == {k: v for k, v in KEY.items() if not v.startswith("X")}, \
        "ANON_DONOR_IDS in common.py differs from the private key"
    return text[:i] + COMMON_NEW + text[j:]


# ------------------------------------------------------------------------------------- transforms
LOG = []   # rows for PROVENANCE.tsv


def transform_code(rel, text, lang):
    notes = []
    for old, new in MANUAL.get(rel, []):
        if old is None:
            text = patch_common(text)
            notes.append("ANON_DONOR_IDS literal -> loaded from private key; raw() added")
            continue
        assert text.count(old) == 1, (rel, old[:60])
        text = text.replace(old, new)
        notes.append("manual text patch")
    before = text
    # split comments / docstrings from code is hard in general; use literal substitution first, then
    # replace remaining raw IDs (which are in comments, docstrings, identifiers or f-string text) by codes.
    text, n_lit = lit_sub(text, lang)
    if n_lit:
        # reversibility check: undoing the literal substitution gives back the pre-substitution text
        assert lit_unsub(text, lang) == before, f"{rel}: literal substitution not reversible"
        notes.append(f"{n_lit} raw-ID literal(s) -> raw('code')")
        if lang == "py" and "def raw(" not in text and "from common import raw" not in text:
            m = re.search(r"^from common import .*$", text, re.M) or re.search(r"^import common.*$", text, re.M)
            if m:
                text = text[:m.end() + 1] + PY_RAW_IMPORT + text[m.end() + 1:]
            else:   # no common import: self-contained lookup (key found upwards from the script)
                m = list(re.finditer(r"^(?:import|from) [^\n]+\n", text, re.M))[0]
                text = text[:m.end()] + PY_RAW_STANDALONE + text[m.end():]
        if lang == "R":
            m = list(re.finditer(r"^suppressPackageStartupMessages\(.*\)\n|^library\(.*\)\n", text, re.M))
            pos = m[-1].end() if m else 0
            text = text[:pos] + R_RAW_FUN.replace("{PROJECT}", str(PROJ)) + text[pos:]
    n_txt = len(ID_RE.findall(text))
    if n_txt:
        text = text_sub(text)
        notes.append(f"{n_txt} raw ID(s) in comments/docstrings/text -> manuscript code")
    return text, notes


def transform_text(rel, text):
    n = len(ID_RE.findall(text))
    return (text_sub(text), [f"{n} raw ID(s) in text -> manuscript code"]) if n else (text, [])


def nb_has_id(obj):
    return bool(ID_RE.search(json.dumps(obj)))


def transform_nb(rel, raw_bytes, strip_all=False):
    nb = json.loads(raw_bytes)
    notes = []
    outputs_have_ids = any(nb_has_id(c.get("outputs", [])) for c in nb["cells"] if c["cell_type"] == "code")
    if outputs_have_ids or strip_all:
        for c in nb["cells"]:
            if c["cell_type"] == "code":
                c["outputs"] = []
                c["execution_count"] = None
        notes.append("outputs stripped (" + ("raw donor IDs in outputs" if outputs_have_ids else "size") + ")")
    used_raw = False
    for c in nb["cells"]:
        src = "".join(c["source"]) if isinstance(c["source"], list) else c["source"]
        if c["cell_type"] == "code":
            new, n = lit_sub(src, "py")
            if n:
                assert lit_unsub(new, "py") == src
                used_raw = True
                notes.append(f"{n} raw-ID literal(s) -> raw('code')")
            src = new
        if ID_RE.search(src):
            k = len(ID_RE.findall(src))
            src = text_sub(src)
            notes.append(f"{k} raw ID(s) in {c['cell_type']} text -> code")
        c["source"] = src.splitlines(keepends=True)
    if used_raw:
        first = next(c for c in nb["cells"] if c["cell_type"] == "code")
        first["source"] = NB_RAW_SNIPPET.splitlines(keepends=True) + first["source"]
        notes.append("raw() lookup snippet prepended to first code cell")
    for k in ("widgets",):
        nb.get("metadata", {}).pop(k, None)
    # merge repeated notes
    out = json.dumps(nb, indent=1, ensure_ascii=False) + "\n"
    return out, sorted(set(notes))


def scan_left(path):
    t = Path(path).read_text(errors="ignore")
    if path.suffix == ".py" or path.suffix == ".R":
        t = re.sub(r"""raw\((['"])[A-Z]\d+\1\)""", "", t)
    return [m.group(0) for m in ID_RE.finditer(t)]


# ------------------------------------------------------------------------------------- copy plan
def plan():
    """(source, repo, dest-rel, options) for every file to publish."""
    P = []

    def add(src, repo, rel, **kw):
        P.append((Path(src), repo, rel, kw))

    def add_dir(src_dir, repo, dst_dir, exts, exclude=(), recursive=False, **kw):
        src_dir = Path(src_dir)
        it = src_dir.rglob("*") if recursive else src_dir.glob("*")
        for f in sorted(it):
            if not f.is_file() or f.suffix not in exts or ".ipynb_checkpoints" in f.parts or "__pycache__" in f.parts:
                continue
            if any(re.search(x, str(f.relative_to(src_dir))) for x in exclude):
                continue
            add(f, repo, f"{dst_dir}/{f.relative_to(src_dir)}", **kw)

    R = PROJ / "revision"
    # ---------------- scRNA-seq repository = full project code tree (original + revision), Xenium repo excluded
    add(R / "README.md", "sc", "revision/README.md")
    add(R / "run_all.sh", "sc", "revision/run_all.sh")
    # 66-68: journal forms (reporting summary, software checklist) and an alternative release builder; not analysis code
    add_dir(R / "scripts", "sc", "revision/scripts", {".py", ".R", ".html"},
            exclude=[r"^6[678]_(reporting_summary|software_checklist|build_code_release)\.py$"])
    add_dir(R / "slurm", "sc", "revision/slurm", {".sbatch", ".sh"})
    add_dir(R / "notebooks", "sc", "revision/notebooks", {".ipynb", ".py"})
    add_dir(R / "env", "sc", "revision/env", {".yml"})
    add_dir(R / "reports", "sc", "revision/reports", {".md"}, exclude=[r"^manuscript_edit_instructions"])
    add_dir(R / "reports" / "color_maps", "sc", "revision/reports/color_maps", {".py", ".json"})
    keep_scratch = ["getlibs.py", "extract_qc_obs.py", "inspect_obs.py", "inspect_qc_objects.py",
                    "astro_counts_rowmatch.py", "38d_summary.py", "check_astro_lt2.py", "check_astro_lt_edtables.py",
                    "gen_match.py", "lbcheck.py", "liana_check.py", "th_peek.py", "upr_check.py", "xen_look.py",
                    "run_f08.py", "run_f17.py", "scan_ids.py", "check_codes.py", "fontcheck.py", "srcfont.py"]
    for f in keep_scratch:
        add(R / "scratch" / f, "sc", f"revision/scratch/{f}")
    # genetics_uk_import/ (metadata consolidation from biobank reports, unpublished genetics) is NOT published:
    # it embeds identifiers of donors outside the key and clinical report text. Kept in the project + backup.

    S = PROJ / "sc_exploration"
    add_dir(S, "sc", "sc_exploration", {".ipynb", ".py", ".sbatch"})
    add_dir(S / "prior_tests", "sc", "sc_exploration/prior_tests", {".ipynb"}, exclude=[r"-Copy1\.ipynb$"])
    J = S / "juanma_original_code"
    add(J / "README.md", "sc", "sc_exploration/juanma_original_code/README.md")
    add(J / "OPEN_ITEMS.md", "sc", "sc_exploration/juanma_original_code/OPEN_ITEMS.md")
    add_dir(J / "notebooks", "sc", "sc_exploration/juanma_original_code/notebooks", {".ipynb"})
    add_dir(PROJ / "ngs_exploration", "sc", "ngs_exploration", {".ipynb"})
    add(PROJ / "README.md", "sc", "docs/PROJECT_MAP_2026-10-16.md")
    add(PROJ / "revision_action_plan.md", "sc", "docs/revision_action_plan_2026-10-13.md")
    add(PROJ / "gloscope.yaml", "sc", "envs/gloscope.yaml")

    # ---------------- Xenium repository: pending local work + spatial revision code
    add(XEN_LOCAL / "src/pd_analysis/__init__.py", "xe", "src/pd_analysis/__init__.py")
    add(XEN_LOCAL / "src/pd_analysis/composition.py", "xe", "src/pd_analysis/composition.py")
    add_dir(XEN_LOCAL / "notebooks/6_reviewer_response_figures", "xe", "notebooks/6_reviewer_response_figures", {".ipynb"})
    add_dir(XEN_LOCAL / "notebooks/6_reviewer_response_figures/_scratch", "xe",
            "notebooks/6_reviewer_response_figures/_scratch", {".py", ".sbatch"})
    add(PROJ / "st_exploration/dep_spatial/dep4_3_svg_analysis.ipynb", "xe", "notebooks/other_analysis/dep4_3_svg_analysis.ipynb")
    xen_scripts = ["common.py", "style.py",
                   # Xenium only
                   "19b_xenium_sources_of_variation_v2.py", "27a_spatial_prepare.py", "27_spatial_multipanel.py",
                   "32a_xenium_vascular_proximity.py", "44a_xenium_neurons_prepare.py", "44b_xenium_neurons_summary.py",
                   "45_spatial_group_pd_enrichment.py", "50a_xenium_domains_prepare.py", "50b_fig1fgh_figure.py",
                   "56_ed3d_xenium_modules_pd_vs_control.py", "64_fig2d_3d_xenium_gm_composition.py",
                   # snRNA-seq vs Xenium
                   "21_ventricle_niche.py", "26a_panel_sufficiency_snrna.py", "26b_panel_transfer_xenium.py",
                   "26c_panel_sufficiency_figure.py", "32c_vascular_immune_figure.py", "48_fig1d_summary.py",
                   "49a_fig1bc_prepare.py", "49b_fig1bc_figure.py", "53_fig4bef_figure.py",
                   "63_xenium_snrna_frequency_agreement.py", "60_export_color_maps.py"]
    for f in xen_scripts:
        add(R / "scripts" / f, "xe", f"revision/scripts/{f}")
    # (63a-c drive the snRNA-seq label-transfer chain; they stay in the snRNA-seq repository only)
    for f in ["run_py.sbatch", "44_xenium_neurons_array.sbatch", "63_xenium_snrna_frequency_agreement.sbatch"]:
        add(R / "slurm" / f, "xe", f"revision/slurm/{f}")
    for f in ["6_xenium_panel_sufficiency_run.py", "6_xenium_panel_sufficiency.sbatch"]:
        add(S / f, "xe", f"revision/sc_exploration_panel_checks/{f}")
    # ---------------- hand-written documentation and tools (pd_repos_integration/_docs, _tools)
    for repo, root in [("sc", WORK / "_docs/sc"), ("xe", WORK / "_docs/xe")]:
        for f in sorted(root.rglob("*")):
            if f.is_file():
                add(f, repo, str(f.relative_to(root)), doc=True)
    for f in ["sync_to_repos.py", "verify_equivalence.py", "build_catalogue.py"]:
        add(WORK / "_tools" / f, "sc", f"tools/{f}", doc=True)
    return P


XE_GITIGNORE_ADD = ["config/donor_codes.tsv", "revision/results/", "revision/figures/", "revision/logs/",
                    "revision/env/fonts/", "notebooks/6_reviewer_response_figures/*.pdf",
                    "notebooks/6_reviewer_response_figures/*.csv", "notebooks/6_reviewer_response_figures/_scratch/*.txt",
                    "notebooks/6_reviewer_response_figures/_scratch/*.png", "notebooks/6_reviewer_response_figures/_scratch/*.pdf",
                    "notebooks/6_reviewer_response_figures/_scratch/*.csv"]
JUANMA_NOTE = ("> **Public repository copy.** The notebooks are as received, with one exception: "
               "`Glia_Braak_association_analysis.ipynb` excludes one donor outside the study by brain-bank ID; that ID is now "
               "looked up from the private key (`docs/DONOR_IDS.md`), so its md5 differs from `MD5SUMS.txt`, which is "
               "not published together with the received zip. Paths in the text below refer to the project folder.\n\n")


def post_sync():
    gi = XE_REPO / ".gitignore"
    lines = gi.read_text().splitlines()
    add = [l for l in XE_GITIGNORE_ADD if l not in lines]
    if add:
        gi.write_text("\n".join(lines + ["# added for the revision code (2026)"] + add) + "\n")
    jr = SC_REPO / "sc_exploration/juanma_original_code/README.md"
    t = jr.read_text()
    if not t.startswith("> **Public repository copy."):
        first, rest = t.split("\n", 1)
        jr.write_text(first + "\n\n" + JUANMA_NOTE + rest)


# The work is cited as the preprint (Research Square, doi:10.21203/rs.3.rs-9520754/v1) (decision 2026-12-01):
# mentions of the journal submission in published code/text are made neutral.
JOURNAL_SUBS = [tuple(x) for x in json.load(open(KEY_TSV.parent / "journal_subs.json"))]   # (old, new) pairs, private


def journal_neutral(text):
    n = 0
    for a, b in JOURNAL_SUBS:
        n += text.count(a)
        text = text.replace(a, b)
    return text, n


# ----------------------------------------------------------------------------------------------- run
def main(dry=False):
    repos = {"sc": SC_REPO, "xe": XE_REPO}
    rows = {"sc": [], "xe": []}
    problems = []
    for src, repo, rel, kw in plan():
        if not src.exists():
            problems.append(f"missing source: {src}")
            continue
        dst = repos[repo] / rel
        ext = src.suffix
        notes = []
        if kw.get("doc") and "_tools" in str(src):
            data = src.read_bytes()   # tooling: published verbatim (contains no IDs; it reads the private key)
        elif ext in NB_EXT:
            out, notes = transform_nb(rel, src.read_bytes(), strip_all=kw.get("strip_all", False))
            data = out.encode()
        elif ext in CODE_EXT and ext != ".html":
            text = src.read_text()
            lang = "R" if ext == ".R" else ("py" if ext == ".py" else "sh")
            if lang == "sh":
                text, notes = transform_text(rel, text)
            else:
                text, notes = transform_code(rel, text, lang)
            data = text.encode()
        elif ext in TEXT_EXT or ext == ".html":
            text, notes = transform_text(rel, src.read_text())
            data = text.encode()
        else:
            data = src.read_bytes()
        if ext in CODE_EXT | TEXT_EXT and not (kw.get("doc") and "_tools" in str(src)):
            t2, nj = journal_neutral(data.decode())
            if nj:
                data = t2.encode()
                if ext == ".py":
                    compile(t2, rel, "exec")
                notes = list(notes) + [f"{nj} journal/manuscript-number mention(s) -> neutral wording (cited as preprint)"]
        if not dry:
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(data)
            if ext == ".py":
                try:
                    py_compile.compile(str(dst), cfile=tempfile.mktemp(suffix=".pyc"), doraise=True)
                except py_compile.PyCompileError as e:
                    problems.append(f"compile error {rel}: {e}")
            left = scan_left(dst)
            if left:
                problems.append(f"raw IDs left in {rel}: {sorted(set(left))[:10]}")
        rows[repo].append(dict(path=rel, source=str(src.relative_to(PROJ)) if PROJ in src.parents else str(src),
                               md5_source=md5(src), md5_published=hashlib.md5(data).hexdigest(),
                               changes="; ".join(notes) or "verbatim copy"))
    for repo, rs in rows.items():
        if dry:
            continue
        with open(repos[repo] / "PROVENANCE.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rs[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rs)
    print({k: len(v) for k, v in rows.items()}, "files;",
          {k: sum(r['changes'] != 'verbatim copy' for r in v) for k, v in rows.items()}, "changed")
    # post_sync (README note, .gitignore) is applied by restructure.py on the real repositories
    for p in problems:
        print("PROBLEM:", p)
    return 1 if problems else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry", action="store_true")
    sys.exit(main(ap.parse_args().dry))
