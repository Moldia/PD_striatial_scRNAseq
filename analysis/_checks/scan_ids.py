import re,sys
# public repository: raw brain-bank donor IDs are looked up in the private key config/donor_codes.tsv (docs/DONOR_IDS.md)
import csv as _csv, pathlib as _pl
_key = next(p / 'config' / 'donor_codes.tsv' for p in _pl.Path(__file__).resolve().parents if (p / 'config' / 'donor_codes.tsv').exists())
raw = {r['code']: r['raw_id'] for r in _csv.DictReader(open(_key), delimiter='\t')}.__getitem__
from pathlib import Path
import fitz
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
ids=[raw('A1'),raw('A2'),raw('A3'),raw('A4'),raw('A5'),raw('A6'),raw('A7'),raw('A8'),raw('A9'),raw('A10'),raw('B1'),raw('B2'),raw('B3'),raw('B4'),raw('B5'),raw('B6'),raw('B7'),raw('B8'),raw('B9'),raw('B10'),raw('C1'),raw('C2'),raw('C3'),raw('C4'),raw('C5'),raw('C6'),raw('C7'),raw('C8'),raw('C9'),raw('C10'),raw('D1'),raw('D2'),raw('D3'),raw('D4'),raw('D5'),'PD0','PDC0',raw('E9'),raw('N1'),raw('N2'),raw('N3'),raw('N4')]
pat=re.compile(r'(?<![\d.])('+'|'.join(ids)+r')')
for pdf in sorted(Path('figures').rglob('*.pdf')):
    t=''.join(p.get_text() for p in fitz.open(pdf))
    hits=sorted(set(pat.findall(t)))
    if hits: print(pdf, len(hits), hits[:8])
