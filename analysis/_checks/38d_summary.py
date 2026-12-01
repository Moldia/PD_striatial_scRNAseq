import pandas as pd
# public repository: raw brain-bank donor IDs are looked up in the private key config/donor_codes.tsv (docs/DONOR_IDS.md)
import csv as _csv, pathlib as _pl
_key = next(p / 'config' / 'donor_codes.tsv' for p in _pl.Path(__file__).resolve().parents if (p / 'config' / 'donor_codes.tsv').exists())
raw = {r['code']: r['raw_id'] for r in _csv.DictReader(open(_key), delimiter='\t')}.__getitem__
s = pd.read_csv("results/38_counts_audit/sex_alignment_by_sample.csv")
b = pd.read_csv("results/38_counts_audit/sex_alignment_by_donor.csv")
print(b[b.Subject.astype(str) == raw("C3")].to_string())
f = s[(s.donor_sex == "F") & (s.Subject.astype(str) != raw("C3"))]
w = lambda d, c: (d[c] * d.n_nuclei).sum() / d.n_nuclei.sum()
print("female donors excl. C3, Y+ rate by population (X):")
print(f.groupby("population").apply(lambda d: round(w(d, "y_pos_rate"), 4), include_groups=False).to_string())
fa = f[(f.population == "Astrocytes") & f.y_pos_rate_layer.notna()]
print("female astro excl C3: X", round(w(fa, "y_pos_rate"), 4), "layer", round(w(fa, "y_pos_rate_layer"), 4))
a = s[(s.population == "Astrocytes") & s.y_pos_rate_layer.notna() & (s.n_nuclei >= 20) & (s.Subject.astype(str) != raw("C3"))]
a = a.assign(diff=(a.y_pos_rate_layer - a.y_pos_rate).abs())
print("astro samples with |layer - X| Y+ rate > 0.2:", int((a["diff"] > 0.2).sum()), "of", len(a))
print(a.sort_values("diff", ascending=False).head(8)[["donor", "sample", "donor_sex", "n_nuclei", "y_pos_rate", "y_pos_rate_layer"]].round(3).to_string(index=False))
print("female donors: n", b[b.donor_sex == "F"].shape[0], "male n", b[b.donor_sex == "M"].shape[0])
print(b[b.donor_sex == "F"].sort_values("y_pos_rate", ascending=False).head(4).round(4).to_string(index=False))
