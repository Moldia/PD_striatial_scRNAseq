# Donor identifiers

The manuscript shows donors only by pseudonymised codes: A1–A10, B1–B10, C1–C10, D1–D10, E1–E10, F1–F6 for the 56 snRNA-seq donors, and N1–N4 for four Xenium-only donors. Donor × region units are written `E8_Caudate`, and Xenium replicates `A2C` / `A2P`. The data objects use the brain-bank IDs.

This public repository does not contain those brain-bank IDs or the key that links them to the codes. The code reads the key from a private file:

```
config/donor_codes.tsv          # tab-separated, columns: raw_id, code, note
```

- `analysis/_shared/common.py` loads it into `ANON_DONOR_IDS` (brain-bank ID → code; used by `anon()` / `anon_unit()` for every figure label). It also defines `raw(code)`, which does the reverse lookup. The location can be changed with the environment variable `PD_DONOR_CODES`.
- Wherever the working code compared data with a specific brain-bank ID, the published code calls `raw('<code>')` instead. Examples: the amyloid sensitivity analyses without donor E8; the TH sensitivity analysis without the caudate of A7; the original group labels in step 04. The result is the same value at run time.
- Notebooks, and scripts that do not import `common.py`, get a three-line lookup at the top that finds `config/donor_codes.tsv` in a parent folder.
- Codes `X1`, `X2` in the key are two donors outside the study cohort. They appear only in an ID audit and in the Braak notebook's exclusion list.
- Notebook outputs (tables, prints) that showed brain-bank IDs were removed; the code cells are unchanged. `PROVENANCE.tsv` lists those notebooks ("outputs stripped").

The key, the donor metadata sheet and the per-donor tables are available from the corresponding author on request, subject to the brain banks' data-sharing terms. Without the key, `common.py` gives a warning and the steps that do not label donors run as they are. A step that calls `anon()` or `raw()` stops with a `KeyError`.
