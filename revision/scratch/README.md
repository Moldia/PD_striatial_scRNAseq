# revision/scratch

These are ad-hoc helper and check scripts written during the revision. They are not pipeline steps, but some of them make inputs or did checks that the response cites. Google-Doc editing helpers and backups were not published; they are kept in the project folder.

| script | role |
|---|---|
| `getlibs.py` | **Needed.** Downloads the Enrichr gene-set libraries (GO BP 2023, Reactome 2024, Hallmark 2020, KEGG 2021, WikiPathways 2024) to `results/30_astro_microglia_unbiased/gene_sets/` and the gseapy cache. Run it before steps 30b, 32b, 32e, 43, 22b, 24d, 35a_reactivity, 35e, 36c, 28_fig4_de, 58. |
| `extract_qc_obs.py`, `inspect_obs.py`, `inspect_qc_objects.py` | Look at the QC columns of the snRNA-seq objects (Extended Data Fig. 1A question). |
| `astro_counts_rowmatch.py`, `38d_summary.py` | Checks behind the counts-layer audit and the sex-label check (step 38). |
| `check_astro_lt2.py`, `check_astro_lt_edtables.py` | Checks of the astrocyte label-transfer fix and its effect on the tables. |
| `gen_match.py` | Matches genetics records to donors (step 39). |
| `lbcheck.py`, `upr_check.py`, `th_peek.py`, `liana_check.py`, `xen_look.py` | Quick looks at the LB stage, UPR scores, TH data, LIANA ranks and Xenium objects. |
| `run_f08.py`, `run_f17.py` | Redraw single report figures (`10_report_figures.py` F08, F17). |
| `scan_ids.py`, `check_codes.py` | Audits that no figure or table shows a brain-bank ID. |
| `fontcheck.py`, `srcfont.py` | Font audits of the figure PDFs (Arial, editable text). |
