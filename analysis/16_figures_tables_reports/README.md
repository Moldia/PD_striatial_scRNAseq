# 16_figures_tables_reports

Assembly of figures, Supplementary Tables, colour maps and reports from the results (no new statistics).

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`10_report_figures.py`](10_report_figures.py) | revision | S. Marco Salas | Summary figures F01-F22 (+F17b) for the report from step 01-17 tables | 6D, 6F, ED1C, ED5I, ED7K, ED8A, ED8B, ED8C, ED8D, ED9A, ED10A, ED10B … | manuscript |
| [`11_build_report_html.py`](11_build_report_html.py) | revision | S. Marco Salas | Self-contained HTML of reports/REVISION_REPORT.md | — | infrastructure |
| [`15_build_deck.py`](15_build_deck.py) | revision | S. Marco Salas | Revision highlights deck (PDF + PPTX) | — | infrastructure |
| [`18_build_response_panels_html.py`](18_build_response_panels_html.py) | revision | S. Marco Salas | HTML page of every reviewer comment with traffic-light status and panels | — | infrastructure |
| [`18_response_panels_template.html`](18_response_panels_template.html) | revision | S. Marco Salas | HTML template for script 18 | — | infrastructure |
| [`25_assemble_response_figures.py`](25_assemble_response_figures.py) | revision | S. Marco Salas | Assemble Response Figures from panel PDFs (SPEC = composition/numbering) | — | infrastructure |
| [`33_reorganise_extended_data_tables.py`](33_reorganise_extended_data_tables.py) | revision | S. Marco Salas | Split original 72-sheet ED workbook into ED Tables 1-8 with legend sheets + index | ST2 | manuscript |
| [`33b_new_extended_data_tables.py`](33b_new_extended_data_tables.py) | revision | S. Marco Salas | ED Tables 9-11 (astro-micro correspondence, LIANA, vascular/immune) | ST9 | manuscript |
| [`34f_integrated_figures.py`](34f_integrated_figures.py) | revision | S. Marco Salas | Re-run 10's cross-dataset figures with Menon 2026 into figures/34_integrated | — | manuscript |
| [`47_figure_mockups.py`](47_figure_mockups.py) | revision | S. Marco Salas | Mock-ups of main/ED figure layout (rev/orig/redo/new/stale boxes) + RESPONSE_ONLY page | — | infrastructure |
| [`60_export_color_maps.py`](60_export_color_maps.py) | revision | S. Marco Salas | Export manuscript colour codes (snRNA + Xenium) as xlsx/json/py | — | infrastructure |
| [`62_extended_data_tables_revision.py`](62_extended_data_tables_revision.py) | revision | S. Marco Salas | Build Supplementary Tables 1-21 (legend sheets, anonymised) from results + copied ED Tables 2-12 | — | manuscript |
| [`99_check_figure_pdfs.py`](99_check_figure_pdfs.py) | revision | S. Marco Salas | Audit figure PDFs: embedded fonts, Type 3, non-Arial, outlined text | — | infrastructure |
| [`_build_notebooks.py`](_build_notebooks.py) | revision | S. Marco Salas | Builds the executed notebooks of steps 01–09 and 19 | — | response-only |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
