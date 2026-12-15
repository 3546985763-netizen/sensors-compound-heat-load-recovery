# Manuscript presentation code

`prepare_data.py` maps statistical CSV rows into the five forest/summary plotting tables. The editable recipes are in `figures.py` and `supplementary_figures.py`. `render_figures.py` applies the manuscript axes geometry and legend offsets. The three separately drawn supplementary figures use archived event-level predictions (S1) and the regenerated results for both bootstrap intervals (S4) and relief (S7).

`tables.py` exports LaTeX fragments. Tables 1–2 format the frozen DSAR records. Tables 3–4 preserve the manuscript text and substitute values from the re-run. Tables S1–S7 select and format the relevant CSV rows.

For the default workflow, run `python code/reproduce.py present --alignment legacy` from the repository root after the statistics phase. The optional saved-prediction figure command is `python code/reproduce.py saved-dsar-figure`. The corresponding scripts write editable SVG and PDF. The Chinese manuscript copies retain their original figures; the regenerated figures and tables are separate artifacts.
