# CMPB manuscript (article 2: counterfactual carotid twin)

Target: Computer Methods and Programs in Biomedicine. Author: David Hareva (UPH).

- `manuscript.md`: source text (pandoc markdown, citation keys from `refs.json`).
- `build.py`: numbers figures/tables, runs pandoc + citeproc (`elsevier-with-titles.csl`), styles the Word file
  (Times New Roman 12 pt, double spacing, line numbers) -> `manuscript.docx`.
- `build_refs.py`, `crossref_check.py`: reference metadata from Crossref (DOIs verified); `refs.json` is the cleaned CSL-JSON.
- `fig_pipeline.py`: Fig. 1 (run with ~/carotwin-work/figvenv); other figures are copied from `../../results/figures/`.

Numbers in the text come from `results/` (S1b, S2, S3, S4, S5, S6 reports). Once the author edits the .docx
by hand, the .docx becomes the master and should not be rebuilt from the markdown.

Submission files: `cover_letter.md` / `cover_letter.docx` (fill in [email] and [date]); vector artwork in `figures/submission/Fig1–6.pdf` (embedded fonts; the Sobol heatmap in Fig. 4 is a 300 ppi raster inside the PDF).
