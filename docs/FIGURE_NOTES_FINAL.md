# Rendering the two historical figures

Use the [historical reproduction guide](REPRODUCE.md#other-historical-files) to render the original P1–P3 comparisons with the repository-relative version of [the drawing script](../figures/source/build_peerj_figures.py). For the current numbering and figures use [S4](../validation/review/S4/README.md).

| Historical figure | Input | Interpretation |
|---|---|---|
| 1 | [Figure1_data.csv](../figures/figure_data/Figure1_data.csv) | Per-protein differences in loss, by family |
| 2 | [Figure2_data.csv](../figures/figure_data/Figure2_data.csv) | Mean differences by seed or inferred pass |

The historical panels use the [original legends](FIGURE_TITLES_AND_LEGENDS.md). In Figure 2, hollow markers for recent-PDB denote inferred pass labels. They do not establish independently verified training seeds.

The renderer creates US Letter PDFs, 3,000-pixel-wide PNGs, SVGs and a layout report under reproduction/output/historical_figures/. The PDFs have wide margins around a centred panel. Use SVG for editable labels. PyMuPDF font mappings may change characters when copying text out of a PDF, and installed fonts can affect layout. The report beside the tracked SVGs refers to the historical build.

The [archived production record](https://github.com/duanxiaorui619/protein-distogram-input-controls/blob/v1.0.1/docs/FIGURE_NOTES_FINAL.md) retains the original layout measurements and file names.
