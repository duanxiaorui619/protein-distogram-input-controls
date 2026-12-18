# S4 | Revised figures and table panels

This is the source set for the current numbering. For the earlier files and their original numbering see Supplementary Data S2. For calculations from scores see Supplementary Data S3.

## Inspect or reproduce

1. Run `python verify.py` from this folder to check the 61 scientific CSVs and cross-check selected estimates. Only the Python standard library is used.
2. For plotting, use Python 3.10 or later with NumPy and ReportLab. The tested versions were Python 3.12.14, NumPy 2.3.5 and ReportLab 4.4.9. If missing, install the libraries in your chosen environment with `python -m pip install numpy reportlab`.
3. Run `python plot_main.py` and `python plot_supplement.py`. Each writes PDF and SVG files in rendered/ and replaces previous outputs of the same name there. Expect 3 main figures and 7 supplementary figures in each format. No training or network calls are made by the scripts. Use a clean working copy and run without Python optimisation flags.
4. Arial regular and bold give the original typesetting. The scripts also look for Liberation Sans and DejaVu Sans. If necessary, point FIGURE_FONT_DIR to the folder with the two font files. Fonts are not redistributed. SVG readers may substitute fonts. Typesetting can vary with the font or library version. For exact layout comparisons prefer the PDF.

## Artwork and version

These scripts draw the final artwork using the same 10 input CSVs and 51 table panels as the earlier release. Use Arial for the reference layout. The indigo circles and teal diamonds distinguish the two sets in the main comparisons. The manuscript and supplement contain the formatted tables. The table CSVs preserve their contents without styling.

For the optional graphical abstract, install Pillow and run `python plot_main.py --graphical-abstract` from this directory. This writes the three main figures and `rendered/Graphical_Abstract.png`. It needs the sibling `S3/scores.csv` and `S3/calibration.csv`. The ten numbered figures do not require Pillow.

## Find a result

- Figure 1 and Figure S1 are input and design schematics. Their labels and illustrative segment are specified in the corresponding plot programs. The letters are schematic. No example structure is selected by the code.
- Main Figure 2 uses figures/Figure2.csv, and Figure 3 uses Figure3_AB.csv and Figure3_C.csv. In Figure3_AB.csv filter set to Holdout. Count negative D_nats values and take the mean over **all** rows. There should be 150 declines among 300 chains, with mean −0.03789 nats. Each row already averages three seeds. Join sample_id to S3/samples.csv to identify the chain.
- Supplementary Figure S2 uses FigureS2.csv and means from FigureS3_intervals.csv. S3 uses the latter and FigureS3_points.csv. P3 is the historical recent-PDB group. Its three inferred pass labels do not establish three independent training runs.
- Supplementary Figures S4, S5 and S6 are redraws of values in earlier figures and captions. Their full upstream inventories were unavailable. S7 comes from archived component records. Its first panel uses squared angstroms, the second is dimensionless. Keep them separate. Zeros are floored for display only.
- Open TABLE_NOTES.md for panel links and table-specific conditions. Names such as tables/TableS9D.csv denote the displayed panel, not a data package. FILES.csv identifies purpose, grain, key and row count. FIELDS.csv specifies the columns, units, missing-value conventions and examples. Key columns in FILES.csv are space-separated. Documentation and scripts have no record count.

## Precision and missing values

The tables preserve display strings such as Unicode minus signs, comma grouping, confidence intervals, slashes and dashes. Load them as text. A dash is not a measured zero. A missing arm cannot support a comparison. Contrast columns were calculated before rounding and may differ from subtractions on the displayed means. The revised figure inputs retain their underlying numeric precision. The table panels contain display values. Recompute the endpoint contrasts from the individual observations in S3. In FHS, clusters are historical isolation groups that combine sequence and record links. The independent holdout has one chain per sequence cluster.
