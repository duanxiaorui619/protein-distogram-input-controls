# Supplementary Data S2 — Historical figure sources

These files document the earlier artwork and its plotted values. The current manuscript redraws and renumbers the figures. The historical SVGs are reference images. This package does not contain the complete source set for the revised figures.

## Read-only check

Run the following from the directory containing this guide, using Python 3.10 or later and an unchanged package. The check uses only the standard library. No fonts, external packages, other datasets or network access are needed.

    python -I -B -X utf8 verify.py

The verifier checks the inventory, group sizes, identifiers, direction counts and full-precision means against PRIMARY_RESULTS.csv. It checks summaries of the nine displayed points to 10⁻⁸ nats because those points retain eight decimals. It checks stored interval order without regenerating the intervals. Expect these values and a final line starting with PASS S2.

| Family | Observations | Mean (nats) | In the historical ±0.3-nat window |
|---|---:|---:|---:|
| P1 | 512 | +0.03012382 | 501 |
| P2 | 512 | +0.04408442 | 506 |
| P3 | 300 | +0.06437275 | 287 |

If the check fails, compare the reported key or file with the supplied copy. Never replace a reference with an output from a failed run.

## Locate a plotted value

Use the family key to link the three contrast files. For example, filter Figure2_data.csv to P2_FHS_whole_shuffle. The 512 rows are repeat- and seed-averaged effects for individual proteins. Their mean matches the P2 row of PRIMARY_RESULTS.csv. The P2 rows in Figure3_seed_data.csv instead represent three training-seed means. Do not concatenate the individual and seed summaries. FigureS4_data.csv is a separate calibration audit.

| Historical figure | Current counterpart | Source and limitation |
|---|---|---|
| Figure 1 | Figure 1 and Supplementary Figure S1 | Input and architecture concepts, redrawn with a new evaluation diagram |
| Figure 2 | Supplementary Figure S2 | Figure2_data.csv and PRIMARY_RESULTS.csv. All 1,324 entries carry the stale label “Figure 1” in the figure column. Use the filename and family key. |
| Figure 3 | Supplementary Figure S3 | Figure3_seed_data.csv and PRIMARY_RESULTS.csv. Earlier Table S9a is now covered by Tables S3, S7 and S8. |
| Supplementary Figure S4 | Supplementary Figure S7 | FigureS4_data.csv, Table S13 and Note C |

Historical Table 2 estimates now appear in Table 2 for FHS epoch 20, Tables S7 and S8 for perturbations and historical external records, and Table S12 for interval versions. Historical Supplementary Figures S1–S3 became S4–S6 and do not have standalone source files here.

## How to read the files

Use FILES.csv for the purpose, key, row count and SHA-256 of each review file. Paths begin at this package root. A blank count means a non-CSV file. The inventory excludes its own digest. FIELDS.csv covers the CSV headers, including these two catalogues, and any JSON objects. Read text as UTF-8, accepting a leading byte order mark. Use a CSV reader with newline handling enabled and ignore empty physical lines. Keep identifiers as strings. Zero is a measured or recorded value. A missing field is never an instruction to impute zero.

The family codes preserve the historical naming. The word “primary” and the status labels in the archived records refer to that earlier report. The current primary comparison concerns the change on a separate 300-cluster holdout. That holdout is outside this package.

| Family | Difference in negative log-likelihood (nats) | Sampling unit |
|---|---|---|
| P1 | Constant minus native sequence at epoch 20 | 223 historical isolation groups containing 512 FHS proteins |
| P2 | Shuffled minus original input for the same frozen predictor | The same 223 historical isolation groups and 512 proteins |
| P3 | Constant minus native sequence on historical recent-PDB | 300 chains without known cluster labels |

FHS cluster identifiers refer to historical isolation groups. These combine sequence and record links, including chains from the same PDB entry. Resampling keeps all members of a group together. The separate independent holdout in S3 uses one representative per sequence cluster.

Positive values favour native or original input. Here fullAA means native sequence. The score averages pair losses within each nonempty sequence separation band (4–11, 12–23 and ≥24 residues) and weights the bands equally. Three recorded training seeds are averaged within each FHS protein. The three historical recent-PDB labels were inferred from saved pass order. Even where a field says “seed”, P3 contains no verification of independent training runs. Historical source names and digests can identify external records that are absent from the package.

## Objective discrepancies

FigureS4_data.csv has 2,016 components for eight calibration proteins, including 252 for 1QGP. The record key is the one-based row position after parsing with empty lines ignored. Method, sid, label and steps identify groups and repeat within the file. A physical component identifier was not retained. There are 151 exact zeros and 1,547 absolute gaps above 10⁻⁹. Method A has 1,440 records with objectives in Å². Method B has 576 records with dimensionless objectives. Keep the scales separate.

The historical display applied a floor of 10⁻¹⁸ before a base-10 logarithm. The data preserve the zeros. The 1QGP rows involve changes in targets, weights or starting references in addition to the comparison with optimiser returns. These gaps cannot establish convergence.

## Archived software

The read-only check imports none of the archived builders. The enlarged historical artwork used Python 3.14.0, NumPy 2.3.4, PyMuPDF 2.0 and Pillow 12.0.0 on Windows. The archived requirements file lists dependencies without version pins. The older two-figure builder is retained for provenance. The enlarged builder also uses local drawing helpers. Neither is the current manuscript renderer. Any optional regeneration requires prior source review, a fresh external output directory and available Arial regular, bold, italic and bold italic fonts. The local font override is FIGURE_FONT_DIR. Fonts are not bundled. Treat model_source_evidence.py as source text only.
