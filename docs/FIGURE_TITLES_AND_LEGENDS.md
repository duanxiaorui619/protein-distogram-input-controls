> **Historical material (v1.0.1).** This document uses the earlier analysis, file layout and numbering. For the current paper use the [validation guide](../validation/README.md).

# Figure titles and legends (for PeerJ submission system)

PeerJ requires a title for every figure; the legend is optional but recommended. Paste the text below into the corresponding fields in the submission system, or keep it as the figure captions if the system asks for a single legend field.

## Figure 1

**Title:** Distributions of saved per-protein (per-chain) input contrasts.

**Legend:** Each panel shows the complete saved distribution of the per-protein (or per-chain) effect used as the primary unit before averaging: (A) FHS-512 constant minus fullAA, (B) FHS-512 shuffled minus original input, and (C) recent-PDB constant minus fullAA. The main panel shows a focused ±0.3-nat window (97.9%, 98.8% and 95.7% of the saved effects in A-C, respectively); the inset shows the complete distribution over its full observed range on a log10 count scale, so no observation is removed or clipped. The solid vertical line marks the saved mean; the grey band with dashed edges marks the current conditional 95% percentile interval (Table 2). Panel headers give n and the full observed range. Bars are counts of saved effects; the FHS panels contain 512 proteins and the recent-PDB panel 300 chains. The plotted values are saved scalar records, not new model evaluations.

## Figure 2

**Title:** Saved seed-mean contrasts across the three fixed families.

**Legend:** Points show the three saved seed-mean contrasts per family (A: FHS constant minus fullAA; B: FHS shuffled minus original; C: recent-PDB constant minus fullAA). Marker shape encodes the saved label (circle, 20261023; square, 20261024; triangle, 20261025). Filled markers denote recorded seed columns; open markers denote labels inferred from a frozen loop and are not independent training-seed replications (panel C). The black vertical tick marks the family mean and the grey bar marks its current 95% conditional percentile interval (Table 2). Three points per family describe the saved spread, not a population distribution of training seeds. The plotted values are saved scalar records, not new model evaluations (Table 2; Supplementary section "Current seed summaries").
