> **Historical material (v1.0.1).** This document uses the earlier analysis, file layout and numbering. For the current paper use the [validation guide](../validation/README.md).

# Limitations and reproduction boundaries

This archive supports the saved-scalar analyses reported in the paper. It does not claim full historical reproducibility. The following boundaries are part of the scientific record.

## Reproduction levels

- **L1 — saved-result replay: PASS.** The three bootstrap families replay from the saved scalar tables; the replay matches the archived reference within 9e-17 (tolerance 1e-12).
- **L2 — model loading/functional inference: functional PASS; saved-example fidelity NOT_ESTABLISHED.** All 18 frozen checkpoints strict-load and a CPU forward runs for each, but the saved example logits differ from the CPU forward (max absolute difference 6.7e-4 > 1e-5). This is a backend difference, reported rather than smoothed.
- **L3 — full historical training: NOT_AVAILABLE / NOT_REPRODUCED.**

## Known evidence boundaries

1. **Original CI generation chain is incomplete.** The MREV1 input packet (22,200,154 B, SHA-256 `5006f4af…`) and the original `revision_analysis.py` / `legacy_v15` scripts are not present in the working archive. The repository therefore provides the saved scalar tables and the replay code, not the original CI-generation pipeline.
2. **Saved example output is not bitwise reproducible.** It was produced on the historical CUDA backend; this archive's model check runs on CPU.
3. **The 18 frozen checkpoints cover the reported model families**, but intermediate training states and most of the 1,711 historical checkpoint files are not included.
4. **The ~20 GB prediction archives are excluded.** They belong to the A1P/A1R confirmation stage, which was **not started** (prerequisite failures: numerical step-stability audit and budget gates failed; no test structure was read). None of the reported tables or figures depends on these prediction archives. Their SHA-256 hashes and member indexes are in `data/external_volumes/`.
5. **Recent-PDB seed labels are inferred.** For the recent-PDB family, the three saved pass labels were inferred from a frozen loop and are not independent training-seed replications. The figure and Table 2 mark this explicitly.
6. **FHS was reused after its initial freeze**, so its analyses are exploratory; `data/manifests/FHS512_MANIFEST.csv` preserves the cluster assignments.
7. **Internal status files are not published.** The working archive contains internal handoff/decision records, including statements that were superseded (for example, a state file with `l1/l2 = FAIL` that conflicts with the clean-room report). Those records belong to the internal archive and are intentionally excluded from this public repository to avoid presenting stale status as a result.

## What can be reproduced from this repository

- The three primary intervals and their point estimates.
- The composition/position decomposition and the other archived controls (from the saved scalar tables).
- The ECE and contact-recovery tables.
- Both main figures from `figures/figure_data/`.

## What cannot be reproduced from this repository

- Bitwise historical model inference.
- The original training runs end-to-end.
- The original internal CI-generation path (missing input packet and analysis scripts).
