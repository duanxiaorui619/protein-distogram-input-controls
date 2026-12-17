# Protein distogram input controls

**How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation**  
Rui Duan, College of Chemistry, Beijing Normal University

[Start with the validation data and code](validation/README.md) for the 300-chain holdout, the expanded training set, the reanalysis of 512 historical chains and the figures and tables. All paths in that guide are relative to `validation/`. Use the commit cited in the article for an exact snapshot.

## Historical analysis (v1.0.1)

The remainder of this page describes the earlier study, *How evaluation choices reshape input-control contrasts in protein distograms*. Its software, figures, sample names and verification limits refer to that version. In particular, the historical recent-PDB sample and the independent holdout are different sets of 300 chains.

[GitHub v1.0.1](https://github.com/duanxiaorui619/protein-distogram-input-controls/tree/v1.0.1) · [Zenodo v1.0.1](https://doi.org/10.5281/zenodo.24051170). The archive predates the new validation data and scripts.

| Directory | Contents |
|---|---|
| `data/reference/` | Saved scalar results for the three analysis families P1/P2/P3: per-protein effects, 10,000-replicate bootstrap estimates, primary results, interval provenance, seed variation, pairing audit, cluster influence and the long-format result table |
| `data/scalars/` | Per-protein audit tables for the frozen perturbation and external evaluation (P2, S2 corrected, recent-PDB per seed) |
| `data/manifests/` | FHS-512 manifest, training-set manifests (128/256/512/1024), dev66, external274 and the 300-chain recent-PDB manifest |
| `data/calibration/` | Calibration/ECE results table |
| `data/r0_source/` | R0 source tables used for the dependency and capacity checks |
| `data/external_volumes/` | SHA-256 and member indexes for the external ~20 GB prediction archives (not included) |
| `code/` | Training, evaluation, calibration, decoder, statistics, perturbation and replay scripts used for the study |
| `models/` | Model definition, strict loader, 24 configuration files and 18 unique frozen checkpoints (203,597 or 88,362 parameters) |
| `results/` | Generated replay tables, replay comparison, model-check ledger and one example run record |
| `figures/` | Figure source data and the script that produced the revised figures |
| `docs/` | Data dictionary, reproduction guide, limitations and supplementary material source |
| `reproduction/` | One-click replay/model/document scripts and reproduction-level declarations |
| `audit/` | Dependency-impact table, data-volume hashes and model-check report |

### Quick start (saved-result replay, no model inference)

```bash
python -m pip install -r requirements.txt
python code/run_all.py      # replays the saved scalar tables and reproduces the reported intervals
```

Expected: the three family intervals match the values in `data/reference/PRIMARY_RESULTS.csv` and the manuscript (P1 [0.0165, 0.0442], P2 [0.0368, 0.0510], P3 [0.0502, 0.0809]).

### Model loading check (functional check only)

```bash
python code/run_models.py   # strict-loads the 18 frozen checkpoints and runs one CPU forward each
```

This is a functional check. The saved example output was produced on a different backend and is **not** bitwise reproduced; see `docs/LIMITATIONS.md`.

### Data and code roles

- **Raw data**: public Protein Data Bank entries and the saved scalar tables in `data/`. No human or animal data were generated.
- **Large prediction archives**: five external `DATA_BUNDLE_*.zip` archives (~18.8 GiB) are **not** in this repository. They belong to an unexecuted confirmation stage and are not required for any reported table or figure. Their SHA-256 hashes and member indexes are in `data/external_volumes/`.
- **Historical training**: the original GPU runs are not re-run here; the frozen checkpoints and the saved results are provided so that the reported tables and figures can be replayed.

### Reproduction levels

- **L1 — saved-result replay and figures: PASS** (the three bootstrap families match the archived values).
- **L2 — model loading/functional inference: functional PASS; saved-example fidelity NOT_ESTABLISHED** (backend differences).
- **L3 — full historical training: NOT_AVAILABLE / NOT_REPRODUCED.**

See `docs/LIMITATIONS.md` and `reproduction/REPRODUCTION_LEVELS.md`.

### License

- Code: MIT (`LICENSE`).
- Data, tables, figures and model weights: Creative Commons Attribution 4.0 International (`LICENSE-DATA`).
- Derived coordinates originate from public Protein Data Bank entries; attribution to the PDB and the original structure authors is requested.

### Citation

For the historical analysis, cite the archived release DOI above. For the validation study, cite the exact GitHub commit used.
