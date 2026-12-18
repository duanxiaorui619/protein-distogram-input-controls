# Historical replay guide

For **How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation**, use the [current guide](../validation/README.md). All commands below refer to the older exploratory analysis. Run them from the repository root of the current branch. The archived [v1.0.1 tag](https://github.com/duanxiaorui619/protein-distogram-input-controls/tree/v1.0.1) retains its original layout and has no later path corrections.

## Saved effects

Use the same Python 3.12 environment as the current statistical checks.

```sh
python -m pip install -r requirements.txt
python -B -X utf8 code/replay/run_all.py
```

The script checks 122 historical files against [the public replay inventory](../reproduction/historical.sha256), recalculates the three families and compares their means, interval endpoints and all 10,000 draws per family with the archived records. See `reproduction/output/replay/REPLAY_COMPARISON.csv`. Optional `--plots` requires Matplotlib and produces diagnostic histograms.

| Historical family | Mean (nats) | 95% interval |
|---|---:|---|
| P1 · FHS constant minus native | +0.0301 | [0.0165, 0.0442] |
| P2 · FHS shuffled minus original | +0.0441 | [0.0368, 0.0510] |
| P3 · recent-PDB constant minus native | +0.0644 | [0.0502, 0.0809] |

P3 uses three pass labels inferred from record order. They cannot establish three independent training seeds. The historical recent-PDB sample differs from the holdout in the current paper. See the [data dictionary](DATA_DICTIONARY.md) for the earlier definitions.

## Historical weights

Use the Python 3.11 environment with NumPy and PyTorch in the [scoring guide](../validation/README.md#score-from-model-weights). The first command runs CPU forwards with one thread. It checks the input sequence and checkpoint hashes before comparing each of 18 outputs with the initial CPU record. The second is a single-model example.

```sh
python -B -X utf8 code/replay/run_models.py
python -B -X utf8 models/loader/load_model.py --role pairtrack_fullAA --seed 20261023 --fasta models/examples/example.fa
```

The original FASTA file was absent from the public packet. The [restored example](../models/examples/example.fa) uses the 133-residue sequence from PDB 1JOT chain A in [the current chain list](../validation/S5/data/chains.csv). Its sequence hash matches the [historical ledger](../results/model_checks/INFERENCE_LEDGER.csv). The FASTA header and wrapping are for convenience. The saved CPU ledger is distinct from the earlier external example output described in [LIMITATIONS.md](LIMITATIONS.md). The latter had a maximum logit discrepancy of about 0.00067 and is unavailable for direct comparison. Exact hashes can vary across backends.

## Other historical files

* `python -B -X utf8 code/replay/run_documents.py` reports hashes for the two historical Markdown sources. It does not generate or certify a submitted manuscript.
* `python -B -X utf8 figures/source/build_peerj_figures.py` redraws the earlier Figures 1 and 2 in `reproduction/output/historical_figures/`. This optional renderer needs NumPy, pandas, PyMuPDF, Pillow and the Arial regular, bold, italic and bold italic TTF files. Set `FIGURE_FONT_DIR` if needed. Current figures use a different renderer under S4.
* The three PowerShell launchers in [reproduction](../reproduction/) call these replay, model and document scripts using the active Python. Outputs are separate from the original reference files. Use a clean working directory for each run to retain previous outputs.
* `docs/PACKET_MANIFEST.csv`, `docs/FILE_CATALOG.csv`, the environment notes, old model inventories and `reproduction/records/` describe a larger historical packet. Numbered directories such as `04_data` and absolute paths in those records refer to that packet. Its checksums may differ from those of public CSV exports. Use the current public inventory for the replay above.
* Development scripts, old evaluation and training code and the historical figure sources are provenance records. Some require private directory layouts or unavailable intermediate data. Do not launch them as a batch. The runnable entry points for this branch are listed here and in the current guide. The original historical training pipeline cannot be reconstructed in full.
