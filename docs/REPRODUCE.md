# Reproducing the reported tables and figures

## Requirements

- Python 3.11 (tested) with `requirements.txt` packages.
- No GPU is required for the saved-scalar replay; the model-check script can run on CPU.
- The historical training runs (L3) used PyTorch 2.5.0+cu124 on an RTX 4060 Laptop GPU and are **not** reproduced here.

## L1 — saved-result replay (tables, intervals, figures)

```bash
python -m pip install -r requirements.txt
python code/run_all.py
```

`run_all.py` reads the immutable scalar tables in `data/reference/` and `data/scalars/`, recomputes the three pre-specified percentile-bootstrap families (P1/P2/P3) and writes the replay outputs to `results/`. Expected values:

| Family | Mean (nats) | Current 95% interval |
|---|---|---|
| P1 FHS constant − fullAA | 0.0301 | [0.0165, 0.0442] |
| P2 FHS shuffled − original | 0.0441 | [0.0368, 0.0510] |
| P3 recent-PDB constant − fullAA | 0.0644 | [0.0502, 0.0809] |

The figure source data are in `figures/figure_data/`; `figures/source/build_figures.py` rebuilds the two main figures.

## L2 — model loading and functional forward

```bash
python code/run_models.py
```

This strict-loads the 18 frozen checkpoints in `models/checkpoints/` (12 pair-track/capacity + 6 base) and runs one CPU forward per model. The saved example output was produced on a different backend; the maximum absolute difference is 6.7e-4, above the 1e-5 fidelity threshold, so **saved-example fidelity is NOT_ESTABLISHED**. This is a functional check, not a bitwise reproduction.

## L3 — historical training

Not available. The original training data pipeline, GPU runs and full runtime identity cannot be reconstructed from this archive. The repository provides the training scripts, frozen weights and saved scalar results so that the reported tables and figures can be replayed, and the model definitions can be re-trained from scratch if a reader rebuilds the data pipeline from the public PDB.

## Note on paths

The original scripts were written for the author's local directory layout. To rerun a specific script, pass the manifest and output paths explicitly; the `data/` directory contains the manifests needed by the training and evaluation entries.
