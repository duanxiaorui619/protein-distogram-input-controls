# Protein distogram input controls

**How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation**  
Rui Duan · College of Chemistry, Beijing Normal University

This repository accompanies a comparison of two protein distance predictors. One receives the amino acid sequence. The other receives a repeated token and retains chain length and position. On the 300-chain holdout, the mean loss gap narrowed between epochs 20 and 40 even though **both losses increased**. The contact calibration ranking also depended on whether residue pairs were pooled across chains.

## Reproduce the current paper

[Download this branch as a ZIP](https://github.com/duanxiaorui619/protein-distogram-input-controls/archive/refs/heads/main.zip) and extract it, or clone the repository. Open a terminal in the directory containing `requirements.txt` and `validation/`. In a clean Python 3.12 environment, run

```sh
python -m pip install -r requirements.txt
python -B -X utf8 validation/reproduce.py
```

This CPU route uses the saved data. After installation it needs no network access, account, GPU or model training. It verifies checksums, replays selection from recorded search results, recomputes losses and intervals, and checks the numbers used in the main plots and tables. Look for the final **PASS** line. To include all ten figures, run the second command with `--figures`. The plots go to `validation/review/S4/rendered/`.

| Check | Expected result | Source |
|---|---|---|
| Sequence advantage, Table 2 and Figure 2 | +0.07470 at epoch 20 and +0.03682 at epoch 40, in nats | [Losses and intervals](validation/review/S3/README.md) |
| Paired change, Figures 2 and 3 | −0.03789 nats, 95% interval [−0.05884, −0.02061]. Of 300 chains, 150 declined and 150 increased. | [Per-chain plot values](validation/review/S4/figures/Figure3_AB.csv) |
| Contact calibration, Table 3 | Lower pooled error for the control, lower mean within-chain error for native input. Two of three seeds showed this reversal. | [Calibration by seed](validation/review/S3/calibration.csv) |
| Independent scoring from weights | 13,344 Pair-track scores and 36,000 contact-bin rows in the reference GPU environment | [Setup and numerical limits](validation/README.md#score-from-model-weights) |

These examples use Pair-track trained on 1,024 chains and the independent holdout. The calibration comparison uses epoch 20. The [reviewer guide](validation/README.md) also covers the 1,536-chain training set, historical controls, data dictionaries and troubleshooting. CPU inference can differ from the GPU reference even when all file checks pass.

## Which version should I use?

* **Current paper.** [validation/](validation/) contains the material for this study. Its [cited snapshot](https://github.com/duanxiaorui619/protein-distogram-input-controls/tree/eb759dee4171836e01f26221dc83a9f1af741285/validation) corresponds to commit `eb759dee4171836e01f26221dc83a9f1af741285`. The cited snapshot preserves the scientific inputs and analysis code. For the final artwork, use this branch or the two journal archives. The 179 files in `validation/review/` and `validation/S5/` match the extracted journal archives. The two plotting scripts, S4 guide and checksum inventory differ from the cited snapshot. The recorded values, tables, model weights and statistical calculations are unchanged. The cited snapshot predates the one-command runner. [Commands for that snapshot](validation/README.md#use-the-cited-snapshot-or-the-journal-archives) work without it.
* **Earlier exploratory work.** The [v1.0.1 tag](https://github.com/duanxiaorui619/protein-distogram-input-controls/tree/v1.0.1) and [Zenodo archive](https://doi.org/10.5281/zenodo.24051170) predate this validation. The earlier recent-PDB set and the current holdout are different groups of 300 chains. The top-level `code/`, `data/`, `models/`, `figures/`, `docs/`, `results/`, `audit/` and `reproduction/` preserve the earlier analysis. Use the [historical replay guide](docs/REPRODUCE.md) for those directories. Historical paper drafts and figure numbers refer to that earlier work.

## Citation and reuse

Cite Rui Duan, *Data and code for How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation* (2026), with the GitHub URL and the exact commit used. Record the checkout commit as well if you use the new runner. The Zenodo DOI above covers the earlier release only.

[MIT](LICENSE) applies to code. [CC BY 4.0](LICENSE-DATA) applies to the data, tables, figures and weights. Please credit the Protein Data Bank and the original structure authors when using derived coordinates. Chain and entry identifiers are in [chains.csv](validation/S5/data/chains.csv).
