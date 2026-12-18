# Reproducing the distogram comparisons

**How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation**

Start with the [repository overview](../README.md). The analysis starts from processed public PDB chains and fixed model outputs. The optional scoring test starts from model weights. These answer different reproducibility questions.

## Quick check on a laptop

The commands in this section assume a current checkout, a fresh Python 3.12 environment and the **repository root** as the working directory. Only the first command needs network access. Python 3.12.14, NumPy 2.3.5 and ReportLab 4.4.9 were used to test this route. Run without `-O` or `PYTHONOPTIMIZE`, since some checks use assertions.

```sh
python -m pip install -r requirements.txt
python -B -X utf8 validation/reproduce.py
```

The runner invokes both original verification scripts, then joins the packages by sample and run identifiers. It checks membership, full-sequence masks, eligible pair counts, all 812 rows in Figure 3A–B, the six seed means in Figure 3C, Figure 2, Table 2, the holdout rows of Table 3 and Tables S3–S5. It stops on a failed check. The last line starts with `PASS: current study`. This route requires neither PyTorch nor a new fit.

Add `--figures` to the second command to generate three main and seven supplementary figures in PDF and SVG under `validation/review/S4/rendered/`. Existing plots there are replaced. The scripts use Arial, Liberation Sans or DejaVu Sans. Set `FIGURE_FONT_DIR` to the folder containing regular and bold faces if detection fails. Font substitution may alter line breaks. For the optional graphical abstract, follow the [S4 instructions](review/S4/README.md#artwork-and-version).

## Use the cited snapshot or the journal archives

The [commit cited by the manuscript](https://github.com/duanxiaorui619/protein-distogram-input-controls/tree/eb759dee4171836e01f26221dc83a9f1af741285/validation) contains the original data and analysis scripts. It predates `reproduce.py` and the final figure styling. Use this branch or the current journal archives for the final artwork. The ten figure input files and all 51 table panels are identical across versions. Keep each version with its own checksum inventory. Download and extract the whole checkout, then enter `validation/`. Alternatively extract both journal archives into **one directory** and enter that directory. Check that `review/` and `S5/` are siblings. The first archive supplies `review/` and the second supplies `S5/`. Inside the archive directories, keep file names, line endings and case intact.

```sh
python -m pip install numpy==2.3.5 reportlab==4.4.9
python -B -X utf8 review/check_all.py
python -B -X utf8 S5/verify.py
cd review/S4
python -B -X utf8 plot_main.py
python -B -X utf8 plot_supplement.py
cd ../..
```

Look for `All four package checks passed.` and `PASS 9745 screened, 447 eligible, 331 components, 300 representatives.` The original checks and plots work without this branch's extra cross-checks. A checksum failure calls for a fresh extraction before any spreadsheet software opens or saves the CSVs. Do not regenerate the reference hashes to silence a failure.

## Find a result

Open `review/START_HERE.html` **locally after extraction** for a searchable file and field index. The CSV dictionaries work without JavaScript. S1 through S5 denote data packages. Figure S1 and Table S1 are separate items in the paper.

| Question | Where to look | What is verified |
|---|---|---|
| What are the inputs? | [S5 guide](S5/README.md), [chain records](S5/data/chains.csv) and [S3 membership](review/S3/membership.csv) | 1,024 original training chains plus 512 additions, 66 development chains, 512 historical evaluation chains and 300 holdout chains. Selection is replayed from recorded hits and eligibility decisions. |
| How do I recover the main contrast? | [S3 guide](review/S3/README.md), [intervals](review/S3/intervals.csv), [Table 2](review/S4/tables/Table2.csv) | For Pair-track, filter to Holdout and training size 1,024. Subtract native loss from constant loss at each epoch. Within each chain and seed subtract the epoch-20 contrast from the epoch-40 contrast, then average over seeds and chains. |
| Why are 150 increases consistent with a negative mean? | [Figure 3 data](review/S4/figures/Figure3_AB.csv) | The other 150 chains decreased by more on average. Use all 300 values, including both signs. The change of −0.03789 nats uses full precision. Subtracting the two printed endpoints gives a slightly different last digit. |
| How does calibration reverse? | [S3 calibration](review/S3/calibration.csv), [Table 3](review/S4/tables/Table3.csv) | At epoch 20, pooling before taking absolute errors gives 0.002734 native vs 0.001085 constant. Computing errors per chain then averaging gives 0.009581 vs 0.013244. Each rule uses the same predictions. |
| Which files underlie the other results? | [S4 plotting guide](review/S4/README.md) and [panel notes](review/S4/TABLE_NOTES.md) | 51 table panels and 10 figure input files. Figures 1 and S1 are schematics. Figures S4–S6 use archived summaries with incomplete upstream records. |
| Where are earlier controls documented? | [S1 paired reanalysis](review/S1/README.md) and [S2 historical figure sources](review/S2/README.md) | These preserve earlier numbering and analyses. For the current figure numbers use S4. |

The 19,488 score rows measure 812 chains repeatedly. The 13 intervals use 10,000 resamples of 223 historical groups or 300 holdout clusters. The independent holdout and historical FHS-512 evaluation share the original trained Pair-track predictors. Both training sizes use the same holdout. Only 16 of its 300 chains postdate the historical cutoff. Treat this as an evaluation on separately selected chains, not a strictly prospective sample of new releases.

## Score from model weights

Run the following from **inside `validation/`** or from the directory containing both extracted packages. Use a separate Python 3.11 environment. The reference run used Python 3.11.13, NumPy 2.2.6, PyTorch 2.5.0+cu124, CUDA 12.4 and an NVIDIA GeForce RTX 4060 Laptop GPU. On a compatible CUDA system the installation commands are

```sh
python -m pip install numpy==2.2.6
python -m pip install torch==2.5.0 --index-url https://download.pytorch.org/whl/cu124
python -B -X utf8 S5/score.py
python -B -X utf8 S5/score.py --full
```

The short test checks 72 scores and 240 contact-bin rows on four chains. The full test recomputes 6,144 historical and 7,200 holdout scores from 24 Pair-track checkpoints plus 36,000 holdout contact-bin rows. The reference rerun gave zero maximum discrepancy for losses and sums and no mismatched counts. All 12 Base states are loaded and shape-checked. The 6,144 Base scores are reconstructed from archived band losses in S3. They are outside the Pair-track inference count.

**CPU inference and numerical differences.** With a [CPU build of PyTorch](https://pytorch.org/get-started/previous-versions/), `python -B -X utf8 S5/score.py --device cpu` runs a strict comparison against GPU-generated records. A CPU trial completed all 72 scores but failed that comparison. The largest absolute differences were 0.0003872 in a loss and 0.0108741 in a bin probability **sum**, with no mismatched bin counts. The code retains the original 0.000002 limits and requires exact counts. A completed forward pass alone does not establish agreement. Record the device and package versions, inspect the first differing checkpoint and rerun on the reference configuration when comparing weights. For CPU-only statistical reproduction use the first section.

## Training and scope

```sh
python -B -X utf8 S5/train.py --check
python -B -X utf8 S5/train.py --check --model base --n 1024
```

These commands check the objectives without updating parameters. See [optional training](S5/README.md#optional-training) for a fresh fit from the supplied inputs. Its output is separate from the distributed checkpoints. A fresh fit may differ numerically. The public files do not include the original search databases, the entire network history or every per-pair logit. The checks therefore cannot repeat the full upstream search or establish bitwise retraining. The old Zenodo release and external prediction volumes are unnecessary for these steps.
