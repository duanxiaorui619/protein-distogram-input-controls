# Reproducing the distogram comparisons

**How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation**

The two journal archives expand to the two directories here. If you downloaded this repository, enter `validation/` directly. You do not need to extract additional files. Use a fresh checkout, preserve the directory names and run Python without optimisation. The original study at the repository root uses a different workflow.

| Question | Files and checks |
|---|---|
| Did the sequence advantage change? | [S3](review/S3/README.md) includes per-chain losses for both endpoints. For Table 2 and Figure 2, use Pair-track, 1,024 training chains and the 300-chain holdout. Pair inputs and endpoints within chains before averaging. |
| Why does calibration change with aggregation? | Use the epoch-20 contact bins in S3. Compare errors after pooling pairs with errors computed within each chain and then averaged (Table 3). |
| How were samples and weights chosen? | [S5](S5/README.md) includes processed sequences, coordinates, selection records, model states and training and scoring code. |
| Which source files produced the graphics? | [S4](review/S4/README.md) gives the current plotting inputs and code. [S1](review/S1/README.md) and [S2](review/S2/README.md) document historical results and their mapping to the current analyses. |

Open [the data guide](review/README.md) or open `review/START_HERE.html` locally for searchable file and field definitions. The 300 chains in the historical recent-PDB sample differ from the 300 in the independent holdout.

## Recalculate from saved values

In a clean environment with Python 3.12 (tested with 3.12.14), run:

```sh
python -m pip install numpy==2.3.5 reportlab==4.4.9
python -B -X utf8 review/check_all.py
python -B -X utf8 S5/verify.py
cd review/S4
python -B -X utf8 plot_main.py
python -B -X utf8 plot_supplement.py
cd ../..
```

The scripts check file integrity and saved analyses, replay selection from recorded search results and draw three main and seven supplementary figures. For the primary comparison, expect a mean change of −0.03789 nats (95% cluster bootstrap interval −0.05884 to −0.02061). The advantage fell in 150 chains and rose in 150. Calculate the change before rounding.

## Score the frozen predictors

Use a separate Python environment. The reference run used Python 3.11.13, NumPy 2.2.6 and PyTorch 2.5.0 with CUDA 12.4. Install the appropriate [PyTorch build](https://pytorch.org/get-started/previous-versions/) for your machine. For CPU execution append `--device cpu` to each command. See [the scoring notes](S5/README.md) for numerical tolerances and optional training.

```sh
python -B S5/score.py
python -B S5/score.py --full
python -B S5/train.py --check
python -B S5/train.py --check --model base --n 1024
```

The small run tests 72 scores. The full run checks 13,344 Pair-track scores and 36,000 contact-bin rows. It also checks that 12 historical Base states load. Base comparisons use saved band losses. The training checks evaluate the objectives without updating weights. These tests do not repeat the original database search, retrain the models or recreate every historical pair prediction. Numerical differences across devices can affect bin assignments.

The repository licences apply to the code and data. Please credit the original PDB entries and their depositors when reusing structural data.
