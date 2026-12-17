# Supplementary Data S5 | Model inputs, selection and scoring

## Choose a check

Extract Supplementary_Data.zip and Supplementary_Code.zip into one directory. It should contain review/ and S5/ side by side. Run the following commands there in a terminal with the relevant Python environment active. Keep the archives separate when extracting and preserve the directory names inside them. No database connection, training or external account is needed to verify the published scores. Run without Python's -O option. All paths below are relative to the extraction directory.

1. For the paper's statistical comparisons, follow review/START_HERE.html and run `python -B -X utf8 review/check_all.py`. S3 reconstructs the paired contrasts and contact summaries from the saved scores. This route does not require PyTorch.
2. For the input inventory and sample selection, run `python -B S5/verify.py`. This requires NumPy. It checks the SHA-256 inventory, chains, coordinate slices, parameter counts, expanded training sample and holdout membership.
3. For a small test with PyTorch, run `python -B S5/score.py`. Expect 72 Pair-track scores and 240 contact-bin rows from four chains. Use `--s3 PATH` to locate review/S3 if the archives were extracted separately.
4. Run `python -B S5/score.py --full` for all 13,344 Pair-track scores and 36,000 contact-bin rows. The script loads the 12 Base states to check names and tensor shapes. It runs inference only for the 24 Pair-track states. On FHS-512, 12 historical states give 6,144 scores. On the 300-chain holdout, 24 states give 7,200 scores. At epoch 20 the 12 holdout states give 3,600 scores with ten bins each. These are repeated measurements of the same chains.
5. To test the training objective without making an update, run `python -B S5/train.py --check`. For the Base objective add `--n 1024 --model base`. See below for optional fitting.

Training and scoring default to CUDA. Add `--device cpu` to either script for a CPU run. Different arithmetic on another device or software build may change scores or move a probability across a bin boundary. The score check requires the same integer bin counts and contact counts. Its absolute tolerance for individual losses and probability sums is 0.000002. It prints the running maximum discrepancies. The final PASS line is the completion signal. If a check fails, verify file integrity, the S3 path and software versions before interpreting a difference.

## Runtime and provenance

The reference inference environment used Python 3.11.13, NumPy 2.2.6 and PyTorch 2.5.0+cu124 with CUDA 12.4 and cuDNN 90100 on an NVIDIA GeForce RTX 4060 Laptop GPU. Use the matching PyTorch build for your hardware. In an isolated Python 3.11 environment install NumPy 2.2.6 and PyTorch 2.5.0. The corresponding CUDA 12.4 wheel index is https://download.pytorch.org/whl/cu124 . The code enables deterministic PyTorch operations and sets CUBLAS_WORKSPACE_CONFIG to :4096:8 before importing PyTorch. The offline scripts require no additional Python packages.

The inputs derive from Protein Data Bank structures (https://www.rcsb.org/). See Methods and Supplement.pdf for the sampling rules and historical limitations. The preceding screening used Gemmi 0.7.5, NumPy 2.3.4 and MMseqs2 release 18 (503743960fc57733a36951f5fa803cb3389af7e2). The sequence search used easy-search with `--min-seq-id 0.30 -c 0.80 --cov-mode 0 --alignment-mode 3 -s 7.5 --threads 6`. Replaying the decisions starts from the recorded hits, eligibility and graph edges. The files omit the full original search databases, network responses and intermediate alignments. Changing the source snapshot or repeating a heuristic search can change the result.

## File and field guide

CSV files use UTF-8, a header and comma separators. Read identifiers as text. Counts and array indices are integers. Blank fields denote unavailable or inapplicable information. The distributed arrays open with NumPy using allow_pickle=False. SHA256SUMS.txt gives the SHA-256 digest and relative path of each other file in S5.

### Inputs

- data/chains.csv contains one row per chain. sample_id links a historical identifier or holdout PDB_chain identifier to the score records. split is train (1,536), dev (66), FHS (512) or Holdout (300). Preserve row order. The first 1,024 training rows form the historical training set. pdb and chain identify the entry and chain. cluster identifies the assigned group in its own sampling scheme. Use the S3 resampling groups for inference. sequence is the full one-letter sequence. offset is the zero-based first row in ca.npy, length is the number of sequence positions and resolved counts finite Cα positions. sequence_sha256 hashes the sequence string. ca_sha256 hashes resolved x,y,z triples in sequence order as little-endian 64-bit floating-point values.
- data/ca.npy contains 332,804 rows and three columns in ångströms. For each chain, slice rows from offset up to but excluding offset + length. Each missing position has three NaNs. Keep these positions in the sequence when computing separations. Exclude pairs with a missing coordinate from the loss.

### Selection records

- data/pool.csv lists sample_id and cluster for the 5,815 candidates entering the expanded training screen after quality checks.
- data/hits.csv gives stage, query and target for saved matches. Stages old, dev and eval exclude the query on a hit against the earlier training, development or evaluation collections. The evaluation target is a hashed identifier. Stage self records nontrivial within-pool matches and recheck records the conflict detected in the first selected subset. A match in either direction joins the two candidates. Greedy selection uses ascending SHA-256 of sample_id and allows one member per cluster. Of 929 ranked candidates, the first 512 were selected provisionally. The repeat search retained 2CSZ and removed 1WEQ. Rank 513 (3UT7) filled the vacancy.
- data/screen.csv records one row per screened PDB entry. pdb identifies the entry, batch identifies the screening batch, tier gives the priority stratum and group distinguishes new releases from history. initial_release_date is the first release date and resolution is in ångströms. reason gives the recorded outcome. old_id, similar and exact_guard denote prior identifiers, similarity hits and the exact-match exclusion. sequence, nonstandard, date_resolution, replacement, chain:missing and chain:few_ca identify sequence, residue, date or resolution, replacement and coordinate checks. Of 9,745 entries, 447 were eligible. Their reasons are selected, cluster_member (another entry represented the component) or excess (a representative outside the first 300). For eligible entries ranksha is the ranking hash, cluster is the minimum ranking hash in the component and representative is its chosen PDB entry. For selected chains ranksha hashes PDB:chain. There are 16 later and 284 earlier entries in the holdout.
- data/links.csv supplies the undirected graph. a and b are PDB entries and via denotes sequence search (search) or an exact match (exact). Multiple edges for one pair have the same connectivity effect. verify.py reconstructs 331 components and checks the final 300 representatives.

### Models and analysis

- data/models.csv indexes weights/. file is the NPZ filename. model is pairtrack or base, train_n is the training chain count, seed is the random seed, input is fullAA (native) or constant (token 1), and epoch is the final training epoch. source_sha256 identifies the original checkpoint before conversion. Use SHA256SUMS.txt to check the distributed NPZ files.
- Each weights/*.npz contains the named state tensors of one model, with the keys used by model.py. All arrays were compared with the source tensors after conversion. The 24 Pair-track states cover both training sizes. The 12 Base states cover 1,024 chains. The historical Base comparison uses archived losses in S3. Loading these states cannot establish which checkpoint generated an earlier output, particularly at epoch 40.
- model.py defines the model, input encoding, distance targets, loss and monitoring functions. score.py compares predictions with review/S3/scores.csv and review/S3/contact_bins.csv by model condition and score_id. For sequence separations 4–11, 12–23 and ≥24, average pair losses separately and then average nonempty bands. Losses are in nats. A contact has Cα distance below 8 Å. Its probability is the sum of the first 13 distance classes. Individual pair logits are recomputed in memory and are not distributed.
- verify.py checks inputs and replays selection. train.py implements the training loop. The original model and scoring routines use portable input and output adapters here.

## Optional training

For one new run, choose a fresh output directory outside S5 and run

```
python -B S5/train.py --model pairtrack --n 1536 --mode fullAA --seed 20261023 --epochs 20 --out my_fit
```

Run each budget separately from initialisation. Available seeds are 20261023, 20261024 and 20261025. Choose fullAA or constant, 20 or 40 epochs, and 1024 or 1536 training chains. Base accepts 1024 only. The model uses two encoder layers, width 64, zero dropout and 90 distance classes. Pair-track adds a contact loss weighted by 0.1 during training. Use AdamW with learning rate 0.001, weight decay 0.0001, betas (0.9, 0.999), epsilon 1e-8 and gradient norm limit 1. The shuffle seed is the run seed plus the one-based epoch number. Each update averages four single-chain losses. Development measurements every five epochs do not select a checkpoint.

run.json records the chosen configuration. curve.jsonl has one object per epoch with epoch, cumulative updates, mean training_loss and, every five epochs, dev_macro_NLL in nats. endpoint.npz contains the final model state. A new fit does not replace any distributed endpoint. The archived endpoints provide the reference for score verification. Reconstructing every historical training environment or reproducing weights bit for bit is outside the scope of these checks.
