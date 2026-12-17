# S3 | Recompute paired losses and contact calibration

**Start with Table 2, independent holdout.** Run `python verify.py` in the extracted S3 folder using Python 3.10+ and NumPy 1.22+ (`python -m pip install numpy` if needed). Tested with Python 3.12.14 and NumPy 2.3.5. No network, GPU or training data are needed to execute the checks. The program reads seven UTF-8 CSV files, writes nothing and stops on an inconsistent key or numerical mismatch.

## What to look for

1. Find **Holdout Pair-track 1024**. The epoch-20 advantage is +0.07470 nats and the epoch-40 advantage is +0.03682. The change is −0.03789 [−0.05884, −0.02061]. The estimates come from unrounded values. The decrease and increase counts are both 150. In the historical FHS comparison the corresponding counts are 248 and 264.
2. Check `D_gap` for the 1,536 training condition. It compares the two changes on the same 300 chains. Its interval contains zero. Training size and update count changed together.
3. Check **ECE 1024**. Pooled error favours constant input (0.001085 against 0.002734). Per-protein error favours native input (0.009581 against 0.013244). The comparison uses the same pairs and probabilities.
4. A successful run ends with PASS. Checks use absolute tolerance 2 × 10⁻¹¹ on values before display rounding. Use the reference files only to compare results once the calculations are complete.

## Walk through one record

In scores.csv, H0 identifies a 20-epoch native-input score for 8A9O, chain A. Its short, middle and long losses are approximately 3.28328, 3.74045 and 3.70675 nats. Their equal-weight mean is 3.57683. Find the constant row by matching dataset, model, train_n, sample_id, seed and epoch. Subtract this native loss from the constant loss. Repeat at epoch 40 and subtract the epoch-20 contrast. Average paired changes over the three training seeds within each protein before counting signs.

For H0 in contact_bins.csv, bin 0 contains 10,192 pairs, predicted probabilities summing to about 189.7292 and 187 contacts. Its contribution to the per-chain numerator is |189.7292 − 187|. Sum these magnitudes over the ten bins, then divide by all eligible pairs in that chain. For a pooled estimate, sum each bin across proteins before taking the absolute difference. Compute either error separately per seed, then average. Empty bins contribute zero.

## Reading the files

Open FILES.csv for purpose, manuscript location, row unit, unique key and number of data rows. FIELDS.csv gives the meaning, type, unit, missing-value rule and example for each scientific column. A composite key lists column names separated by spaces. The examples illustrate single cells. Read identifiers as text. Numbers use decimal points. A zero count is observed. A blank loss means an empty band. A blank subgroup estimate denotes no sampled chains.

- **membership.csv** lists the corrected training and development partitions. The first 1,024 entries are the historical core. The extension uses 3UT7-A in place of 1WEQ-A. The 66 development proteins are separate from the 48 historical diagnostic proteins described in Note C.
- **samples.csv** gives the denominators for 512 historical FHS chains from 505 PDB entries in 223 historical isolation groups and 300 newly selected holdout chains in 300 sequence clusters. The historical groups combine sequence and record links. The holdout uses one representative per sequence cluster. These 300 differ from the historical recent-PDB set in S2. Only 16 holdout entries were first released after 11 November 2026. Each eligible pair has resolved alpha carbons in one chain, with sequence separation at least four.
- **scores.csv** contains 19,488 scores for 812 chains. They include 6,144 historical Pair-track scores from regenerated predictions, 6,144 historical Base scores and 7,200 holdout scores. Each sample_id identifies one chain and occurs in multiple score rows. Each score_id identifies one score. Base uses saved values. The two historical comparisons reuse FHS. The holdout comparisons reuse the 300 chains. Each score excludes auxiliary contact loss.
- **contact_bins.csv** contains 36,000 rows. Each of 3,600 eligible scores contributes ten bins, including empty bins. Use score_id plus bin to select a unique row. The event is a distance below 8 Å. This file covers the holdout at epoch 20 only.
- **intervals.csv**, **strata.csv** and **calibration.csv** are reference results. Clusters are sorted by identifier and sampled with replacement 10,000 times. Each included cluster contributes its full protein count on each draw. Bounds are linear 2.5th and 97.5th percentiles. FHS uses seed 20261107 for the epoch-20 interval and 20261111 for the later endpoint and the paired change. Both holdout training sizes share draws with seed 20261215.

## Scope

The working level is saved band losses and calibration summaries. The files exclude individual pair losses and contact probabilities, as well as the complete eligible-pair logits retained internally for two chains. Coordinates, checkpoints, raw token inputs and the complete database search history are also excluded. The saved summaries support numerical checks of the reported contrasts, sampling intervals and holdout calibration, without regenerating predictions, repeating the similarity screen or validating all historical labels. The supplement describes the internal protocol and the scope of the historical checks. The protocol was not publicly registered.
