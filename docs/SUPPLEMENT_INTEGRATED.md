> **Historical material (v1.0.1).** This document uses the earlier analysis, file layout and numbering. For the current paper use the [validation guide](../validation/README.md).

# Supplementary methods and evidence

## Scope and version

The main text uses three current post-hoc interval families from saved scalar results. Secondary estimates and earlier numerical/qualification records retain their archived identities. The following tables recover the historical table entities that were referenced but absent from the A1R1 main-text document. Their presence does not repair missing upstream runtime evidence. The new manuscript is a revision candidate, not an independent review or a completed confirmation.

### Data-field provenance used below

For P1, the saved original audit table has fields mode, seed, sample_id and macro_NLL; constant minus fullAA is formed by pairing the two modes on sample_id+seed and averaging the three fixed seeds per protein. mean_difference is a derived column of the current per-protein table, not a field of the original audit. For P2, S2_CORRECTED_PER_PROTEIN uses group=shuffle_all and the saved three fixed seed_R_json values; the saved R summary is already a repeat average and is not re-run here. For the artificial diagnostic, G_D_BY_OUTPUT has 48 rows with n_reps=3; the 144 figure counts matched triples, 432 individual arms and 13,824 pairs, not 144 independent outputs.

### AI-assisted work scope

The AI statement is a disclosure of roles, not an independence certificate. The statement hash in the audit binds the whole manuscript file; prior short hashes are not reused as if they were untouched evidence. Human authors retain responsibility for final verification and decisions; final author approval is not recorded.

## Supplementary Table S1. Model and training endpoint matrix

| Model | Training n | Epochs | dev66 fullAA | FHS fullAA | FHS constant | A |
|---|---|---|---|---|---|---|
| Base | 128 | 20 | 3.7316 | 3.6411 | 3.6439 | +0.0028 |
| Base | 128 | 40 | 3.8538 | 3.7086 | 3.6615 | −0.0470 |
| Base | 256 | 20 | 3.7295 | 3.6364 | 3.6352 | −0.0013 |
| Base | 256 | 40 | 3.8451 | 3.7227 | 3.6506 | −0.0721 |
| Base | 512 | 20 | 3.6905 | 3.6215 | 3.6266 | +0.0052 |
| Base | 512 | 40 | 3.8136 | 3.7056 | 3.6333 | −0.0723 |
| Base | 1024 | 20 | 3.6670 | 3.5924 | 3.6144 | +0.0221 |
| Base | 1024 | 40 | 3.8135 | 3.6773 | 3.6200 | −0.0573 |
| Pair-track | 128 | 20 | 3.7044 | 3.6182 | 3.6295 | +0.0113 |
| Pair-track | 128 | 40 | 3.7769 | 3.6599 | 3.6402 | −0.0197 |
| Pair-track | 256 | 20 | 3.6898 | 3.6140 | 3.6305 | +0.0166 |
| Pair-track | 256 | 40 | 3.7789 | 3.6763 | 3.6319 | −0.0444 |
| Pair-track | 512 | 20 | 3.6632 | 3.6095 | 3.6281 | +0.0186 |
| Pair-track | 512 | 40 | 3.7370 | 3.6697 | 3.6313 | −0.0385 |
| Pair-track | 1024 | 20 | 3.6527 | 3.5847 | 3.6148 | +0.0301 |
| Pair-track | 1024 | 40 | 3.7149 | 3.6253 | 3.6213 | −0.0040 |

All rows summarise three recorded seeds. A = constant − fullAA. Intermediate sample extensions are not nested. The selected pair-track/e20/train1024 configuration is distinguished from the separate single-run epoch trajectory. Five-seed scaling evidence is summarised in Supplementary Table S14; no protein-by-seed pseudoreplication is used.

## Supplementary Table S2. External input contrasts

| Set | Model configuration | FullAA | Constant | A [95% CI] | FullAA better / constant better |
|---|---|---|---|---|---|
| external274 | pairtrack n=1024 / epochs=20 | 3.6417 | 3.6754 | +0.0337 [+0.0164, +0.0536] | 198 / 76 |
| external274 | base n=1024 / epochs=20 | 3.6418 | 3.6730 | +0.0312 [+0.0123, +0.0491] | 196 / 78 |
| external274 | pairtrack n=512 / epochs=20 | 3.6564 | 3.6904 | +0.0339 [+0.0165, +0.0520] | 207 / 67 |
| Recent-PDB | pairtrack n=1024 / epochs=20 | 3.5448 | 3.6092 | +0.0644 [+0.0498, +0.0803] | 248 / 52 |
| Recent-PDB | base n=1024 / epochs=20 | 3.5539 | 3.6101 | +0.0561 [+0.0418, +0.0713] | 250 / 50 |

External274 intervals are archived paired chain/protein resampling over 274 singleton clusters; recent-PDB intervals are archived paired chain bootstrap over 300 chains. Three saved seeds are averaged within each chain. Recent-PDB pair-track layer contrasts are +0.1268, +0.0651 and +0.0013; the ≥24-residue interval [−0.0187,+0.0219] spans zero. All wins have zero ties. Source: archived external results; no new forward.

## Supplementary Table S3. Target-binning sensitivity

| Bins | Epochs | FullAA NLL | Constant NLL | A [protein 95% CI] |
|---|---|---|---|---|
| 90 | 20 | 3.5847 | 3.6148 | +0.0301 [+0.0188, +0.0415] |
| 90 | 40 | 3.6253 | 3.6213 | −0.0040 [−0.0244, +0.0139] |
| 36 | 20 | 2.5195 | 2.5394 | +0.0199 [+0.0037, +0.0347] |
| 36 | 40 | 2.5730 | 2.5463 | −0.0267 [−0.0576, −0.0010] |
| 18 | 20 | 1.8739 | 1.8828 | +0.0089 [−0.0057, +0.0218] |
| 18 | 40 | Not run | Not run | Not run |

Different schemes define different discrete prediction tasks; raw NLL across schemes is not directly comparable. Intervals are the archived paired protein bootstrap (10,000; seed 20261030). Common-grid e20 A: +0.0245 / +0.0173 / +0.0089 for 90 / 36 / 18-bin training; e40: −0.0060 / −0.0274 / not run. The missing 18-bin e40 arm is not a zero-valued result. Common-grid values retain their saved displayed precision.

## Supplementary Table S4. Architecture controls

| Control | Parameters | FullAA NLL | Control − pair-track [cluster CI] | Recomputed protein CI |
|---|---|---|---|---|
| Matched without residual pair blocks | 202,760 | 3.5908 | +0.0061 [−0.0011, +0.0133] | +0.0001161 to +0.0114834 |
| Small no-block model | 94,869 | 3.6115 | +0.0268 [+0.0146, +0.0403] | +0.0177718 to +0.0359523 |
| Without added separation embedding | 196,700 | 3.5909 | +0.0062 [−0.0010, +0.0140] | +0.0000195 to +0.0131440 |
| Without auxiliary contact loss | 203,387 | 3.5860 | +0.0013 [−0.0045, +0.0068] | −0.0036391 to +0.0063171 |

Train1024/e20; n = 512, 223 clusters. Recomputed intervals use seed 20261103. The archived seed-mean rows are available; separate ablation seed rows are not. Only the small no-block interval excludes zero, and that arm changes capacity substantially. Matched-no-residual closes approximately 21% of the base-to-pair-track point gap, a descriptive ratio; its difference interval spans zero. Old and new protein/cluster intervals are separated in Supplementary Table S12.

## Supplementary Table S5. Update-matched contrasts

| Train128 arm | 128 − 1024 NLL | Archived protein 95% CI | Checkpoint rule |
|---|---|---|---|
| Pair fullAA, 160 epochs | +0.0318 | [+0.0199, +0.0436] | Best dev66; matched update count |
| Pair constant, 160 epochs | +0.0180 | [+0.0146, +0.0218] | Best dev66; matched update count |
| Base fullAA, 160 epochs | +0.0445 | [+0.0328, +0.0561] | Best dev66; matched update count |
| Pair fullAA, 320 epochs | −0.0087 | [−0.0256, +0.0065] | Best dev66; matched update count |

Train128×160 matches 5,120 updates of train1024×20; ×320 matches 10,240 updates of train1024×40. The separate single-seed trajectory gives best-dev epoch 12 (FHS 3.5801) and final e40 FHS 3.6482; it is not the three-seed e40 mean 3.6253. The archived trajectory data record (input/legacy_v15/figure_data_q14/Figure3D_trajectory_data.csv) is used without manufacturing intervening points; no figure is cited for this trajectory in this revision.

## Supplementary Table S6. Calibration and metric aggregation

| Estimand | FullAA | Constant | Constant − fullAA [95% CI if saved] | Better |
|---|---|---|---|---|
| Layer-equal NLL | 3.584719 | 3.614843 | +0.030124 [+0.016591, +0.044203] | Lower |
| Protein-macro pair NLL | 3.756608 | 3.772675 | +0.016067 [+0.002878, +0.029788] | Lower |
| Pooled-pair NLL | 3.789337 | 3.803418 | +0.014081 | Lower |
| Contact precision | 0.64855 | 0.52414 | −0.12441 | Higher |
| Contact recall | 0.09381 | 0.01295 | −0.08086 | Higher |
| Contact f1 | 0.16391 | 0.02527 | −0.13864 | Higher |
| Contact brier | 0.02272 | 0.02308 | +0.00036 | Lower |
| Contact ECE, pooled | 0.003446 | 0.001749 | −0.001697 | Lower |
| Distance-confidence ECE, pooled | 0.002150 | 0.003517 | +0.001367 | Lower |
| Contact ECE, protein-macro | 0.009574 | 0.012385 | +0.002810 [+0.001590, +0.004180] | Lower |
| Distance-confidence ECE, protein-macro | 0.014755 | 0.016156 | +0.001401 [+0.000380, +0.002437] | Lower |

Contact metrics use the distogram marginal, not the auxiliary head. Precision/recall/F1 are from saved pooled TP/FP/FN; Brier retains the saved pair-level aggregation. ECE uses actual within-bin probabilities. The main layer-equal interval is the saved recomputation (20261103); protein-macro NLL and ECE intervals are archived paired cluster bootstrap (10,000; 223 clusters; 20261030), not t intervals. ECE intervals are sign-converted with [−high,−low]. No new ECE resampling was performed. Other rows have no interval asserted. Contact pooled/macro ECE have opposite directions; distance ECE favours fullAA under both estimands.

## Supplementary Table S7. Post-hoc frozen-input perturbations

| Intervention | Mean R | Archived cluster 95% CI | Median R | Original better / perturbed better | Leave-one-cluster-out mean range |
|---|---|---|---|---|---|
| shuffle all | +0.044084 | [+0.036781, +0.051015] | +0.04102 | 485 / 27 | [+0.04275, +0.04599] |
| block8 | +0.045005 | [+0.038807, +0.052110] | +0.04240 | 484 / 28 | [+0.04245, +0.04582] |
| circular shift | +0.045562 | [+0.036184, +0.054788] | +0.04325 | 481 / 31 | [+0.04297, +0.04763] |

R = perturbed − original NLL; three fixed seeds; 512 proteins, 223 clusters; repeats 8 / 4 / 4. All proteins and repeats are retained. Displayed archived S2 intervals use seed 20261030; the separate recomputed interval column is retained in Supplementary Table S13 (20261103). Constant/composition/position negative-control differences were zero. The original arrangement can be preferred by a frozen predictor without an identified residue-order-specific training benefit. Leave-one-cluster-out ranges are deterministic, not new confidence intervals.

## Supplementary Table S8. Training-set empirical priors

| Prior | FHS NLL | Prior − fullAA [cluster CI] | Prior − constant [cluster CI] |
|---|---|---|---|
| B0 global | 3.9209 | +0.3362 [+0.3071, +0.3655] | +0.3060 [+0.2823, +0.3283] |
| B1 separation-conditioned | 3.7756 | +0.1909 [+0.1704, +0.2136] | +0.1608 [+0.1481, +0.1738] |

Training labels only; add-0.5 per-protein smoothing; same targets/masks; three separation-conditioned distributions for B1. B0−B1 = +0.1452 [0.1308,0.1577], so B1 has lower NLL than B0; both priors are worse than both trained controls. Archived prior bootstrap uses 10,000 resamples, 223 clusters, seed 20261103. This descriptive reference is not a mechanism proof or benefit decomposition.

## Supplementary Table S9. Input controls on FHS-512

| Input / model | Parameters | NLL | Listed model − fullAA [95% CI] | Resampling |
|---|---|---|---|---|
| Pair-track fullAA | 203,597 | 3.5847 | Reference | — |
| Constant | 203,597 | 3.6148 | +0.0301 [+0.0166, +0.0442] | Cluster |
| Composition, capacity-matched | 203,597 | 3.5948 | +0.0101 [−0.0001, +0.0192] | Cluster |
| Position, capacity-matched | 203,597 | 3.6143 | +0.0296 [+0.0159, +0.0439] | Cluster |
| Composition, non-matched | Not matched | 3.5922 | +0.0075 [−0.0035, +0.0179] | Protein |
| Position, non-matched | Not matched | 3.6143 | +0.0295 [+0.0182, +0.0409] | Protein |
| Shuffled training, pair-track | 203,597 | 3.5925 | +0.0078 [−0.0014, +0.0159] | Protein |

Train1024/e20, three model seeds averaged per protein; n = 512, 223 clusters. Cluster rows use the saved recomputation seed 20261103. Non-matched/shuffled rows retain archived protein intervals; a zero-spanning interval does not demonstrate equivalence. Parameter matching means total numel/non-input skeleton. Supplementary Table S11 retains the original capacity-control intervals and additional comparisons.

## Current seed summaries

| Family | Seed | Mean difference (nats) | Seed identity |
|---|---|---|---|
| P1_FHS_fullAA_constant | 20261023 | 0.02096854 | RECORDED_SEED_COLUMN |
| P1_FHS_fullAA_constant | 20261024 | 0.03888998 | RECORDED_SEED_COLUMN |
| P1_FHS_fullAA_constant | 20261025 | 0.03051294 | RECORDED_SEED_COLUMN |
| P2_FHS_whole_shuffle | 20261023 | 0.03910198 | RECORDED_SEED_R_JSON_REPEAT_AVERAGE |
| P2_FHS_whole_shuffle | 20261024 | 0.04825445 | RECORDED_SEED_R_JSON_REPEAT_AVERAGE |
| P2_FHS_whole_shuffle | 20261025 | 0.04489682 | RECORDED_SEED_R_JSON_REPEAT_AVERAGE |
| P3_recentPDB300_fullAA_constant | 20261023 | 0.06060836 | INFERRED_FROM_FROZEN_LOOP_NOT_INDEPENDENTLY_RESTORED |
| P3_recentPDB300_fullAA_constant | 20261024 | 0.07593950 | INFERRED_FROM_FROZEN_LOOP_NOT_INDEPENDENTLY_RESTORED |
| P3_recentPDB300_fullAA_constant | 20261025 | 0.05657040 | INFERRED_FROM_FROZEN_LOOP_NOT_INDEPENDENTLY_RESTORED |

## Current and archived primary interval versions

| Family | Version | Mean | 95% interval | Unit of resampling |
|---|---|---|---|---|
| P1_FHS_fullAA_constant | NEW_POSTHOC_CI | 0.03012382 | [0.01648988, 0.04422380] | cluster |
| P1_FHS_fullAA_constant | ARCHIVED | 0.03012382 | [0.01659108, 0.04420321] | cluster |
| P2_FHS_whole_shuffle | NEW_POSTHOC_CI | 0.04408442 | [0.03680220, 0.05103749] | cluster |
| P2_FHS_whole_shuffle | ARCHIVED | 0.04408442 | [0.03678100, 0.05101500] | cluster |
| P3_recentPDB300_fullAA_constant | NEW_POSTHOC_CI | 0.06437275 | [0.05023178, 0.08094867] | chain |
| P3_recentPDB300_fullAA_constant | ARCHIVED | 0.06440000 | [0.04980000, 0.08030000] | chain |

The archived and current intervals must not be selected according to which is more favourable. Current intervals use a new, fixed revision RNG; their endpoint differences are not a new biological effect. The full exact tables and inputs are supplied separately.

## Supplementary Table S10. Architecture paths and target thresholds



| Path | Specification |
|---|---|
| Encoder input | Token + chain-start + sinusoidal position; padding only in attention mask |
| Pair representation | 64 sum + 64 absolute difference + 64 product + 16 separation + 1 same-chain = 209 |
| Additional separation embedding | 33 × 209, added to pair features; not attention bias |
| Residual pair blocks | Two independent per-pair LayerNorm / 209→128→209 MLP additions |
| Distance logits | Linear output, then mean with transpose; 90 bins |
| Supervised labels | Resolved coordinates, same chain, i<j, residue separation ≥4 |
| Thresholds | 2.0; 2.5; 3.0; 3.5; 4.0; 4.5; 5.0; 5.5; 6.0; 6.5; 7.0; 7.5; 8.0; 8.5; 9.0; 9.5; 10.0; 10.5; 11.0; 11.5; 12.0; 12.5; 13.0; 13.5; 14.0; 14.5; 15.0; 15.5; 16.0; 16.5; 17.0; 17.5; 18.0; 18.5; 19.0; 19.5; 20.0; 21; 22; 23; 24; 25; 26; 27; 28; 29; 30; 31; 32; 33; 34; 35; 36; 37; 38; 39; 40; 42; 44; 46; 48; 50; 52; 54; 56; 58; 60; 62; 64; 66; 68; 70; 72; 74; 76; 78; 80; 84; 88; 92; 96; 100; 104; 108; 112; 116; 120; 124; 128 |
| Boundary rule | Right-side insertion; exact edges enter following bin; final [128,infinity) |



The encoder has its own Transformer residuals. Pair blocks do not communicate across pairs. The portable model eligibility output concerns token/chain/separation validity; coordinate resolution is additionally applied when scoring labels. The input benchmark is single-chain. Bin edges are exported statically from the threshold expression and checked against its source; no forward is used.



## Supplementary Table S11. Archived capacity-control intervals



The following retained table uses the archived cluster analysis, seed 20261030. It is not substituted for the seed-20261103 intervals in Supplementary Table S9.



| contrast | point mean | protein-bootstrap 95% CI | cluster-resampling 95% CI (primary) | +/− proteins |
|---|---:|---|---|---:|
| composition−fullAA | +0.01012 | [+0.00027,+0.01964] | [−0.000134,+0.019275] | 392/120 |
| position−fullAA | +0.02956 | [+0.01811,+0.04089] | [+0.015654,+0.044233] | 369/143 |
| composition−constant | −0.02001 | — | [−0.031292,−0.009421] | 235/277 |
| position−constant | −0.00056 | — | [−0.001505,+0.000323] | 245/267 |



Matched total parameters do not guarantee identical active-gradient capacity. Here the position-only token dictionary is unused; the matched composition arm uses a composition-weighted dictionary. Signs in the positive/negative column refer to the named first-minus-second contrast, not a universal win label.



## Supplementary Table S12. Ablation interval provenance



| Contrast vs pair-track | Q13 archived protein CI | Q14r recomputed protein CI | Q14r recomputed cluster CI |
|---|---|---|---|
| Matched | [+0.0000905, +0.0114405] | [+0.0001161, +0.0114834] | [−0.0011403, +0.0133122] |
| No-block | [+0.0178530, +0.0360736] | [+0.0177718, +0.0359523] | [+0.0145775, +0.0403298] |
| No-relpos | [−0.0001452, +0.0130019] | [+0.0000195, +0.0131440] | [−0.0010190, +0.0140018] |
| No-aux | [−0.0037696, +0.0063484] | [−0.0036391, +0.0063171] | [−0.0044951, +0.0068093] |



All use the archived three-seed-mean rows for 512 proteins. Q13 result files do not embed the execution seed: Q13 methods report 20261030, without independent seed verification in that result file. Recomputed intervals use 20261103. The old no-relpos lower endpoint is negative; the recomputed protein endpoint is positive; the cluster interval spans zero. No-aux recomputed protein upper endpoint is 0.0063170956156682 (seven-decimal display 0.0063171). Source hashes/pointers and methods are retained in the interval audit.



## Supplementary Table S13. Frozen perturbation by separation and interval version



Full-shuffle effects are resolved by separation band using the same 512 proteins and 223 clusters. The analysis uses all proteins, averages eight replicas then three fixed seeds, and is post-hoc.



| separation | R | cluster 95% CI | n |
|---|---:|---|---:|
| 4_11 | 0.057054 | [0.051958,0.062037] | 512 |
| 12_23 | 0.046160 | [0.039314,0.053201] | 512 |
| ≥24 residues | 0.029039 | [0.015204,0.041669] | 512 |
| Intervention | Recomputed mean R | Recomputed cluster CI | Recomputed protein CI |
|---|---|---|---|
| shuffle_all | +0.044084 | [+0.036720, +0.050888] | [+0.037743, +0.049871] |
| block8 | +0.045005 | [+0.038771, +0.052265] | [+0.040153, +0.049915] |
| circular_shift | +0.045562 | [+0.036082, +0.054748] | [+0.037856, +0.052528] |



Band-level absolute effects above retain the archived S2 analysis (20261030). The interval-version comparison and paired between-band contrasts use the saved recomputation (20261103). The sampling units are the same 512 proteins/223 clusters; the fixed seeds are averaged, not independently resampled as proteins. The original whole-shuffle per-seed R means are +0.039102, +0.048254 and +0.044897. Negative controls retain zero differences. The ECDF retains the entire range.



## Supplementary Table S14. Seed and downstream evidence



| Analysis | Saved finding | Inference boundary |
|---|---|---|
| Five-seed scaling | A128 +0.0092; A1024 +0.0344; contrast +0.0252; cluster CI [0.0097,0.0427]; 308 positive, 204 negative | Exploratory scaling comparison, not a general threshold |
| Three-seed scaling | Contrast +0.0188; archived cluster CI [0.0028,0.0368] | Different seed summary from five-seed result |
| ESM-2 representation head | NLL 3.1916; shuffled−true +0.4710; protein CI [0.4488,0.4941]; true better 493, shuffled better 19 | Frozen encoder plus separately trained head; not an end-to-end folding reproduction |
| Decoder pair-track | FullAA−constant RMSD +0.043706 Å; protein CI [−0.057326, +0.144784] | Positive is worse for fullAA; interval spans zero |
| Decoder base | FullAA−constant RMSD −0.138903 Å; protein CI [−0.235462, −0.042972] | Seed-level t interval spans zero; does not establish a consistent structural gain |



Decoder seed-mean RMSD differences (fullAA−constant) are retained below to separate seed variation from protein resampling. These t intervals are historical seed-level decoder results, not the ECE interval method.



| Model | Seed-level differences in Å | Saved seed-level 95% t interval |
|---|---|---|
| pairtrack | −0.19927, +0.26469, +0.06570 | [−0.53451, +0.62192] |
| base | −0.44283, +0.18670, −0.16058 | [−0.92222, +0.64441] |



## Supplementary Table S15. Reproducibility and missing evidence



| Level | Available evidence | Current boundary |
|---|---|---|
| Saved-result analysis | Labels, sufficient statistics, paired rows and CPU scripts | Recomputed and compared in the local revision QA; no model execution |
| Core inference | Twelve checkpoints/configurations and archived strict-load/CUDA-fastpath results | Historical 12/12 verification; not rerun in this revision; CPU/backend differences remain documented |
| Full training | Historical source snapshots and NOT_RERUN entry point | Not rebuilt or rerun; not a one-click full-training archive |
| Unrecoverable inputs | Per-seed ablation rows, full pair probabilities for AP/PR/P@L, Stage-A raw database/logs | Not manufactured; restrict conclusions accordingly |
| Unrun experiments | 18-bin e40; ESM train128/e40; broader large-model/hyperparameter studies | No zero-valued stand-ins |
| Release | Local candidate archives | Public deposition/licence and author review pending |



### Supplementary Table S16. Impact of the later indexing error

Historical 11-row matrix: `audit/BUG_IMPACT_MATRIX_MREV_ORIGINAL.csv` (sha256 `1b49d71a8191c36931da515f8d0c2a2f98175c6fc625c86814dd030a7e7a7cde`, 11 rows). The rows below are the reader-facing reconstruction; A/B/C are substantive categories, not PASS labels.

| Result | Conclusion | Historical path | Mixed entry | Read-only replay | Known impact | Fix state | Retained claim | Unknown | Category |
|---|---|---|---|---|---|---|---|---|---|
| P1 | FHS-512 constant−fullAA saved NLL difference (0.0301238 nats; CI [0.0165,0.0442]) | NO (full runtime/prbability-label chain not recovered) | UNKNOWN | YES: scalar tables replayed; no raw probability/label re-evaluation | No direct evidence that the saved scalar inputs were produced through the later mixed-index entry | Not modified; reference tables frozen | Bounded saved-result exploratory difference only | Original NLL generation and label alignment UNKNOWN | B_SUPPORTED_SEPARATE_PATH_WITH_HISTORY_LIMIT |
| P2 | FHS-512 shuffled−original saved NLL difference (0.0440844 nats; CI [0.0368,0.0510]) | NO | UNKNOWN | YES: scalar replay only | Same as P1: no proven route through the later mixed entry | Not modified | Arrangement sensitivity of saved predictions under the tested controls | Original perturbation execution and label alignment UNKNOWN | B_SUPPORTED_SEPARATE_PATH_WITH_HISTORY_LIMIT |
| P3 | recent-PDB300 constant−fullAA saved NLL difference (0.0643728 nats; chain CI [0.0502,0.0809]) | NO | UNKNOWN | YES: scalar replay only | No direct evidence of mixed-index contamination | Not modified | External saved-result exploratory contrast with chain-level caveat and inferred seed labels | Cluster identity absent; seed labels inferred; original execution UNKNOWN | B_SUPPORTED_SEPARATE_PATH_WITH_HISTORY_LIMIT |
| CAPACITY | Archived capacity/composition/position-control intervals | NO | UNKNOWN | NOT_RECOMPUTED in this round; archived record | Archived values may share old runtime limits; no new evaluation | Retained as archived; no fix claimed | Cross-zero intervals do not establish equivalence | Historical parametric bootstrap source partly UNKNOWN | C_UNRESOLVED_HISTORICAL_RESULT |
| ARCHITECTURE | Archived parameter-matched architecture contrasts | NO | UNKNOWN | NOT_RECOMPUTED; archived record | Archived values; capacity/configuration confounds remain | Retained as archived | Architecture controls do not isolate a unique mechanism | Old seed-merging chain UNKNOWN | C_UNRESOLVED_HISTORICAL_RESULT |
| BUDGET/BINS/CALIBRATION | Training-budget, target-bin and calibration/ECE sensitivities | NO | UNKNOWN | Archived replay only where saved rows exist; no raw re-evaluation | These are different estimands; no universal ranking | Retained as archived | Comparison depends on binning, weighting and update budget | Per-seed ablation rows partly absent | C_UNRESOLVED_HISTORICAL_RESULT |
| EXTERNAL274 | external274 reserved holdout contrast | NO | UNKNOWN | Archived record only | One holdout, not independent validation | Retained as archived | One reserved evaluation does not establish generality | Access history beyond recorded metadata UNKNOWN | C_UNRESOLVED_HISTORICAL_RESULT |
| OLD_DECODER | Archived decoder fullAA−constant RMSD +0.043706 A; protein interval [-0.057326,+0.144784] | NO | UNKNOWN | NOT_RE_EXECUTED: no original decoder/coordinate chain restored | Fixed decoder and limited optimisation; structural benefit not established | No fix; historical identity retained | Under the studied decoder/intervention, structural benefit was not established | Raw coordinate/optimisation history UNKNOWN | C_UNRESOLVED_HISTORICAL_RESULT |
| ARTIFICIAL12 | Artificial 12-protein long-minus-short D=-0.00496550564300263 A; interval [-0.0157,+0.00218]; 8 positive/4 negative | PARTIAL: diagnostic records exist; original runtime chain partial | UNKNOWN | NOT_RE_EXECUTED; records re-read only | Artificial edits are weak; interval crossing zero cannot establish equivalence | Historical identity retained | Post-hoc artificial diagnostic; no causal separation or structural advantage claim | Optimiser convergence/seed history UNKNOWN | C_UNRESOLVED_HISTORICAL_RESULT |
| LATER_864_OUTPUTS | Later 90/864 output dependencies changed (five proteins) | YES for the later development-cache dependency review | YES (the later development entry mixed compressed and full indices for these five proteins) | Record-level dependency review only; corrected X0 shown separately | Corrected targets/X0 for affected later outputs; does not retroactively evaluate old coordinates as re-optimised | Documented; corrected X0 active for later development, old 864 initial values historical | Only the real repair scope (five proteins, 90 outputs) is reported | Whether any old paper result depended on this later entry UNKNOWN | A_DIRECTLY_AFFECTED |
| FINAL_LOSS_2016 | 2016-row final-objective record: 1547 differences >1e-9; 1QGP 252 rows mixed target/B-weight/X0 | PARTIAL: saved final coordinates and values; objective evaluation code path known only from archived implementation | YES for the corrected-target re-evaluation of old coordinates (1QGP group) | Table arithmetic only; no re-optimisation and no new objective evaluation | Mixed reference changes; not a pure step-return error; A in squared angstroms, B dimensionless | Documented; original 2016-row table unchanged | Descriptive discrepancy only; terminal flags do not demonstrate convergence | Correct-target convergence of old coordinates UNKNOWN | A_DIRECTLY_AFFECTED |

## Supplementary methods for ECE and reliability



For each saved model seed, pooled ECE weights non-empty probability bins by their pair counts. Protein-macro ECE first evaluates each protein and then averages proteins; its archived uncertainty is paired cluster bootstrap. Reliability curves display an equal-seed mean of within-bin probabilities and frequencies, retaining bins with at least 1,000 total saved pairs across seeds. This plotting rule is not the same as computing one pooled ECE after summing all seeds. Empty bins remain missing; they are not zero-frequency observations. The raw S1 JSON contains some per-seed keys labelled protein_layer_equal whose numeric values are pair-mean values; the current article uses the unambiguous CALIBRATION_CORRECTED definitions/model_summary and records this raw-field issue without modifying the original file.



## Supplementary methods for the empirical prior



For each protein, add 0.5 to each of the 90 target-bin counts, normalise, and average protein distributions. Repeat separately within the three residue-separation bands for B1. Freeze the prior before FHS scoring. Average NLL within bands then proteins. The archived baseline is amino-acid independent and descriptive. Exact probability arrays, alpha, label hashes and comparison rows are supplied. No model forward is required for this computation.





FHS cluster sizes from the saved manifest: 223 clusters; minimum 1, median 1.0, mean 2.30, maximum 35 proteins per cluster. These are descriptive manifest counts, not an observed-power calculation.





## Supplementary Note A. Post-hoc artificial long- versus short-range edit diagnostic



**Status and scope.** This diagnostic was designed and analysed after the primary comparisons. It is a

post-hoc analysis on already-viewed development material, not a preregistered confirmatory test, not a

natural experiment and not a new independent test set. True residue-residue distances were used inside the

artificial edit, so the exercise is a controlled diagnostic of the decoder/endpoint relation, not a

biological counterfactual.



**Data and matching.** The diagnostic used 12 already-viewed development proteins in 12 clusters (the

FHS-512 development material) and 48 cached prediction outputs: 12 proteins × {pair-track seeds

20261023, 20261024, 20261025 and base seed 20261023}. Each output contributed three sampling repeats.

Three arms were constructed per output: short-range pairs (residue separation 4–11), long-range pairs

(residue separation ≥24) and a random arm drawn uniformly from all eligible pairs. The frozen matching

rule used a per-arm scalar α ∈ [0, 1−10⁻⁶] applied only to selected pairs by the probability mixture

p′ = (1−α)p + α·onehot(true bin); all other pairs, and the corresponding mirrored matrix positions, were

kept unchanged. For selected pairs, the symmetric matrix positions were updated together; this matrix

bookkeeping is distinct from the geometric mirror superposition used when scoring structures. The number

of sampled pairs was k = min(32, N_short, N_long, N_all), which was 32 for all 144 analysed triples, giving

144 triples, 432 arms and 13,824 selected pairs. The target macro-NLL change δ = 0.1·min(M_short, M_long,

M_random) ranged from approximately 2.1×10⁻⁴ to 7.1×10⁻³ nats. Matching was performed separately within each protein-output triple, using equal weight for the three separation layers (4–11, 12–23 and at least 24 residues). Each triple had its own target delta; equality was required only within the frozen tolerance, not as a single global target across proteins or as exact floating-point equality. Each arm was bisected (at most 80 steps) to

|gain − δ| ≤ tol/2 with tol = max(10⁻⁶, 0.001·δ), followed by a direct check that all pairwise arm

differences were ≤ tol; 144/144 triples and 432/432 arms qualified.



**Reconstruction and endpoints.** V1 (initial metric multidimensional scaling, stopped) was an initialisation/stopping-adjustment control. V2 was the only optimised reconstruction method; no second optimised reconstruction method was evaluated as a sensitivity analysis. V2 (deterministic L-BFGS mean

fitting; 100 outer steps, learning rate 1.0, chain-adjacency weight 5.0, history 20, strong Wolfe,

float32) was applied from the same original-prediction starting coordinates for every arm, without

recomputing the initial scaling after the artificial edit. Arm gain was defined as

G_arm = RMSD_mirror(uncorrected V2) − RMSD_mirror(corrected V2 arm), so that positive values mean lower

mirror-allowed RMSD after the edit; D = G_long − G_short. A rigid-body-only RMSD (same coordinates, no

extra optimisation) is reported as a scoring sensitivity. Protein values were averaged over the three

sampling repeats and then over the three pair-track training seeds; the base model is reported separately

as a single-seed second source, not as an independent method family. The 12 proteins/clusters were treated

as the resampling units. The reported cluster-percentile bootstrap interval (5,000 resamples; recorded

seed 20261105) was taken from the saved author-packet record and was not recomputed here.



**Results.** The primary development-set diagnostic is summarised in the table below. The mean D was

−0.00496550564300263 Å (sd 0.016868968337092057), the recorded cluster interval

[−0.015717741097665, 0.00218376736094175] crossed zero, and 8 of 12 proteins had a positive D. The arm means had opposite signs (G_short +0.00395210879 Å; G_long −0.00101339685 Å). Protein-level heterogeneity is described by the eight positive and four negative D values, rather than inferred from the signs of these two means.



| Quantity | Value |
|---|---|
| D mean (pair-track, 3 seeds) | −0.00496550564300263 Å |
| D sd | 0.016868968337092057 Å |
| Recorded cluster 95% interval | [−0.015717741097665, 0.00218376736094175] |
| Protein directions | 8 positive, 4 negative |
| G_short / G_long / G_random means | +0.00395210879 / −0.00101339685 / +0.00022741965 Å |
| Base seed 20261023, D mean and recorded interval | +0.00151333308 Å; [−0.00168712239, 0.00488879094] |
| Rigid-body RMSD sensitivity, D mean | −0.00617447957 Å |
| V1 stopping control to uncorrected V2 | 12.64665131 → 14.23691289 Å (separate from G) |
| Most negative protein 2G8H | D = −0.05297718477424023 Å; contribution −0.004414765398 Å |
| Descriptive leave-one-out mean without 2G8H | −0.000600807540 Å (description only; not a replacement) |
| Largest positive protein 1QGP | +0.006657006448895331 Å |



The most negative protein was retained in all reported means; the leave-one-out value is descriptive and

is not used as a replacement estimate. Across the diagnostic, 532 structures were delivered (48 V1,

48 uncorrected V2, 432 corrected V2, two truth controls and two no-edit controls) and 482 optimisations

were recorded. Sixteen cumulative forward calls (14 in the earlier process and 2 issued later) are the

recorded forward count; the exact total number of structure builds is UNKNOWN (532 delivered plus one

conditional retry and 48 implicit initialisations yields a source-code conditional derivation of 581,

which is not a measured execution ledger). The NLL change used to match the arms is not converted into a

structural error in Å; a nats-to-Å conversion is not justified by these materials.



**Interpretation boundaries.** These numbers describe a finite artificial diagnostic on development

material under one fixed decoder. They cannot be read as a long-range advantage, as evidence that long and

short separations are equivalent, as absence of an effect, as a pure sequence-separation causal effect, as

sufficient power, or as independent/natural validation. Several competing explanations were not

discriminated: the artificial edits are weak; the optimiser response and its finite convergence could

dominate sub-hundredth-Å differences; original pair difficulty and physical distance differ between the

short and long arms; the frozen macro weighting conditions what is measurable; and one protein strongly

influences the mean. The base model shares the training source and is only the minimum second prediction

source.



**Reproducibility and remaining unknowns.** The table above is reproducible from the author packet at the

level of table arithmetic and recorded intervals; the interval itself is a saved record and was not

recomputed. For this artificial diagnostic, this review packet does not include the full 90-bin prediction arrays or forward cache, and the perturbation entry was not validated end-to-end. A complete probability-level reproduction from this packet is therefore not available. A new independent source was not available; the nominal sealed candidate partition remains

at 1,463 members/681 clusters with 274/274 used, 1,189 remaining members in 518 clusters, 382 members in

111 partially used clusters and 807 members in 407 clusters without used members; the access history of

the 807 members is UNKNOWN. The 30% identity/bidirectional 80% coverage screening was not executed for a

future corpus. A-M4 independent confirmation was not executed, the natural same-protein design remains

NOT_READY, and the minimum scientifically meaningful difference in Å remains UNKNOWN. The LOCK draft

remains unsigned and is marked SUPERSEDED_FOR_EXECUTION / NOT_AUTHORIZED; no unsealing, experiment,

training, upload or submission is authorised by this note.



## Supplementary Note B. Preregistered confirmation stage: prerequisite audit and gate status



> **Historical record.** This note and its gate matrix are preserved from the earlier A1P/A1R programmes for lineage. The PASS entries, the threshold table and the 22-second p90 cost projection are historical records; they were not revalidated by the A1R1 material revision, and the source entry is an operational screening record rather than an independent qualification. See ERRATA_AND_LIMITS E06.



**Status: NOT STARTED. No new test coordinates were retrieved.** This note documents the measured evidence

for why the preregistered independent-confirmation stage was not unsealed. It is not a scientific result and

does not change any earlier exploratory estimate.



**Inputs and entry checks.** The frozen handoff was verified byte-for-byte (packet 62,487,113 B,

SHA-256 2f7d8b250d120cf27899d303af0102f80d0ef0b398b7ba832ece455ebb05cc62; 189 unique members/188 manifest

rows). All 18 frozen checkpoints loaded with strict=True (203,597 parameters for the pair-track/capacity roles,

88,362 for the base roles). The real-entry gate performed 144 fresh forwards on two smoke proteins

(normal/repeat/clean/perturbed): repeat and clean reruns were bitwise identical, and a real perturbed-entry

test changed the label record hash and downstream true distances while the model input/output hashes stayed

identical. Eight alpha-zero optimisation pairs reproduced coordinates exactly, two truth checks gave

0.168 A and 0.065 A mirror RMSD, and independent CPU toy checks for the macro weighting and edit gain passed.



**Development design.** From the already-viewed FHS-512 development material, 48 clusters were frozen

(the old 12 retained, 36 added by a pre-registered hash order; one protein per cluster): 864 fresh

sequence-only predictions and 864 unique initial structures were generated and verified. No test structure

was read at any point.



**Numerical step-stability audit.** Before any development endpoint was read, both frozen optimisation

methods were compared across 100/300/1000 outer steps on the eight calibration clusters and six full-AA outputs.



| comparison | method | n | rel change median | rel p90 | rigid RMSD median (A) | RMSD p90 (A) | criterion met |
|---|---|---|---|---|---|---|---|
| 100→300 | A | 480 | 3.422e-03 | 1.302e-02 | 2.8021 | 6.8761 | no |
| 100→300 | B | 192 | 6.382e-02 | 1.036e-01 | 4.3777 | 5.5506 | no |
| 300→1000 | A | 480 | 9.360e-08 | 6.665e-04 | 0.0104 | 1.7047 | no |
| 300→1000 | B | 192 | 1.463e-02 | 3.020e-02 | 5.1916 | 7.9141 | no |



Thresholds were fixed in advance (relative objective change median ≤1e-4 and p90 ≤1e-3; rigid-superposition

RMSD median ≤0.01 A and p90 ≤0.05 A; all runs finite and terminal objective not materially higher). The

100→300 comparison failed for both methods and the 300→1000 comparison also failed, so no step count is

admissible under the preregistered rule. Substituting a different optimiser, tolerance or step grid would

change the scientific design and was not done.



**Budget projection.** The earlier programme recorded approximately 1.98e5 GPU seconds for 6,912 development optimisations, using 22 seconds per optimisation and a 1.3 multiplier. The delivered evidence does not establish the complete per-task provenance of that p90 cost. This is a historical projection, not a newly measured or revalidated requirement. The numerical prerequisite failure and the decision not to start confirmation remain unchanged.

**Gate matrix.**



| gate | status | evidence |
|---|---|---|
| S0_input_identity | PASS | handoff 62,487,113 B / 2f7d8b25..., 189/188, external receipt match |
| S0_model_qualification | PASS | 18/18 strict load; 203,597 / 88,362 params |
| S1_entry_gate | PASS | 144/144 fresh forwards; perturbation entry; alpha0/truth/toy checks |
| S2_sampling_design | PASS | dev48/dev8 frozen; 864 predictions + 864 X0 verified |
| S2_numeric_step_freeze | FAIL | 100->300 failed stability; 300->1000 evaluation; steps={'A': None, 'B': None} |
| S2_dev_GPU_budget | FAIL | projected dev GPU 197683 s vs remaining 72202 s (80% rule 57762 s); p90/opt=22.0 s |
| S3_source_ready | PASS (operational screening only) | 55 candidate clusters; independent qualification not established; coordinate GET=0 |
| S4_RUN_LOCK | NOT_SIGNED | lock only if all gates pass; test stays sealed otherwise |
| S5_A1 | NOT_STARTED | no unsealing if S4 not signed |



**Decision.** The unique RUN_LOCK was not signed and the test remained sealed. Program status is

A1_NOT_STARTED_PREREQUISITE_FAILED. The existing exploratory development evidence (old 12-cluster diagnostic),

the model library, the 48-cluster prediction/initial-structure data, the source-screening evidence and this

audit are delivered; no A1 effect estimates, no natural-validation result and no independent confirmation are

reported.



## Supplementary Note C. Post-review repair and A1-F gate status



**Status: A1F_NOT_STARTED_PREREQUISITE_FAILED.** The old A1P status remains

A1_NOT_STARTED_PREREQUISITE_FAILED / NUMERIC_NOT_READY and is not rewritten as a pass. No new test coordinate

was requested; the earlier evidence that the test was not unsealed is unchanged.



**Index repair.** Probabilities, log-probabilities, p_true and expected distances are table lookups in the

full-sequence pair matrix and therefore must use i_full/j_full; coordinate operations use the compressed

node indices i/j; chain terms never cross gaps. Recomputing with this convention changed the stored expected

distances for 90 of 864 development output dependencies, all from the five proteins whose parsed

residue set differs from the full sequence (PDB__1QGP__chA__b99308d69a9d, PDB__2G8H__chA__b666e9ab16a0, PDB__2H9U__chA__626fff45c8b0, PDB__2O4X__chB__194ee99c28c2, PDB__5LBH__chA__a6c80c2b5def). Initial structures for those dependencies were rebuilt

from corrected targets; the unchanged dependencies were verified identical and old files were retained.



**Final-objective re-evaluation.** Direct evaluation at the saved final coordinates was compared with the old optimiser step-return records for 2,016 calibration task components. The comparison is mixed by construction: for 1QGP (252 rows) target, B-weights and X0 reference were also corrected, so all 252 rows differ (median absolute gap 4.457, maximum 6.673); for the other seven proteins (1,764 rows) 1,295 differ above 1e-9 (median 1.815e-6, maximum 0.01718). The overall 1,547 differing records (median 6.292e-6) are therefore not a pure step-return-error distribution, and equal terminal flags do not demonstrate convergence under the corrected targets. Method A uses an objective in squared angstroms and method B is dimensionless; pooled differences across these objectives do not share one physical-error unit.



**Fault classes.** 16/16 synthetic parent/recovery scenarios (including inner dependency invalidation, timeout tree kill, orphan reconciliation, damaged output, failed receipt, science-false non-zero exit and read-only old-state boundary) passed. These are synthetic script-level records only: the 29 recorded parent START/CHILD_PID/END events and 4 skips do not cover every scientific script or the eight MMseqs child processes, the old-state read-only check is a static string check, and the dependency test used a synthetic dep_reader rather than the real prediction/X0/optimisation cache keys. Full-pipeline validation is not claimed (see ERRATA_AND_LIMITS E04).



**Natural matching feasibility (NLL only, frozen rule).** Coverage by eta grid: 0.001:6, 0.002:7, 0.005:11, 0.01:11; best 11/48

against the pre-registered minimum of 24; no eta qualifies. The natural-matching entry condition for the new

fixed-budget study is therefore not met.



**Common support capacity.** 8/8 calibration clusters satisfy the 24-cell capacity requirement

(sumQ>=32 for every full-AA output and repeat); gate: PASS.



**Source recheck.** Operational screening record only: 587 candidate sequences, 67,879 guard sequences, 472 main and 523 conservative exclusions (472 overlapping), 64 remaining, 55 clusters and a top-32 ordering. The cg/gc/cc TSVs contain 112,111/370,465/5,177 rows with maximum per-query returns of 2,388/60/43, and eight commands exited 0. Independent qualification was not established: candidate-to-guard identity/PDB/known-UniProt exclusion joins, a separate representative re-search, duplicate/conflict FASTA counting and the complete search warning log are not present in the delivered evidence, and the databases were built with 32 threads while searches used 4. No coordinate or structure data were downloaded in this program.



**Natural filter bottleneck counts.** The staged counts below were derived only from the existing 864-row NLL table under the fixed rule (both candidates t >= 0.005 nats; |t_j - t_k| <= 0.10*min(t_j, t_k); |l_j - l_k| >= 0.01; then the eta grid). They describe a design bottleneck and do not change any threshold, list or entry decision.



| stage | role pairs | seed blocks | proteins |
|---|---:|---:|---:|
| all fixed role pairs | 1440 | 144 | 48 |
| both candidates t >= 0.005 | 477 | 108 | 46 |
| relative 10 percent rule | 41 | 33 | 23 |
| long-layer difference >= 0.01 | 20 | 17 | 13 |
| eta <= 0.001 | 6 | 6 | 6 |
| eta <= 0.002 | 8 | 8 | 7 |
| eta <= 0.005 | 15 | 14 | 11 |
| eta <= 0.01 | 18 | 15 | 11 |



**Material revision corrections (A1R1).** This supplement was revised once, without new experiments. The main corrections are: the final-objective comparison is reported separately for the 1QGP mixed-reference group and the other seven proteins, with no convergence claim; the fault records are limited to synthetic scenarios; the source screening is an operational candidate record, not independent qualification; common-support 8/8 is capacity only; the natural coverage is 6/7/11/11 with the earlier "13/48" figure annotated as stale; and the earlier PASS/22-second projection tables are marked historical. See the accompanying ERRATA_AND_LIMITS file for the itemized list.



**Decision.** Under the D10 conditional route the failure of a required cheap gate ends the route without

opening coordinates; the deliverable is a repaired, honest partial package. The fixed-300-step A1-F question

remains open and is not claimed to be answered.



## Supplementary Figures S1-S4

These four audit figures were regenerated in this revision from the saved R0 scalar tables (source columns noted per caption). They are descriptive audit material: they do not recompute probabilities, objectives, coordinates or intervals.



**Supplementary Figure S1.** Development outputs requiring dependency review (source: a1r_tables/R0_INDEX_DEPENDENCY.csv) after the corrected full-sequence / parsed-residue index separation. Bars show, per development protein, the number of the 18 frozen outputs whose stored expected-distance target and initial structure depend on the corrected lookup; five proteins show 18/18 and the remaining 43 show 0/18.



**Supplementary Figure S2.** Natural-matching coverage of the frozen 48-protein development cache (recorded values from the frozen A1R analysis; plotted without re-selection) under the NLL-only rule. Bars give the number of proteins with at least one qualifying same-protein, same-seed role pair at each eta value (6, 7, 11 and 11 for eta = 0.001, 0.002, 0.005 and 0.01); the dashed line is the pre-registered minimum of 24. This is a design-feasibility bottleneck, not an effect estimate.



**Supplementary Figure S3.** Common-support capacity inventory (source: a1r_tables/R0_COMMON_CAPACITY.csv, per-protein minimum sumQ) of the eight calibration clusters (minimum over the 6 full-AA outputs x 3 repeats of sumQ across the 24 NLL x true-distance cells). The dashed line is the capacity threshold sumQ = 32; all eight proteins pass. The three repeats repeat the same cell inventory; this is not structural sensitivity.



**Supplementary Figure S4.** Distribution of the absolute difference between the direct final-coordinate objective and the old recorded step-return value over the 2,016 calibration task components, split by objective method in two panels: (A) method A uses an objective in squared angstroms, (B) method B is dimensionless (its weighted objective has no physical unit). The two panels must not be compared on a common physical scale. Within each panel, the 1QGP records (for which target, B-weights and X0 reference were also corrected) are shown separately from the other seven proteins. Zeros or near-zero differences are displayed at a floor of 1e-18 only for logarithmic visibility; this floor is a display device and not an objective value. The figure does not establish convergence, equivalence, or a pure return-value error distribution.
