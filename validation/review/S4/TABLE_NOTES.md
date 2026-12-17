# Table guide

These CSV files preserve the manuscript display values, including rounding, signs and confidence intervals. Row is a local display index. Read identifiers as text. Use S3 for endpoint contrasts and holdout calibration. A cluster on FHS is a historical isolation group. Each holdout cluster contributes a single chain. Supplementary Tables S1–S13 and Supplementary Data S1–S4 use distinct numbering.

## Table 1 | Data partitions, training budgets and evaluation roles.

Table 1 → S3 membership and samples for the current training and test partitions. Development history is described in the article.

- [Table 1](tables/Table1.csv) — Data partitions, training budgets and evaluation roles.

Update counts refer to a single run of the indicated length. The two sets of 300 chains served different purposes.

## Table 2 | Distance losses and paired contrasts for Pair-track trained on 1,024 proteins.

Table 2 → S3 scores and intervals. Historical losses retain four decimals.

- [Table 2](tables/Table2.csv) — Distance losses and paired contrasts for Pair-track trained on 1,024 proteins.

NLL, negative log-likelihood in nats. Native and constant denote separate models. The contrast is constant minus native at each epoch. The last row for each set reports the change in this contrast, calculated before rounding. Historical losses retain their archived precision. Intervals resample historical isolation groups for FHS and sequence clusters for the holdout.

## Table 3 | Contact calibration error for Pair-track at epoch 20 by aggregation rule.

Table 3 → S3 contact bins and calibration for the two holdout sizes. FHS-512 values are archived summaries.

- [Table 3](tables/Table3.csv) — Contact calibration error for Pair-track at epoch 20 by aggregation rule.

Expected calibration error is dimensionless. Differences use constant minus native before rounding. Each entry averages three seed-specific estimates. Pooled estimates combine eligible pairs before computing the error. Per-protein estimates give each protein equal weight.

## Table 4 | Reporting recommendations for comparisons of sequence inputs.

Table 4 contains reporting guidance. The rows are not quantitative observations.

- [Table 4](tables/Table4.csv) — Reporting recommendations for comparisons of sequence inputs.

These recommendations follow from the comparisons in this study. Their relevance depends on the evaluation task.

## Table S1 | Historical training sets and endpoints

Historical summaries. The 1,024-protein endpoints on FHS can be checked in S3 scores.

The fixed endpoints report mean negative log-likelihood (NLL) in nats across three training seeds. The development set contained 66 chains. FHS-512 comprised 512 chains from 505 PDB entries in 223 historical isolation groups. These groups combined sequence similarity, exact sequence matches, shared PDB entries and protein accession links. Throughout the tables, each protein denotes one chain.

- [Table S1A](tables/TableS1A.csv) — Base at fixed epochs

- [Table S1B](tables/TableS1B.csv) — Pair-track at fixed epochs

Δ is constant minus native NLL. The intermediate training sets were not fully nested. Pair-track trained on 1,024 proteins had the lowest native development loss at epoch 20. The selection record also contains evaluation scores, so blinding is uncertain. Separate runs supplied the historical 20- and 40-epoch endpoints. We could not verify that the two budgets followed identical trajectories up to epoch 20.

- [Table S1C](tables/TableS1C.csv) — Development-selected checkpoints for 128 proteins versus fixed checkpoints for 1,024

- [Table S1D](tables/TableS1D.csv) — Fixed endpoints with equal update counts

- [Table S1E](tables/TableS1E.csv) — Change in Δ from 128 to 1,024 training proteins at epoch 20

The two budget comparisons report NLL for 128 minus 1,024 training proteins with paired protein bootstrap intervals. The smaller and larger sets used 32 and 256 updates per epoch. Selected steps follow seeds 20261023, 20261024 and 20261025. Equal updates imply different numbers of passes.

A separate single-seed trajectory selected epoch 12 on development data (FHS NLL 3.5801 versus 3.6482 at epoch 40). The three-seed fixed epoch-40 value was 3.6253. The scaling comparison uses separate three- and five-seed summaries. A dash denotes an unreported count.

## Table S2 | Selection of the independent holdout

S3 samples, membership and strata. Screening exclusions are recorded totals.

Local records date the protocol to 15 December 2026 at 08:40:10 (UTC+8) and the first candidate request to 08:46:28. There was no public registration. The search covered releases through 9 December 2026. Later releases are those after 11 November 2026.

- [Table S2A](tables/TableS2A.csv) — Selection by release period and resolution

- [Table S2B](tables/TableS2B.csv) — Exclusions and retained observations

Each entry had one protein entity and one to four identical chains. Eligible chains had 40–256 standard residues, at least 40 resolved Cα atoms and at most 10% missing positions. We chose the most complete eligible chain in the first model, breaking ties by chain identifier.

Within each resolution tier, we screened later releases first, followed by earlier releases in descending order of year. For each earlier year, we sorted uppercase PDB identifiers by ascending SHA-256 hash and screened batches of up to 500. For representative selection, we retained the same tier and release priorities but sorted ties by the SHA-256 hash of the uppercase PDB identifier, a colon and the original label_asym_id.

We used MMseqs2 release 18 with sensitivity 7.5, alignment mode 3 and coverage mode 0. Exact sequence matches or alignments in either direction with ≥30% identity and ≥80% coverage of both sequences linked candidates. We took the first chain in each connected component. After the first complete batch yielding at least 300 components, we retained the first 300 representatives in the same order.

- [Table S2C](tables/TableS2C.csv) — Descriptive contrasts by release period and resolution (nats)

The final screen detected no qualifying match among holdout representatives or against the exclusion, training or development sets. It cannot rule out distant relationships. The original training set retained five internal pairs with qualifying matches. Separately, five training chains matched six FHS chains and two training chains matched two External274 chains. The training screen identified 929 potential additions, fewer than the 1,024 needed for the larger expansion. Under the prespecified fallback rule, we selected the first 512 in ascending order of the SHA-256 hash of the sample identifier. A further check prompted one replacement before training (Table S4).

Δ is constant minus native loss. D = Δ40 − Δ20. Release and resolution groups overlap. Dashes denote empty strata. Only 16 later releases entered the holdout, limiting inference about temporal generalisation. The selection order favoured high resolution and recent release. The overall intervals describe variation across selected clusters with the fitted models fixed.

## Table S3 | Pair-track contrasts by training seed

S3 scores. Subtract within each protein and seed before averaging.

We evaluated the same Pair-track models trained on 1,024 chains on both sets. The sole primary comparison was the mean D on the holdout. The protocol also specified the epoch-20 advantage and contact calibration, descriptive release and resolution strata, and the difference in D between training sizes as secondary analyses.

- [Table S3A](tables/TableS3A.csv) — FHS-512, 512 proteins in 223 clusters

- [Table S3B](tables/TableS3B.csv) — Independent holdout, 300 chains in 300 clusters

Δ is constant minus native negative log-likelihood in nats. D = Δ40 − Δ20. Counts give decreases, ties and increases in Δ. A decrease need not reverse the input ranking.

The mean row counts directions after averaging the three paired seed differences within each protein. Contrasts use unrounded losses.

At epoch 40 the holdout estimate was negative for seed 20261023. All three mean changes were negative on each set. Table 2 gives the overall intervals. In Supplementary Data S3, link scores.csv to samples.csv by sample_id. The 19,488 scores cover 812 evaluation chains across the analyses. Pair inputs and endpoints within chain, model, training size and seed before averaging over seeds.

## Table S4 | Expanded Pair-track training

S3 scores and intervals for expanded training, compared with 1,024.

The 512 additions came from the eligible pool described in Table S2. All original 1,024 training chains remained in order. The two training sizes shared the same 300 holdout chains.

- [Table S4A](tables/TableS4A.csv) — Negative log-likelihood by training seed (nats)

- [Table S4B](tables/TableS4B.csv) — Expanded training on 1,536 proteins

- [Table S4C](tables/TableS4C.csv) — Paired estimates and 95% cluster intervals (nats)

Δ is constant minus native negative log-likelihood in nats. D = Δ40 − Δ20. Counts give decreases, ties and increases in Δ. A decrease need not reverse the input ranking.

The mean row counts directions after averaging the three paired seed differences within each protein. Contrasts use unrounded losses. An additional search of the 512 selected chains detected a match missed in the larger pool (36.3% identity, full coverage). On 15 December 2026 at 11:45:13 (UTC+8), before training, we kept the higher-ranked 2CSZ-A and replaced 1WEQ-A with the first reserve, 3UT7-A. The recheck left the development and holdout sets unchanged.

For each input and seed in the expanded runs, both training budgets gave identical weights at epoch 20. Expansion increased updates from 5,120 to 7,680 at epoch 20 and from 10,240 to 15,360 at epoch 40. We used the same 10,000 paired draws of 300 clusters for both sizes (seed 20261215). The interval for the difference in D includes zero. It does not establish equivalence.

## Table S5 | Historical Base scores

S3 scores and intervals for the historical Base model.

The exploratory Base analysis used 6,144 saved scores from 12 runs trained on 1,024 proteins. Base and Pair-track shared the same 512 FHS chains in 223 historical isolation groups.

- [Table S5A](tables/TableS5A.csv) — Negative log-likelihood by training seed (nats)

- [Table S5B](tables/TableS5B.csv) — Paired contrasts on FHS-512

- [Table S5C](tables/TableS5C.csv) — Paired estimates and 95% cluster intervals (nats)

Δ is constant minus native negative log-likelihood in nats. D = Δ40 − Δ20. Counts give decreases, ties and increases in Δ. A decrease need not reverse the input ranking.

The mean row counts directions after averaging the three paired seed differences within each protein. Contrasts use unrounded losses.

Paired resampling used 10,000 draws of 223 clusters, with seed 20261107 for Δ20 and 20261111 for Δ40 and D. All three mean contrasts changed sign.

Recorded band losses reproduced all protein scores. No new Base predictions were generated. Checkpoint identity was less certain at epoch 40. Sharing FHS-512 with Pair-track limits the independence of this comparison.

## Table S6 | Composition, position and shuffled training

S1 shuffled-training files and historical control summaries.

Historical Pair-track controls used 1,024 training proteins and 20 epochs. Negative log-likelihood (NLL) is in nats on FHS-512. Each protein contributes the mean of three fixed seeds.

- [Table S6A](tables/TableS6A.csv) — Input comparisons against native training

- [Table S6B](tables/TableS6B.csv) — Matched controls with two sampling units (bootstrap seed 20261030)

- [Table S6C](tables/TableS6C.csv) — Shuffled training evaluated on native sequences

The first panel uses the listed input minus native. Cluster intervals use 223 clusters and seed 20261103. Protein intervals resample 512 proteins individually. The last panel uses the same shuffled-training point estimate with 10,000 paired cluster draws. A dash marks an unavailable interval or the reference.

Matched composition averages token embeddings using chain frequencies. Unmatched composition projects a 20-component composition vector to 64 dimensions. Matched position bypasses a 1,344-parameter dictionary, leaving 202,253 other parameters. Identical totals do not imply equal active capacity.

Shuffled training permuted each chain anew every epoch. Positive counts refer to the named difference being above zero. For composition minus native, the protein interval excludes zero but the cluster interval includes it. The residual difference cannot isolate a contribution of residue order.

## Table S7 | Perturbations of frozen predictors

S2 groups P2 and S4 FigureS3_points for the full shuffle. Other perturbations are historical summaries.

At epoch 20, each native Pair-track model trained on 1,024 proteins was held fixed. R is perturbed minus original negative log-likelihood in nats. Positive values favour the original input. All 512 FHS proteins in 223 clusters were retained.

- [Table S7A](tables/TableS7A.csv) — Historical perturbations with cluster resampling (seed 20261030)

- [Table S7B](tables/TableS7B.csv) — Full shuffle by sequence separation (seed 20261030)

- [Table S7C](tables/TableS7C.csv) — Alternative sampling units (seed 20261103)

- [Table S7D](tables/TableS7D.csv) — Whole-sequence shuffle by recorded training seed

We averaged eight full shuffles, four block perturbations or four circular shifts per protein within seed, then averaged three seeds. Omitting one cluster at a time gives a sensitivity range. Constant, composition and position controls had zero recorded differences.

Full shuffling reduced loss in 27 proteins. Sensitivity of fixed predictors does not identify what was learned from sequence order during training. Table S12 distinguishes the interval quoted in the text from the earlier versions.

## Table S8 | Historical external evaluations

S2 P3, S4 FigureS3_points and Table S12. External274 losses are archived summaries.

These exploratory epoch-20 comparisons used two historical sets. External274 comprised reserved chains from the original source. Historical recent-PDB comprised 300 chains screened against 67,579 sequences. Neither set contributes to the independent holdout.

- [Table S8A](tables/TableS8A.csv) — Earlier archived losses and paired intervals (nats)

- [Table S8B](tables/TableS8B.csv) — Historical recent-PDB, Pair-track at 1,024 training proteins

- [Table S8C](tables/TableS8C.csv) — Pair-track on historical recent-PDB by separation

Native and constant report mean negative log-likelihood in nats. Δ is constant minus native. Wins count paired chains with no ties. Intervals resample chains after averaging three saved scores. External274 had 274 singleton clusters. The historical recent-PDB records lack cluster identifiers.

The three pass labels follow the saved loop order. Their identity as distinct training seeds is unverified. The last pass alone cannot represent the three-pass mean. Table S12 gives the later chain interval [0.05023, 0.08095] used for Pair-track in the text. Dashes indicate intervals omitted from the source summary. Neither historical evaluation estimates a change across epochs.

## Table S9 | Distance bins, score weighting and calibration

S3 contact_bins and calibration for panels D and E. A–C use historical summaries.

Unless specified, the historical results use Pair-track trained on 1,024 proteins and evaluated on FHS-512 at epoch 20. Δ is constant minus native. Negative log-likelihood (NLL) is in nats. Calibration errors and contact scores are dimensionless.

- [Table S9A](tables/TableS9A.csv) — Training targets and the common 18-bin grid

- [Table S9B](tables/TableS9B.csv) — Historical metrics at epoch 20

Own-grid intervals use 10,000 paired protein draws (seed 20261030). Raw NLL depends on the target grid. Common edges are 4, 8, …, 68 Å. Each training bin contributes all its mass to one common bin. Probabilities were clipped to [10⁻³⁰, 1] and renormalised. Exact edges enter the higher bin.

Historical band-equal NLL uses the cluster interval with seed 20261103. Per-protein pair NLL and expected calibration error (ECE) intervals use 10,000 paired draws of 223 clusters with seed 20261030. Reversing the original contrast requires negating and exchanging the bounds. Differences use unrounded scores.

- [Table S9C](tables/TableS9C.csv) — FHS-512 contact counts at probability ≥0.5

A contact is a Cα distance below 8 Å at separation ≥4. Its probability sums the first 13 distance bins. Distance ECE instead compares the highest bin probability with the frequency of correctly predicting that distance bin. Ten equal-width probability bins use observed mean probabilities. Empty bins are skipped.

Each FHS seed covers 6,390,506 pairs. Across seeds each input has 506,352 true contact observations on the same 512 proteins. TP, FP and FN denote true positives, false positives and false negatives. Precision is TP divided by calls and recall is TP divided by true contacts. Constant input made no calls for seed 20261025, so its individual precision is undefined.

- [Table S9D](tables/TableS9D.csv) — Holdout contact ECE at epoch 20, trained on 1,024 proteins

- [Table S9E](tables/TableS9E.csv) — Holdout contact ECE at epoch 20, trained on 1,536 proteins

The holdout has 3,620,632 pairs per seed on 300 chains. Pooled ECE combines pairs within a seed before taking absolute calibration gaps. Per-protein ECE computes the gaps separately for each chain. Each nonempty bin is weighted by its pair fraction. The ranking of three-seed means reversed across aggregation rules at both training sizes. Two of the three fixed seeds showed this reversal at each size. Seed 20261025 favoured native input under both rules at both sizes.

In Supplementary Data S3, match contact_bins.csv to scores.csv by score_id. Each of 3,600 holdout scores at epoch 20 has ten bins, giving 36,000 rows. Observed contact counts alone cannot reconstruct ECE. Historical FHS calibration uses archived summaries. Some historical seed fields labelled protein_layer_equal contain pair means. We used the corrected metric definitions and model summaries.

## Table S10 | Architecture controls and reference models

Historical architecture, distance grid, ablations, training-only priors and encoder summaries.

Historical comparisons use FHS-512 (512 proteins in 223 clusters). Neural controls below used 1,024 training proteins and 20 epochs. Negative log-likelihood (NLL) is in nats. The Pair-track reference used native input.

- [Table S10A](tables/TableS10A.csv) — Architecture and scoring paths

- [Table S10B](tables/TableS10B.csv) — Finite boundaries for the 90 distance bins

Exact boundaries enter the higher bin. The final bin starts at 128 Å. Removal of the added separation embedding leaves the original pair features intact. Model names alone do not establish that input replacement occurred. Four early experiments labelled as having constant controls were excluded because their input paths failed to establish that replacement. This exclusion concerns the early input implementation. The target-bin comparisons in Table S9 used a separate implementation.

- [Table S10C](tables/TableS10C.csv) — Ablations relative to Pair-track

- [Table S10D](tables/TableS10D.csv) — Ablation interval versions (95%)

The ablation differences are control minus Pair-track. Revised intervals resample three-seed means with seed 20261103. The earlier methods report seed 20261030, which the result files do not independently verify. Separate ablation seed rows are unavailable.

For the added separation ablation, the protein lower bound changes sign across versions. The cluster interval includes zero. Only the small model without blocks has a cluster interval excluding zero, and it also changes capacity substantially.

- [Table S10E](tables/TableS10E.csv) — Empirical priors using training labels only

- [Table S10F](tables/TableS10F.csv) — Frozen ESM-2 encoder with a trained prediction head on FHS-512

The global prior (B0) adds 0.5 to each of the 90 counts per protein, normalises and averages protein distributions. B1 repeats this within each separation band. The frozen B0 minus B1 difference was +0.1452 nats [0.1308, 0.1577] across 10,000 paired draws of 223 clusters (seed 20261103). Both priors had higher NLL than both trained inputs.

The ESM-2 comparison used the same 90-bin, band-equal score. Shuffling retained composition. A constant control was unavailable, so this contrast cannot estimate the sequence advantage defined in the main analysis.

## Table S11 | Coordinate reconstruction and artificial edits

S1 recorded decoder and artificial-edit statistics. Refer to Note A for conditions.

The historical reconstruction contrast is native minus constant root mean square deviation (RMSD) in Å. Negative differences favour native input. The edit diagnostic instead compares reductions in RMSD on 12 previously examined proteins.

- [Table S11A](tables/TableS11A.csv) — Historical reconstruction on FHS-512

- [Table S11B](tables/TableS11B.csv) — Between-run variation in reconstruction differences (Å)

- [Table S11C](tables/TableS11C.csv) — Artificial edit gains, allowing mirror superposition

- [Table S11D](tables/TableS11D.csv) — Pair-track diagnostic details

Protein bootstrap intervals condition on the recorded runs. The t intervals use three seed means with two degrees of freedom. Both t intervals include zero. The predictors differ in capacity, pair processing and auxiliary supervision.

Gain equals unedited minus edited RMSD under the same optimisation method. Positive gain means lower RMSD after editing. The long-minus-short gain is measured in Å and differs from the endpoint change in nats. Supplementary Note A describes matching and resampling.

## Table S12 | Sampling units and interval versions

S1 resampling records, S2 PRIMARY_RESULTS and S3 intervals.

Intervals are pointwise 95% intervals. In paired analyses, inputs and endpoints remain aligned within protein and seed. The original-scale holdout change was the sole primary comparison. The historical analyses were exploratory.

- [Table S12A](tables/TableS12A.csv) — Sampling rules for endpoint and historical comparisons

- [Table S12B](tables/TableS12B.csv) — Historical epoch-20 estimates cited in the text and earlier alternatives (nats)

FHS resampling used the 223 historical isolation groups in Table S1 (1–35 chains, median 1, mean 2.30). Holdout resampling used 300 sequence clusters with one chain each (Table S2). Each draw retains every member of every sampled cluster, including repeats. We divided the total by the sampled chain count and interpolated percentile limits linearly.

Δ is constant minus native NLL. The shuffle contrast is perturbed minus original NLL for frozen predictors. The text uses the 20261107 estimates from the version comparison. Table S7 also lists a separate perturbation recomputation. Table S3 gives the Pair-track training-seed estimates.

For D, the two endpoint estimates were paired within the same draws, including a separate epoch-20 calculation with seed 20261111 for FHS. The standalone FHS epoch-20 estimate uses seed 20261107 for its interval. Cluster intervals condition on the three fixed models per input and endpoint. No multiplicity adjustment was applied.

## Table S13 | Verification coverage and historical limitations

Historical records, S3 sampling and scores, Figures S4–S7 and Notes B and C.

The 15 December 2026 protocol specified the primary comparison before candidate selection. A later execution rule set which full outputs to retain before scoring. In ascending cluster-key order, we took the first chain with missing coordinates (8A9O-A) and the first complete chain (8TNC-A). The indexing error below concerns a separate historical development cache.

- [Table S13A](tables/TableS13A.csv) — What could be checked

- [Table S13B](tables/TableS13B.csv) — Later development checks and their scope

- [Table S13C](tables/TableS13C.csv) — Historical optimisation stability before the index repair

- [Table S13D](tables/TableS13D.csv) — Historical matching filters on the frozen development material

The four η thresholds are alternatives applied to the same preceding filter. The 13 proteins before the η test are not the final coverage. Supplementary Notes B and C give the decision rules and repair history.

The historical archive does not reconstruct the full training process, database search logs or every input. Repairing the later cache neither establishes contamination of all earlier outputs nor verifies every earlier processing path. Supplementary Data S3 contains saved band losses and holdout calibration bins. The internally retained pair losses, pair probabilities and full logits for the two selected chains are outside that package.
