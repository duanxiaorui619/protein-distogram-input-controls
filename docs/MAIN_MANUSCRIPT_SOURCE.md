> **Historical material (v1.0.1).** This document uses the earlier analysis, file layout and numbering. For the current paper use the [validation guide](../validation/README.md).

# How evaluation choices reshape input-control contrasts in protein distograms

Rui Duan^1

1 College of Chemistry, Beijing Normal University, Haidian District, Beijing 100080, China

Corresponding Author:

Rui Duan

College of Chemistry, Beijing Normal University, Haidian District, Beijing 100080, China

Email address: 2903037432@qq.com

Submission admin: Rui Duan, 2903037432@qq.com

## Abstract

**Background.** Small gains in protein distance prediction are hard to interpret because input, capacity, training budget and evaluation choices change together. A distogram is a discrete probability distribution over inter-residue distances for every residue pair in a protein, and its quality is summarised here by the negative log-likelihood (NLL) in nats, the natural-log unit of information.

**Methods.** We reanalysed saved experiments with compact, sequence-only distogram models: constant-token, composition-only, position-only and shuffled-sequence training controls, plus post-hoc perturbations of frozen predictors. A focused revision verified scalar-result pairing and computed three pre-specified post-hoc percentile-bootstrap intervals, separating protein-cluster sampling from chain sampling and fixed training-seed variation. No new model inference was performed.

**Results.** On FHS-512, a 512-protein frozen holdout set with 223 sequence clusters, full amino-acid input improved NLL over constant input by 0.0301 nats (current 95% cluster interval [0.0165, 0.0442]); this corresponds approximately to a per-pair likelihood ratio of 1.03 (exp 0.0301). The contrast on 300 similarity-screened recently released Protein Data Bank (PDB) chains was 0.0644 (chain interval [0.0502, 0.0809]). Whole-sequence perturbation of frozen predictors increased NLL by 0.0441 (cluster interval [0.0368, 0.0510]). Training budget, target bins and aggregation changed the comparisons; aggregation alone reversed the direction of a calibration comparison, and low contact recall limited structural interpretation. All intervals are exploratory and conditional on saved predictions.

**Conclusions.** The results support a modest input-associated distogram benefit and arrangement sensitivity of selected predictors, without identifying a residue-order mechanism or structural advantage.

## Introduction

Inter-residue distance distributions connect sequence-derived representations to geometric constraints, and they are used in substantially richer structure-prediction systems (Jones & Kandathil, 2018; Yang et al., 2020; Jumper et al., 2021). In a compact distance predictor, however, a small improvement does not show which properties of the input explain it: amino-acid composition, residue arrangement, positional information and optimisation can all contribute to the same aggregate score.

A constant-token control keeps length, position, chain information and the learned predictor. A composition control keeps a different subset of information, while a trained shuffled-input control and an intervention on a frozen predictor answer different questions. Control tasks can therefore constrain attribution without yielding a unique mechanistic explanation (Hewitt & Liang, 2019). Sensitivity to rearranged input is also compatible with a response to distribution change rather than to biologically useful order information alone (Geirhos et al., 2020).

Evaluation adds further choices. Training sets of different sizes receive different numbers of updates at a fixed epoch count; alternative bins define different discrete targets; and pair, protein and cluster weighting change the quantity being estimated. Repeated inspection of evaluation sets limits confirmatory interpretation even when an initial split was frozen. These issues motivate clear data roles and dependence-aware uncertainty (AlQuraishi, 2019; Kapoor & Narayanan, 2023).

A reasonable first response is that pretrained systems already predict inter-residue geometry far better, so why study an 88,362-parameter model at all. We do not dispute the accuracy gap. The compact setting is used here as an inspectability device: a self-trained model can be retrained with its input representation, capacity or training budget replaced one at a time, whereas a pretrained encoder can only be probed through a new head on a frozen representation. The absolute quality of a frozen ESM-2 representation with a trained head is far above that of the models studied here (Discussion), but that comparison does not permit the controlled substitutions the present questions require. The contribution is therefore an empirical account of those substitutions, not a new folding architecture and not a claim about state-of-the-art performance.

We use compact models as an inspectable evaluation setting. We ask how much saved predictive benefit full amino-acid input has over a constant control; what input controls and frozen perturbations do and do not identify; and how training and scoring choices affect the comparison. The aim is an empirical account of those dependencies, not a new folding architecture or a demonstration of sequence-order-specific structural recovery.

### Questions addressed

The paper asks four questions. Q1: under the tested controls, how large is the saved negative-log-likelihood difference associated with complete amino-acid input relative to a constant-token input? Q2: what do the different input controls and frozen-predictor perturbations identify, and what do they not identify? Q3: how do training budget, target bins and aggregation change the interpretation of the comparison? Q4: does the input-associated difference carry over to an external, similarity-screened recent-PDB set, and what do downstream structural and contact checks bound? Q1–Q4 map to the input-control, perturbation, training-and-metric and external-check results subsections, respectively; the calibration subsection reports one consequence of Q3, and a closing subsection collects the numeric sensitivities introduced by those comparisons. Q4 is a replication-and-boundary question, not a claim of a new mechanism.

### Contribution: four concrete lessons

The contribution is a set of bounded, checkable lessons rather than a claim of a new general law. First, training with shuffled sequences and perturbing a frozen predictor are different estimands; both reflect arrangement sensitivity, but neither isolates a residue-order mechanism. Second, at a fixed epoch count, sample size and update count are entangled, so a data-size contrast is not an update-budget contrast. Third, the reported input contrast depends on how NLL is aggregated across pairs, proteins and separation bands; an aggregation choice must be named rather than treated as a neutral detail. Fourth, contrasts computed under different target-bin definitions or on different distance grids are not interchangeable, even when each is internally valid. These are observations from this saved benchmark, not universal rules.

## Materials & Methods

### Data roles and scope

Historical data were derived from a Protein Data Bank chain export (wwPDB Consortium, 2019), with eligible single chains of 40-256 residues, at least 40 resolved C-alpha atoms and at most 10% missing residues. The archived split used MMseqs2 clustering with 30% sequence identity and 80% bidirectional coverage (Steinegger & Söding, 2017). The original ingestion database and complete logs are not available in the portable material. Table 1 distinguishes the evaluation roles.

Training sets contained 128, 256, 512 or 1,024 proteins. All retained the 128-protein core, but added subsets were not mutually nested; only the 128-versus-1,024 endpoint comparison is strictly nested. The dev66 set supplied the recorded checkpoint/configuration selection criterion. FHS-512 was initially frozen and subsequently reused for diagnostics, so its present analyses are exploratory. The 512 FHS chains have a median length of 155 residues (interquartile range 110-199; range 40-255). External274 is a reserved partition of the same source, not an independent acquisition pipeline.

The 300-chain recent-PDB set was historically screened against 67,579 Stage-A sequences at the stated identity/coverage criterion. No qualifying hits were reported. This does not exclude remote or structural homology; cluster identities were not saved, and a recent release window does not establish strict post-training temporal independence. The archived external manifest records chain lengths with a median of 158.5 residues (range 46-256), close to the FHS distribution. Its existing results must also be distinguished from the later, unopened confirmation candidates.

### Models and controls

The base model contains 88,362 parameters: learned token and chain-start embeddings, a sinusoidal position encoding, two encoder-only Transformer layers (width 64, four heads, 128-wide feed-forward, GELU activation, pre-layer normalisation) and a pair head. There is no dedicated [CLS] token; a learned chain-start embedding is added at each chain boundary. For a residue pair (i, j), pair features are formed from the encoder states h_i and h_j as the concatenation of h_i + h_j, |h_i − h_j| and h_i ⊙ h_j (three 64-dimensional blocks), a 16-dimensional clipped-separation embedding and a same-chain indicator, giving 209 dimensions. The 203,597-parameter pair-track variant adds a 33-by-209 relative-separation embedding and two residual per-pair LayerNorm/209→128→209 MLP blocks; those blocks do not communicate between pairs or implement triangle updates. A linear head maps the 209 pair features to 90 distance logits. Raw logits are symmetrised as z̃_ij = (z_ij + z_ji)/2 before the softmax, and logits of ineligible pairs are masked. Further architectural paths and target thresholds are retained in Supplementary Table S10.

FullAA uses native tokens. Constant substitutes one token while retaining length, position, padding and chain information. The non-matched composition control summarises each chain by its 20-dimensional amino-acid composition, projects that vector through a learned linear layer to the 64-dimensional token width and shares the result across all positions; it therefore retains composition, length, position and chain information but removes residue order. The capacity-matched composition variant instead keeps the pair-track skeleton and replaces the token embedding by a composition-weighted token-embedding dictionary. The position-only control removes amino-acid identity entirely, leaving only the chain-start embedding and the sinusoidal position encoding; its token dictionary remains in the parameter count but receives no gradient. In shuffled-sequence training, each training sequence is re-permuted once per epoch, deterministically from the training seed, the epoch index and the sample identifier, so a given epoch sees one fixed permuted sequence per protein; evaluation always uses the native sequence. This is distinct from rearranging inputs to an already trained predictor. All controls were trained from scratch under the recorded protocol. Capacity matching refers to the pair-track model (203,597 parameters), not to the 88,362-parameter base model. Matched total parameter counts do not imply matched active-gradient capacity, computation or optimisation difficulty. Parameter counts for the archived controls are 203,597 (pair-track fullAA, constant, capacity-matched composition and position), 202,760 (matched without residual pair blocks), 94,869 (small no-block), 196,700 (without added separation embedding) and 203,387 (without auxiliary contact loss) (Supplementary Tables S4 and S9).

### Targets, training and scores

Supervised pairs have resolved coordinates, are within-chain, satisfy i<j and have sequence separation at least four. The primary 90-bin target has unequal physical widths and an open final bin [128, infinity); the 89 finite edges run from 2 to 128 Å. Let P be the eligible pairs of a protein, z_p the symmetrised 90-dimensional logit vector for pair p, p_p = softmax(z_p) and k_p the true distance bin. The per-pair cross-entropy is −log p_p(k_p), and the softmax is taken over all 90 bins, including the open final bin. Training minimises the mean per-pair cross-entropy within each non-empty separation band (4-11, 12-23 and at least 24 residues), then averages the three band means. Evaluation NLL uses the same band-equal definition within each protein before averaging proteins. Raw NLL across different bin definitions is not directly comparable; the saved common-distance-grid comparisons are reported separately (Supplementary Table S3).

Contact metrics use the distogram marginal, not the auxiliary contact head. The contact probability of a pair is the summed probability of bins 0-12, that is P(distance < 8 Å); a pair is called a contact when this probability is at least 0.5 and the true C-alpha distance is below 8 Å. Precision and recall are pooled over all eligible pairs. Calibration is summarised by the expected calibration error (ECE; Guo et al., 2017), computed with 10 equal-width probability bins: pooled ECE weights each non-empty bin by its pair count and sums the absolute gap between observed and mean predicted probability, whereas protein-macro ECE computes ECE within each protein and then averages proteins, so that long proteins cannot dominate through pair counts (Supplementary Table S6).

Historical training used AdamW with learning rate 0.001, weight decay 0.0001, gradient clipping at norm one and effective batch size four. Primary model seeds were 20261023-20261025; the scaling analysis had five saved seeds. Twenty epochs give 640 updates for 128 proteins and 5,120 for 1,024. Update-matched arms and best-dev selection are distinguished from fixed endpoints. The main environment was PyTorch 2.5.0/CUDA 12.4 on an RTX 4060 Laptop GPU; this revision did not retrain or rerun those models (Paszke et al., 2019; Harris et al., 2020).

Define Δ = NLL(constant) − NLL(fullAA); positive Δ favours fullAA. For frozen perturbations, R = NLL(perturbed) − NLL(original). The whole-shuffle analysis averages eight saved repeat effects within seed, then three seeds within protein, then proteins. Block shuffles and circular shifts remain secondary archived comparisons. No rearranged input is treated as a native biological counterfactual.

### Distogram-to-coordinate decoder

The archived structural endpoints used an approximate decoder. Expected distances were obtained from the predicted distance distribution, the distance matrix was completed, and coordinates were obtained by classical multidimensional scaling (Gower, 1966) followed by a finite L-BFGS refinement (Liu & Nocedal, 1989). In the artificial diagnostic this refinement used at most 100 outer L-BFGS steps with a strong-Wolfe line search, memory 20 and float32 precision; it was a bounded fit rather than a certified convergence. A pre-registered step-stability audit compared 100, 300 and 1,000 outer steps and found no admissible step count, so convergence under the corrected targets is not claimed. The decoder was not re-executed in this revision, and the structural endpoints below are reported only as archived records (Supplementary Note A).

### Saved-result revision and statistical uncertainty

This revision used existing scalar-result tables, not probability arrays, coordinates or new forward passes. Three analysis families were fixed before the current calculation, with their historical outcomes already known: P1 (constant − fullAA), P2 (shuffled − original) and P3 (constant − fullAA). All required sample/seed pairs were checked, without an outcome-dependent subset. These rules are post-hoc revision specifications, not prospective preregistration.

For FHS, each protein's three fixed seed effects are averaged before paired cluster resampling of all 223 recorded clusters. Each sampled cluster contributes all its proteins, with duplicate clusters repeated, preserving the protein-macro estimand through the ratio of sampled effect sums to sampled protein counts. Recent-PDB uses paired resampling of 300 chains because no cluster assignment is available. Each family used 10,000 percentile resamples, independently initialised PCG64 seed 20261107 and linear quantiles. These intervals quantify sampling conditional on the saved seed-mean predictions; they do not capture all training-pipeline randomness (Efron, 1979). Seed means, ranges and standard deviations are reported separately. No new p-values, equivalence tests or power claims were generated.

All reported intervals are pointwise and exploratory; family-wise error is not controlled. The exploratory family comprises the three primary contrasts of Table 2 together with the secondary comparisons of Tables 3 and 4. We did not apply Holm, Bonferroni or any other multiplicity correction, and none of these intervals is used for confirmatory inference. The percentile intervals are not BCa intervals; at B = 10,000 the empirical Monte Carlo standard error of a 2.5% endpoint is 0.0001-0.0003 nats, and rerunning the resampling with three independent bootstrap seeds (20261107, 20261108, 20261109) shifted any endpoint by at most 0.0005 nats. Archived interval versions and their provenance are itemised in Supplementary Table S12. The current scalar reanalysis confirms pairing and arithmetic, not the correctness of every historical model evaluation.

### Error scope and downstream checks

The historical reconstruction pipeline contained a known index-mapping defect, affecting 90 of 864 development output dependencies; the analyses reported here read archived scalar records and do not pass through that entry (Supplementary Table S16). Complete historical runtime binding is unavailable, so this is a scope statement rather than end-to-end certification. Supplementary Figures S1-S4 summarise the dependency-review scope, the natural-matching coverage, the common-support capacity and the final-objective discrepancy distribution; they are descriptive audit material and do not recompute probabilities, objectives or intervals. Under the decoder and intervention settings studied, a corresponding structural benefit was not established.

## Results

### Input controls constrain a modest saved predictive benefit

The revised analysis retains a mean FHS fullAA benefit of 0.0301 nats, with the current cluster interval [0.0165, 0.0442] (Table 2; Fig. 1). FullAA had lower NLL for 366 proteins and higher NLL for 146 (no ties). The three saved seed-mean contrasts range from 0.0210 to 0.0389, and their standard deviation is 0.0090. This is an input-associated predictive difference under the tested settings, not an allocation of that difference to composition or order. For scale, 0.0301 nats corresponds to a per-pair likelihood ratio of about 1.03 (exp 0.0301).

The archived capacity-matched composition difference is +0.0101 nats, with a cluster interval spanning zero, whereas the position-control difference is +0.0296 (Table 3). A zero-spanning interval does not establish equivalence. Non-matched composition and shuffled-training comparisons answer related but distinct questions; their full records are retained in Supplementary Table S9. Architecture contrasts are likewise small and partly confounded by capacity: the significant archived no-block contrast also reduces the parameter count substantially. Total parameter matching alone does not identify a residual-block mechanism (Supplementary Tables S4 and S11).

The archived controls can also be placed on a common scale, because the composition, position and constant models were evaluated on the same proteins. Flipping the sign of the archived composition-minus-constant and position-minus-constant contrasts gives constant-minus-composition = +0.0200 nats (sign-flipped cluster interval [+0.0094, +0.0313]) and constant-minus-position = +0.0006 nats ([−0.0003, +0.0015]); both derived rows are shown in Table 3. Descriptively, composition alone accounts for about two-thirds of the 0.0301-nat constant-versus-fullAA contrast, position for about 2%, and roughly 0.010 nats remains unexplained by either control. This arithmetic is not a causal decomposition: the three models are separately trained instances, their capacity and optimisation paths differ, the archived intervals overlap, and a paired difference-in-differences resampling was not performed. It is a quantitative summary of what the saved controls jointly allow, not a mechanism claim.

### Frozen predictors respond to sequence rearrangement

Whole-shuffle perturbation increases NLL by 0.0441 nats, with current cluster interval [0.0368, 0.0510] (Fig. 2). The original input had lower NLL for 485 proteins and higher NLL for 27 (no ties); all proteins, including that negative tail, remain in the mean. Saved seed means range from 0.0391 to 0.0483, with standard deviation 0.0046. Block shuffling and circular shifts retain positive archived means (Supplementary Table S7).

This directly describes arrangement sensitivity of the selected frozen predictors. It does not separate biologically useful order information from the effect of moving away from the training distribution, and it does not resolve the comparison with a separately trained shuffled-input model. Positive saved long-band perturbation effects and the unresolved long-band fullAA-versus-constant training contrast are different estimands (Supplementary Table S13).

### Training and metric choices change the comparison

The five-seed endpoint comparison retains saved input contrasts of +0.0092 and +0.0344 at 128 and 1,024 training proteins, respectively (308 positive and 204 negative protein directions in the five-seed set). Their saved difference is +0.0252 with cluster interval [0.0097, 0.0427]. Intermediate training extensions are not nested. Update matching does not fully reproduce the larger-data endpoint; longer fixed training can perform worse, and a single best-dev trajectory must not be confused with a three-seed fixed-endpoint mean (Supplementary Tables S1 and S5).

The saved common-grid e20 input contrasts are +0.0245, +0.0173 and +0.0089 for 90-, 36- and 18-bin training (Supplementary Table S3). Aggregation changes the primary input contrast from approximately +0.0301 for band-equal protein macro to +0.0161 for the mean of protein pair-means and +0.0141 for pooled pairs. These are different scoring estimands, not contradictory measurements of a single invariant quantity (Table 4; Supplementary Tables S3 and S6).

The archived separation-conditioned empirical prior improves on a global prior but remains worse than both trained controls (Supplementary Table S8). That reference does not identify what the neural control learned. Contact recall for fullAA remains about 0.0938, despite improvement over constant; a lower NLL or a low ECE cannot be converted into an unsupported structure-accuracy claim (see below).

### Aggregation can reverse a calibration comparison

Contact ECE uses 10 equal-width probability bins. Under pooled weighting, fullAA has ECE 0.003446 and constant 0.001749 (difference −0.001697, favouring constant); under protein-macro weighting, fullAA has 0.009574 and constant 0.012385 (difference +0.002810, archived cluster interval [+0.001590, +0.004180], favouring fullAA). The two summaries use the same saved models and the same predictions and differ only in whether pairs or proteins carry the weight: pooled ECE is dominated by the pair counts of large proteins, whereas protein-macro ECE gives each protein equal weight. The direction of the calibration comparison therefore reverses with the aggregation rule, which means that a calibration claim is not identifiable from "ECE" alone; the binning and weighting must be named (Table 4; Supplementary Table S6).

### Contact recovery and external checks bound structural interpretation

Contact recovery places a hard bound on interpretation. Under the operational definition used here (true C-alpha distance below 8 Å; a pair called a contact when P(d < 8 Å) is at least 0.5; separation at least four residues), fullAA achieved recall 0.0938 and pooled precision 0.6486, versus recall 0.01295 and precision 0.5241 for the constant control. Averaged over the saved evaluation, this corresponds to about 31 versus 4 true contacts recovered per protein-seed. We do not convert the 0.0301-nat NLL difference into a contact count: such a conversion depends on the probability threshold and on the pair set, and was not estimated here. The recall values bound what any structural reading can claim.

The recent-PDB300 mean contrast is 0.0644 nats, with the current chain interval [0.0502, 0.0809]; fullAA had lower NLL for 248 chains and higher NLL for 52 (no ties). The three inferred pass means range from 0.0566 to 0.0759. The historical short-, medium- and long-band contrasts are +0.1268, +0.0651 and +0.0013; the long-band interval spans zero. This is similarity-screened exploratory evaluation, not a newly established independent confirmation. The same-source external274 estimate remains an archived comparison (Supplementary Table S2).

The recent-PDB contrast is 2.1 times the FHS contrast. The direction agrees, but the magnitude is not transportable across evaluation sources, and the saved records rule out two simple explanations. Chain length does not account for the gap: FHS chains have a median length of 155 residues (interquartile range 110-199; range 40-255), and the 300 recent-PDB chains have a median of 158.5 (range 46-256). Band composition does not account for it either: both aggregates average the three separation-band means, the pair shares across bands are nearly identical (about 9%, 13% and 78% for 4-11, 12-23 and at least 24 residues), and the recent-PDB contrast is larger within the short band (+0.1268 versus +0.0721) and the medium band (+0.0651 versus +0.0271), while the long band is near zero in both (+0.0013 versus −0.0089). What remains is a difference in the evaluation populations themselves. FHS is a clustered partition (223 clusters; mean 2.30 proteins per cluster), whereas recent-PDB stores no cluster identity and was similarity-screened against 67,579 guard sequences; fold composition, residual redundancy and task difficulty are not recorded at the saved-scalar level. We therefore treat the direction as transportable and the magnitude as dataset-specific. This is itself consistent with the paper's argument: the same contrast differs by a factor of two across evaluation choices, so neither value should be read as a universal effect size.

The older decoder's fullAA-minus-constant RMSD difference is +0.044 Å with archived protein interval [−0.057, +0.145]; positive is worse for fullAA. The twelve-protein artificial long-minus-short gain is −0.0050 Å, with its recorded interval [−0.0157, +0.0022] crossing zero and eight positive versus four negative protein directions. The endpoints, data roles and intervals are distinct; neither establishes equivalence, absence of an effect or a long-range advantage. Finite optimisation, weak edits, pair difficulty, physical-distance imbalance and individual-protein influence remain competing explanations (Supplementary Note A). These historical structural findings also retain the provenance limitations identified in the impact audit.

### Summary of sensitivities

The numeric sensitivities introduced above can now be read together. (1) The trainee's shuffled-input contrast and the frozen whole-shuffle response are different estimands, although both reflect arrangement sensitivity (0.0441 nats, cluster interval [0.0368, 0.0510]). (2) At a fixed epoch count, sample size and update count are entangled: the 128-versus-1,024 contrast rises from 0.0092 to 0.0344 nats, while intermediate data extensions are not nested. (3) Aggregation changes the reported contrast (about 0.0301 nats for band-equal protein macro, 0.0161 for pair-mean and 0.0141 for pooled pairs), and the contact-ECE comparison reverses direction between pooled and protein-macro weighting. (4) On a common physical-distance grid, the 90-, 36- and 18-bin e20 contrasts (0.0245, 0.0173, 0.0089) are not a raw-NLL cross-task leaderboard. Each number was produced under a different input condition, data size, weighting or target definition, so the values are not interchangeable and none should be transported outside its named estimand.

## Discussion

The available results support a bounded conclusion: amino-acid input is associated with a modest NLL benefit in the tested compact models, selected frozen predictors respond to sequence rearrangement, and the magnitude or interpretation of a comparison depends on training and evaluation choices. The current revision makes the saved-result pairing, seed variation and interval versions directly traceable. It does not add a new biological experiment or independent confirmation.

The controls preserve different information. Constant keeps position and length; composition keeps marginal composition; shuffled training changes the learning problem; and frozen perturbation changes inputs to a fixed predictor. Their differences cannot be treated as a causal decomposition of a single fullAA benefit. Distribution shift under shuffling remains a competitor to an order-specific biological explanation, and a parameter-matched skeleton does not equal matched active capacity or optimisation.

### Relation to previous work

The absolute accuracy of the compact models is far below that of pretrained systems. On the same evaluation, a frozen ESM-2 (a protein language model) representation with a separately trained head reached NLL 3.1916, compared with 3.5847 for the best from-scratch compact model (pair-track, 1,024 proteins, 20 epochs); the 0.39-nat difference is about 13 times the 0.0301-nat input contrast (Supplementary Table S14). This comparison supplies context for the restricted regime; it is not a controlled baseline, because the encoder, training data and training budget differ. Its value for the argument is the scale: the gain from pretraining is much larger than the gain from complete amino-acid input in a compact model, so absolute-accuracy and controlled-attribution questions should not be conflated. The earlier ESM-2 and RGN2/AminoBERT reports play the same role (Chowdhury et al., 2022; Lin et al., 2023).

Existing distogram and contact-prediction work trains on real sequences and reports absolute contact precision. trRosetta (Yang et al., 2020) and the fully convolutional contact predictor of Jones and Kandathil (2018) are the closest methodological relatives of the present target definition, but they optimise predictive accuracy rather than controlled attribution. Our 9.4% contact recall is not a comparable accuracy figure; it reflects a deliberately simplified, sequence-only setting with a fixed probability threshold. The meaningful comparison is internal: complete input raises pooled precision from 0.524 to 0.649 and recall about sevenfold relative to the constant control, while both remain far below practical contact-prediction standards. The simplified setting is therefore a scope restriction, not a claim of methodological equivalence.

Two further literatures supply the interpretive frame. Work on control tasks shows that probes and ablations constrain the space of attributions without uniquely identifying a mechanism (Hewitt & Liang, 2019), and work on shortcut learning shows that models can exploit distributional regularities that are not the intended signal (Geirhos et al., 2020). Both bear directly on the two negative results here: shuffled training and frozen perturbation demonstrate arrangement sensitivity without isolating residue-order information, and the composition control reproduces most of the input contrast without requiring order. The leakage taxonomy of Kapoor and Narayanan (2023) then locates the two holdout risks precisely. FHS was initially frozen but subsequently reused, which is test-set reuse rather than fresh confirmation; the recent-PDB set retains no cluster identities, which is a dependence and pseudoreplication risk rather than an independence guarantee. Naming these categories changes what the external contrast can be used for: it supports direction, not confirmation.

### A reporting checklist for input-control comparisons

Table 5 turns the observed sensitivities into a reporting checklist: state the input information retained and removed; show sample membership and matched updates; name the checkpoint-selection rule; publish target-bin edges and a common-grid score; name the aggregation, clustering, seed and multiplicity conventions; document holdout screening, access and reuse; and report calibration and structural boundaries. Three items carry most of the weight for the present comparisons: input controls, aggregation, and data roles. The checklist is a reporting aid derived from this setting, not a validated community standard; its usefulness lies in linking a claimed conclusion to the evidence required to support it.

### Limitations

The experiments use short single chains and small models, and FHS was repeatedly viewed. Sequence screening does not exclude remote or structural homology. The recent-PDB evaluation lacks saved cluster identities and does not establish a strict temporal holdout. Some ablations retain only seed-mean rows. Three saved seeds are insufficient to characterise all training-pipeline uncertainty, and the current pointwise intervals are conditional on those saved predictors. The multiplicity plan was not recovered, so the intervals are declared exploratory and no family-wise correction is claimed; they cannot support confirmatory inference.

Complete historical training/evaluation runtime identity is not recovered. The current analyses verify saved scalar records and their arithmetic; they do not independently verify raw probability or label alignment. The known index repair must be interpreted at its actual scope, and old structural endpoints remain limited by their own evidence chain. The old final-objective discrepancy distribution mixes reference changes with record differences and cannot establish convergence. A later confirmation attempt stayed unopened after its prerequisite checks failed and supplies no new effect estimates; Supplementary Notes B and C and Supplementary Figures S1-S4 preserve that record without treating it as a test of the biological hypothesis. Reproduction levels and the remaining missing inputs are itemised in Supplementary Table S15.

## Conclusions

On FHS-512, complete amino-acid input was associated with a 0.0301-nat lower NLL than a constant-token control (95% cluster interval [0.0165, 0.0442]), a difference that is stable in direction but not in magnitude across evaluation sources. The most transferable lesson is methodological: the same saved predictions yield opposite calibration conclusions under pooled and protein-macro weighting, so input controls, aggregation and data roles must be reported together. The next step is a minimum sufficient experiment rather than a larger benchmark: rerun the 128-versus-1,024 contrast with matched updates on a genuinely unseen PDB partition, and propagate difference-in-differences intervals for the composition and position controls.

## Acknowledgments

The author acknowledges the Protein Data Bank and the open-source software used in this study.

## References

AlQuraishi M. 2019. ProteinNet: a standardized data set for machine learning of protein structure. *BMC Bioinformatics* 20:311. doi:10.1186/s12859-019-2932-0.

Chowdhury R, Bouatta N, Biswas S, Floristean C, Kharkar A, Roy K, Rochereau C, Ahdritz G, Zhang J, Church GM, et al. 2022. Single-sequence protein structure prediction using a language model and deep learning. *Nature Biotechnology* 40:1617-1623. doi:10.1038/s41587-022-01432-w.

Efron B. 1979. Bootstrap methods: another look at the jackknife. *The Annals of Statistics* 7:1-26. doi:10.1214/aos/1176344552.

Geirhos R, Jacobsen JH, Michaelis C, Zemel R, Brendel W, Bethge M, Wichmann FA. 2020. Shortcut learning in deep neural networks. *Nature Machine Intelligence* 2:665-673. doi:10.1038/s42256-020-00257-z.

Gower JC. 1966. Some distance properties of latent root and vector methods used in multivariate analysis. *Biometrika* 53:325-338. doi:10.1093/biomet/53.3-4.325.

Guo C, Pleiss G, Sun Y, Weinberger KQ. 2017. On calibration of modern neural networks. In: *Proceedings of the 34th International Conference on Machine Learning*. Proceedings of Machine Learning Research 70:1321-1330. https://proceedings.mlr.press/v70/guo17a.html.

Harris CR, Millman KJ, van der Walt SJ, Gommers R, Virtanen P, Cournapeau D, Wieser E, Taylor J, Berg S, Smith NJ, et al. 2020. Array programming with NumPy. *Nature* 585:357-362. doi:10.1038/s41586-020-2649-2.

Hewitt J, Liang P. 2019. Designing and interpreting probes with control tasks. In: *Proceedings of EMNLP-IJCNLP 2019*. 2733-2743. doi:10.18653/v1/D19-1275.

Jones DT, Kandathil SM. 2018. High precision in protein contact prediction using fully convolutional neural networks and minimal sequence features. *Bioinformatics* 34:3308-3315. doi:10.1093/bioinformatics/bty341.

Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, Tunyasuvunakool K, Bates R, Žídek A, Potapenko A, et al. 2021. Highly accurate protein structure prediction with AlphaFold. *Nature* 596:583-589. doi:10.1038/s41586-021-03819-2.

Kapoor S, Narayanan A. 2023. Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4:100804. doi:10.1016/j.patter.2023.100804.

Lin Z, Akin H, Rao R, Hie B, Zhu Z, Lu W, Smetanin N, Verkuil R, Kabeli O, Shmueli Y, et al. 2023. Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science* 379:1123-1130. doi:10.1126/science.ade2574.

Liu DC, Nocedal J. 1989. On the limited memory BFGS method for large scale optimization. *Mathematical Programming* 45:503-528. doi:10.1007/BF01589116.

Paszke A, Gross S, Massa F, Lerer A, Bradbury J, Chanan G, Killeen T, Lin Z, Gimelshein N, Antiga L, et al. 2019. PyTorch: an imperative style, high-performance deep learning library. In: *Advances in Neural Information Processing Systems 32*. 8024-8035.

Steinegger M, Söding J. 2017. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology* 35:1026-1028. doi:10.1038/nbt.3988.

wwPDB Consortium. 2019. Protein Data Bank: the single global archive for 3D macromolecular structure data. *Nucleic Acids Research* 47:D520-D528. doi:10.1093/nar/gky949.

Yang J, Anishchenko I, Park H, Peng Z, Ovchinnikov S, Baker D. 2020. Improved protein structure prediction using predicted interresidue orientations. *Proceedings of the National Academy of Sciences* 117:1496-1503. doi:10.1073/pnas.1914677117.
