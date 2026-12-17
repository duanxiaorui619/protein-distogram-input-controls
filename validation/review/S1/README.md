# Supplementary Data S1 — Historical paired loss records

This package lets readers check the original Pair-track contrasts on FHS-512 using saved losses. The models were trained on 1,024 proteins with 90 distance bins. No structural coordinates, new predictions or network access are needed.

## Read-only check

From the directory containing this guide, run the following command in an unchanged copy with Python 3.10 or later. It uses only the standard library.

    python -I -B -X utf8 verify.py

The verifier checks the inventory, pairs records by the full sample identifier and seed, verifies cluster assignments, rebuilds means from recorded losses, and reads the stored draws to check percentile limits. It neither imports nor launches the archived programs. Expect the following results, allowing 10⁻¹² for numerical comparisons before display rounding.

| Contrast | Mean (nats) | Pointwise 95% interval (nats) | Negative / zero / positive proteins |
|---|---:|---|---|
| Epoch 20 | +0.03012382 | [+0.01648988, +0.04422380] | 146 / 0 / 366 |
| Epoch 40 | −0.00395923 | [−0.02977861, +0.01811556] | 183 / 0 / 329 |
| Epoch 40 minus epoch 20 | −0.03408306 | [−0.05599222, −0.01605061] | 248 / 0 / 264 |
| Shuffled training minus native training | +0.00776193 | [−0.00249991, +0.01584061] | 106 / 0 / 406 |

The final line starts with PASS S1. If a check fails, inspect the reported path or key and compare against an unchanged copy. Do not overwrite the supplied references.

## From stored scores to the paper

Begin in paired_reanalysis with FHS512_MANIFEST.csv. For example, join one sample_id to its three rows in PER_SEED_ENDPOINT_SCALARS.csv. At each epoch subtract the native loss from the constant loss. Subtract the epoch-20 contrast from the epoch-40 contrast for that same seed. Average the three changes within the protein and compare with ENDPOINT_PER_PROTEIN.csv. A decrease in advantage need not mean a reversal of the input ranking. SHUFFLED_PER_SEED_SCALARS.csv instead compares two training regimes evaluated on native sequences. This is distinct from P2.

Each cluster draw samples 223 clusters with replacement and retains repeated members. The sum of sampled effects is divided by the number of sampled proteins. The intervals use 10,000 draws and linear percentile interpolation. Standalone epoch 20 uses random seed 20261107. Paired change, epoch 40 and shuffled training use 20261111. The auxiliary epoch-20 interval in the paired JSON uses the latter stream, [0.01644053, 0.04431256]. Use the former in the standalone row. The original shuffled-training protein interval [−0.00144337, +0.01587017] ignores within-cluster dependence.

| Historical reference | Current location |
|---|---|
| S19 endpoint rows and Table 4 endpoint comparison | Table 2, Figures 2–3 and Table S3, historical subset only |
| S19 shuffled-training row and S9 input controls | Table S6 |
| S18 interval definitions, S9b interval versions | Table S12 |
| S5 training budgets and selection record | Table S1 |
| S3 target bins | Table S9 |
| S14 scaling, ESM-2 and decoder | Tables S1, S10 and S11, respectively |
| Artificial edits | Table S11 and Note A |

## How to read the files

Use FILES.csv for the purpose, key, row count and SHA-256 of each review file. Paths begin at this package root. A blank count means a non-CSV file. The inventory excludes its own digest. FIELDS.csv covers the CSV headers, including these two catalogues, and any JSON objects. Read text as UTF-8, accepting a leading byte order mark. Use a CSV reader with newline handling enabled and ignore empty physical lines. Keep identifiers as strings. Zero is a measured or recorded value. A missing field is never an instruction to impute zero.

The family codes preserve the historical naming. The word “primary” and the status labels in the archived records refer to that earlier report. The current primary comparison concerns the change on a separate 300-cluster holdout. That holdout is outside this package.

| Family | Difference in negative log-likelihood (nats) | Sampling unit |
|---|---|---|
| P1 | Constant minus native sequence at epoch 20 | 223 historical isolation groups containing 512 FHS proteins |
| P2 | Shuffled minus original input for the same frozen predictor | The same 223 historical isolation groups and 512 proteins |
| P3 | Constant minus native sequence on historical recent-PDB | 300 chains without known cluster labels |

FHS cluster identifiers refer to historical isolation groups. These combine sequence and record links, including chains from the same PDB entry. Resampling keeps all members of a group together. The separate independent holdout in S3 uses one representative per sequence cluster.

Positive values favour native or original input. Here fullAA means native sequence. The score averages pair losses within each nonempty sequence separation band (4–11, 12–23 and ≥24 residues) and weights the bands equally. Three recorded training seeds are averaged within each FHS protein. The three historical recent-PDB labels were inferred from saved pass order. Even where a field says “seed”, P3 contains no verification of independent training runs. Historical source names and digests can identify external records that are absent from the package.

## Evidence and limitations

Nested names use a dot for object membership and [] for each element of an array. A filename under input_sha256 is a single literal key including its extension. For example, results.delta_epoch40.per_seed_means.20261023 is the mean for the first fixed seed, while results.delta_epoch40.ci95[] gives the lower and upper bounds in order. Container entries identify the scope inherited by their children. Field examples show one value and may be shortened. Some interval registry entries omit inapplicable fields.

Decoder differences are native minus constant RMSD in Å. The artificial diagnostic uses long minus short gains in Å, unrelated to the endpoint change in nats. The archived count n_with_any_overlap is zero despite positive mean overlaps with the random arm. Its exact definition is unresolved. Avoid deriving an overlap frequency from it.

Three provenance documents use logical archive paths. One historical protocol excerpt is translated into English. Their embedded source digests describe original inputs. The paired scalar files and both archived analysis programs retain their original bytes. For historical context, requirements.txt pins NumPy 2.3.2, whereas the result records identify Python 3.12.14 and NumPy 2.3.5. The archived programs write outputs, by default beside their inputs. Keep them separate from the read-only check. Any optional replay requires prior source review and an explicit --out pointing to a fresh external directory. The verifier checks saved draws, not random draw generation, historical training, calibration, structural decoding or an independent test.
