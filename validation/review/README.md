# Reviewer guide | Protein distogram evaluation

How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation

## Start with one question

**Does the mean benefit of native sequence fall between epochs 20 and 40?** Start in S3. Use the saved per-chain results for the original training size (1,024 proteins) on the independent 300-chain holdout. Pair both inputs at each endpoint and both endpoints within each chain. Compare with Table 2 and Figure 2. The mean decreases even though the number of increases and decreases is equal.

Open START_HERE.html in a browser after extracting the complete archive. It is an offline searchable file and field index. The same definitions are available in the CSV dictionaries if active content is disabled. Each folder also works on its own.

| Question | Start with | Scope |
|---|---|---|
| Can I check the historical paired analysis? | [S1](S1/README.md) | Historical FHS losses, saved draws and archived diagnostic summaries. |
| Can I trace the earlier drawings? | [S2](S2/README.md) | Legacy plot inputs and original numbering. Earlier Figures 2 and 3 now support Figures S2 and S3. Earlier Figure S4 now supports Figure S7. |
| Can I recalculate the central result and contact errors? | [S3](S3/README.md) | From band losses and bin totals to paired changes, intervals and holdout calibration. |
| Can I inspect a table or regenerate the plots? | [S4](S4/README.md) | Main and supplementary table panels, revised plot inputs, scripts and [table notes](S4/TABLE_NOTES.md). |

## Run the checks

From an unchanged extracted bundle, with Python 3.10 or later and NumPy 1.22 or later installed, run

    python -B -X utf8 check_all.py

The command verifies SHA256SUMS.txt and runs only the four purpose-built checks. It does not import archived research programs. Each module prints its result. Expect four PASS lines and a final confirmation. The checks use no internet access. To work with a single package, follow its README. The revised drawing programs also require ReportLab and suitable fonts. Run them after verifying the source files. Dependencies are listed in the package guides. The legacy dependency pins describe the historical environment only.

## Which records belong together?

The two evaluation sets use different resampling groups. FHS-512 has 512 chains from 505 PDB entries in 223 historical isolation groups. These groups reflect sequence and record links, including chains from the same entry. On the holdout, each of the 300 chains represents a separate sequence cluster. The models trained on 1,024 proteins used the same fitted weights on both sets. The 20- and 40-epoch endpoints came from separate training runs.

In S3, 812 evaluation chains contribute 19,488 scores. The 3,600 holdout scores at epoch 20 each have ten rows in contact_bins.csv, including bins with no pairs. This gives 36,000 bin records. Join samples.csv to scores.csv on sample_id, then join scores.csv to contact_bins.csv on score_id. To retain scores without calibration records, use a left join or inspect the score table separately.

## Interpret the output

- Tables 2 and S3. The original-scale holdout change is −0.03789 nats, with a paired 95% interval of [−0.05884, −0.02061]. The epoch-40 contrast remains positive. FHS-512 is exploratory and reuses these fitted predictors.
- Tables 3 and S9. At epoch 20, the three-seed mean contact error favours constant input when all pairs are pooled, and native input when each protein gets an equal vote after computing its error. The archived FHS calibration is a reported summary. Holdout bin counts permit an independent recalculation.
- Figures 2 and 3. Negative D means the advantage decreased. It does not tell which model had lower loss at epoch 40. A positive calibration difference means lower error with native input.
- The earlier 300 recent-PDB chains and the new independent holdout are separate. The latter has 16 later releases and 284 earlier releases. The same chains contribute multiple scores, with shared predictors across evaluation sets. Do not count the number of records as the number of independent subjects.

## File conventions and limits

Each FILES.csv covers the files in its own folder. FIELDS.csv links each column or nested JSON path to an explanation, unit, type, example and missingness rule. Older filenames and identifiers have been retained when useful for reconciliation. The reviewer copies remove machine-specific paths and clarify numbering. The scientific CSVs in S1 and S2 are unchanged. Some archived hashes refer to earlier external inputs. SHA256SUMS.txt identifies the copies supplied here. Under each folder, paths in the inventories are relative to that folder.

Scores, archived comparison summaries, and diagram labels have different evidentiary roles. This archive supports verification from recorded values and regeneration of the revised graphics. It does not recreate model training, download PDB structures, score new proteins, regenerate every historical interval, reconstruct unavailable logs or repeat the initial database screening. The package does not include model checkpoints, individual pair losses or probabilities, or the complete eligible-pair logits retained internally for two chains. The earlier reconstruction confirmation did not proceed. Figures S4–S6 include transcriptions of labelled values from the archived supplement, as noted in S4. The four folders refer to supplementary datasets. They do not use the same numbering as supplementary figures or tables.
