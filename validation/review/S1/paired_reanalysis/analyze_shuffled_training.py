"""Replay a secondary paired cluster interval for shuffled-training minus fullAA NLL."""
import argparse
import hashlib
import json
from pathlib import Path
import platform

import numpy as np

from analyze_epoch_change import rows, write_csv, cluster_draws, SEEDS, N_BOOT, RNG_SEED


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    source, out = args.input_dir.resolve(), args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    names = ("SHUFFLED_PER_SEED_SCALARS.csv", "FHS512_MANIFEST.csv", "SHUFFLED_HISTORICAL_REFERENCE.json")
    hashes = {n: hashlib.sha256((source / n).read_bytes()).hexdigest() for n in names}
    manifest_rows = rows(source / "FHS512_MANIFEST.csv")
    manifest = {r["sample_id"]: r["cluster_id"] for r in manifest_rows}
    saved = rows(source / "SHUFFLED_PER_SEED_SCALARS.csv")
    mapping = {(r["sample_id"], int(r["seed"])): r for r in saved}
    assert len(manifest_rows) == len(manifest) == 512
    assert len(saved) == len(mapping) == 1536
    assert set(mapping) == {(sid, seed) for sid in manifest for seed in SEEDS}
    per_protein = []
    per_seed = {s: [] for s in SEEDS}
    for sid in sorted(manifest):
        values = []
        for seed in SEEDS:
            r = mapping[sid, seed]
            assert r["cluster_id"] == manifest[sid]
            effect = float(r["nll_shuffled_training"]) - float(r["nll_native_training"])
            assert np.isfinite(effect)
            values.append(effect)
            per_seed[seed].append(effect)
        per_protein.append({"sample_id": sid, "cluster_id": manifest[sid], "mean_difference": float(np.mean(values))})
    ids = sorted(manifest)
    values = np.array([r["mean_difference"] for r in per_protein])
    clusters = sorted(set(manifest.values()))
    assert len(clusters) == 223
    counts = np.array([sum(manifest[s] == c for s in ids) for c in clusters])
    sums = np.array([[values[[manifest[s] == c for s in ids]].sum()] for c in clusters])
    estimates, denominators = cluster_draws(sums, counts, RNG_SEED)
    estimates = estimates[:, 0]
    interval = np.quantile(estimates, [0.025, 0.975], method="linear")
    historical = json.loads((source / "SHUFFLED_HISTORICAL_REFERENCE.json").read_bytes())
    assert abs(values.mean() - historical["mean"]) <= 1e-12
    result = {"analysis": "Secondary post-hoc shuffled-training input contrast",
              "effect_definition": "NLL(shuffled-training pair-track) - NLL(native-training fullAA pair-track), both scored on native FHS sequences",
              "configuration": "Train1024, fixed epoch20,90-bin band-equal protein macro",
              "n_proteins": 512, "n_clusters": 223, "fixed_training_seeds": list(SEEDS),
              "mean": float(values.mean()), "ci95": interval.tolist(),
              "positive_proteins": int((values > 0).sum()), "negative_proteins": int((values < 0).sum()),
              "ties": int((values == 0).sum()), "per_seed_means": {str(s): float(np.mean(v)) for s, v in per_seed.items()},
              "bootstrap": {"unit": "cluster", "replicates": N_BOOT, "generator": "PCG64", "seed": RNG_SEED,
                            "quantile_method": "linear", "seed_averaging": "Three fixed seed effects averaged within each protein before resampling",
                            "estimator": "Sampled cluster effect sums divided by sampled cluster protein counts",
                            "scope": "Conditional on saved predictors, pointwise and exploratory"},
              "historical_paired_protein_reference": historical,
              "input_sha256": hashes, "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "environment": {"python": platform.python_version(), "numpy": np.__version__}}
    write_csv(out / "SHUFFLED_PER_PROTEIN.csv", per_protein)
    write_csv(out / "SHUFFLED_PAIRED_CLUSTER_BOOTSTRAP.csv", [{"replicate": i + 1,
        "sampled_protein_count": int(denominators[i]), "estimate": estimates[i]} for i in range(N_BOOT)])
    assert hashes == {n: hashlib.sha256((source / n).read_bytes()).hexdigest() for n in names}
    (out / "SHUFFLED_PAIRED_CLUSTER_RESULTS.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
