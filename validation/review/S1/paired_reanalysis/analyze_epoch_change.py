"""Replay a post-hoc paired cluster analysis from saved endpoint scalar tables."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform

import numpy as np

SEEDS = (20261023, 20261024, 20261025)
N_BOOT = 10000
RNG_SEED = 20261111
NAMES = ("delta_epoch20", "delta_epoch40", "delta40_minus_delta20")


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def cluster_draws(sums, counts, seed):
    generator = np.random.Generator(np.random.PCG64(seed))
    draws = generator.choice(len(counts), size=(N_BOOT, len(counts)), replace=True)
    denominators = counts[draws].sum(axis=1)
    estimates = sums[draws].sum(axis=1) / denominators[:, None]
    return estimates, denominators


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    source = args.input_dir.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    filenames = ("PER_SEED_ENDPOINT_SCALARS.csv", "FHS512_MANIFEST.csv", "P1_E20_REFERENCE_PER_PROTEIN.csv",
                 "P1_E20_REFERENCE_BOOTSTRAP.csv", "PRIMARY_RESULTS_REFERENCE.csv")
    input_hashes = {name: hashlib.sha256((source / name).read_bytes()).hexdigest() for name in filenames}
    manifest = {r["sample_id"]: r["cluster_id"] for r in rows(source / "FHS512_MANIFEST.csv")}
    reference = {r["sample_id"]: r for r in rows(source / "P1_E20_REFERENCE_PER_PROTEIN.csv")}
    saved = rows(source / "PER_SEED_ENDPOINT_SCALARS.csv")
    scalars = {(r["sample_id"], int(r["seed"])): r for r in saved}
    ids = sorted(manifest)
    assert len(manifest) == len(reference) == 512 and set(manifest) == set(reference)
    assert len(saved) == len(scalars) == 1536
    assert set(scalars) == {(sid, seed) for sid in ids for seed in SEEDS}
    per_protein = []
    per_seed = {s: [] for s in SEEDS}
    for sid in ids:
        effects = []
        for seed in SEEDS:
            r = scalars[sid, seed]
            assert r["cluster_id"] == manifest[sid] == reference[sid]["cluster_id"]
            e20 = float(r["nll_constant_e20"]) - float(r["nll_fullAA_e20"])
            e40 = float(r["nll_constant_e40"]) - float(r["nll_fullAA_e40"])
            value = np.array([e20, e40, e40 - e20])
            assert np.isfinite(value).all()
            assert abs(e20 - float(reference[sid][str(seed)])) <= 1e-12
            effects.append(value)
            per_seed[seed].append(value)
        averaged = np.mean(effects, axis=0)
        assert abs(averaged[0] - float(reference[sid]["mean_difference"])) <= 1e-12
        per_protein.append({"sample_id": sid, "cluster_id": manifest[sid], **dict(zip(NAMES, averaged))})
    values = np.array([[r[name] for name in NAMES] for r in per_protein])
    clusters = sorted(set(manifest.values()))
    assert len(clusters) == 223
    counts = np.array([sum(manifest[sid] == c for sid in ids) for c in clusters])
    sums = np.array([values[[manifest[sid] == c for sid in ids]].sum(axis=0) for c in clusters])
    estimates, denominators = cluster_draws(sums, counts, RNG_SEED)
    assert np.max(np.abs(estimates[:, 2] - (estimates[:, 1] - estimates[:, 0]))) <= 1e-12
    verification, _ = cluster_draws(sums, counts, 20261107)
    archived_boot = np.array([float(r["estimate"]) for r in rows(source / "P1_E20_REFERENCE_BOOTSTRAP.csv")])
    assert archived_boot.shape == (N_BOOT,)
    primary_error = float(np.max(np.abs(verification[:, 0] - archived_boot)))
    assert primary_error <= 1e-12
    primary = next(r for r in rows(source / "PRIMARY_RESULTS_REFERENCE.csv") if r["family"] == "P1_FHS_fullAA_constant")
    assert abs(values[:, 0].mean() - float(primary["mean"])) <= 1e-12
    primary_q = np.quantile(verification[:, 0], [0.025, 0.975], method="linear")
    assert np.max(np.abs(primary_q - [float(primary["ci_low"]), float(primary["ci_high"])])) <= 1e-12
    results = {}
    for j, name in enumerate(NAMES):
        quantiles = np.quantile(estimates[:, j], [0.025, 0.975], method="linear")
        results[name] = {
            "mean": float(values[:, j].mean()), "ci95": quantiles.tolist(),
            "positive_proteins": int((values[:, j] > 0).sum()),
            "negative_proteins": int((values[:, j] < 0).sum()), "ties": int((values[:, j] == 0).sum()),
            "per_seed_means": {str(s): float(np.mean(per_seed[s], axis=0)[j]) for s in SEEDS},
        }
    seed_rows = [{"seed": seed, **dict(zip(NAMES, np.mean(per_seed[seed], axis=0)))} for seed in SEEDS]
    write_csv(out / "ENDPOINT_PER_PROTEIN.csv", per_protein)
    write_csv(out / "ENDPOINT_SEED_SUMMARIES.csv", seed_rows)
    write_csv(out / "ENDPOINT_PAIRED_CLUSTER_BOOTSTRAP.csv", [
        {"replicate": i + 1, "sampled_protein_count": int(denominators[i]), **dict(zip(NAMES, estimates[i]))}
        for i in range(N_BOOT)
    ])
    report = {
        "analysis": "Post-hoc secondary fixed-endpoint paired cluster reanalysis",
        "model": "pair-track Train1024 90-bin fixed epoch 20 and epoch 40",
        "effect_definition": "delta_epoch = NLL(constant) - NLL(fullAA); change = delta_epoch40 - delta_epoch20",
        "n_proteins": 512, "n_clusters": 223, "fixed_training_seeds": list(SEEDS),
        "seed_averaging": "Within protein before cluster resampling, equal weight for three saved seed effects",
        "bootstrap": {"replicates": N_BOOT, "generator": "PCG64", "seed": RNG_SEED, "unit": "cluster",
                      "cluster_order": "sorted cluster_id", "quantile_method": "linear", "percentiles": [2.5, 97.5],
                      "estimator": "Sum of sampled cluster effect sums divided by sampled cluster protein counts",
                      "same_cluster_draws_for_both_endpoints_and_change": True,
                      "scope": "Conditional on saved predictors; seeds are averaged and held fixed; pointwise exploratory intervals"},
        "results": results,
        "p1_primary_verification": {"published_reference_retained": True, "seed": 20261107,
                                    "all_10000_estimates_max_abs_difference": primary_error,
                                    "reference_mean": float(primary["mean"]),
                                    "reference_ci95": [float(primary["ci_low"]), float(primary["ci_high"])]},
        "input_sha256": input_hashes,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "environment": {"python": platform.python_version(), "numpy": np.__version__},
    }
    assert input_hashes == {name: hashlib.sha256((source / name).read_bytes()).hexdigest() for name in filenames}
    (out / "ENDPOINT_PAIRED_CLUSTER_RESULTS.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
