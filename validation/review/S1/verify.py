"""Read-only checks on the bundled historical records. No model code is imported."""
import csv
import hashlib
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
mean = statistics.mean

def check(test, message):
    if not test:
        raise ValueError(message)

def close(x, y, tol=1e-12):
    check(math.isclose(float(x), float(y), rel_tol=0, abs_tol=tol), (x, y))

def rows(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def index(name, *keys):
    records = rows(name)
    out = {tuple(row[k] for k in keys): row for row in records}
    check(len(records) == len(out), "Duplicate key in " + name)
    return out

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def inventory():
    with (ROOT / "FILES.csv").open(encoding="utf-8-sig", newline="") as stream:
        records = list(csv.DictReader(stream))
    paths = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*") if p.is_file()
             and not any(x.startswith(".") or x == "__pycache__" for x in p.relative_to(ROOT).parts)}
    check(len(records) == len(paths) and {r["path"] for r in records} == paths, "Inventory mismatch")
    for row in records:
        f = row["path"]
        if f != "FILES.csv":
            check(digest(ROOT / f) == row["sha256"], "Digest mismatch in " + f)

DATA = ROOT / "paired_reanalysis"
SEEDS = ("20261023", "20261024", "20261025")
COLS = ("delta_epoch20", "delta_epoch40", "delta40_minus_delta20")

def document(name):
    return json.loads((DATA / name).read_text(encoding="utf-8-sig"))

def interval(values):
    ordered = sorted(values)
    check(len(ordered) == 10000, "Draw count")
    def q(p):
        pos = (len(ordered) - 1) * p
        i = int(pos)
        return ordered[i] + (pos - i) * (ordered[i + 1] - ordered[i])
    return q(.025), q(.975)

def main():
    inventory()
    manifest = index("FHS512_MANIFEST.csv", "sample_id")
    check(len(manifest) == 512 and len({r["cluster_id"] for r in manifest.values()}) == 223, "FHS membership")
    raw = index("PER_SEED_ENDPOINT_SCALARS.csv", "sample_id", "seed")
    shuffled = index("SHUFFLED_PER_SEED_SCALARS.csv", "sample_id", "seed")
    check(raw.keys() == shuffled.keys() == {(sid, s) for sid, in manifest for s in SEEDS}, "Pairing")
    ep = index("ENDPOINT_PER_PROTEIN.csv", "sample_id")
    ref = index("P1_E20_REFERENCE_PER_PROTEIN.csv", "sample_id")
    sh = index("SHUFFLED_PER_PROTEIN.csv", "sample_id")
    check(ep.keys() == ref.keys() == sh.keys() == manifest.keys(), "Sample keys")
    sums = defaultdict(list)
    effects = []
    for (sid,), item in manifest.items():
        protein = []
        for seed in SEEDS:
            r, h = raw[sid, seed], shuffled[sid, seed]
            for record in (r, h, ep[sid,], ref[sid,], sh[sid,]):
                check(record["cluster_id"] == item["cluster_id"], sid)
            a, b = [float(r["nll_constant_e" + e]) - float(r["nll_fullAA_e" + e]) for e in ("20", "40")]
            close(r["nll_fullAA_e20"], h["nll_native_training"])
            c = float(h["nll_shuffled_training"]) - float(h["nll_native_training"])
            close(a, ref[sid,][seed])
            vector = (a, b, b - a, c)
            for actual, stored in zip(vector, (r["delta_e20"], r["delta_e40"], r[COLS[2]], h["shuffled_minus_fullAA"])):
                close(actual, stored)
            protein.append(vector)
            sums[seed].append(vector)
        means = [mean(v) for v in zip(*protein)]
        effects.append(means)
        close(means[0], ref[sid,]["mean_difference"])
        close(means[3], sh[sid,]["mean_difference"])
        for k, val in zip(COLS, means):
            close(val, ep[sid,][k])
    end = document("ENDPOINT_PAIRED_CLUSTER_RESULTS.json")
    shuffle = document("SHUFFLED_PAIRED_CLUSTER_RESULTS.json")
    for obj, script in [(end, "analyze_epoch_change.py"), (shuffle, "analyze_shuffled_training.py")]:
        check(digest(DATA / script) == obj["script_sha256"], script)
        for filename, sha in obj["input_sha256"].items():
            check(Path(filename).name == filename and digest(DATA / filename) == sha, filename)
    seed_table = index("ENDPOINT_SEED_SUMMARIES.csv", "seed")
    for seed, vectors in sums.items():
        seed_means = list(map(mean, zip(*vectors)))
        for k, value in zip(COLS, seed_means):
            close(value, seed_table[seed,][k])
            close(value, end["results"][k]["per_seed_means"][seed])
        close(seed_means[3], shuffle["per_seed_means"][seed])
    draws = rows("ENDPOINT_PAIRED_CLUSTER_BOOTSTRAP.csv")
    other = rows("SHUFFLED_PAIRED_CLUSTER_BOOTSTRAP.csv")
    primary = rows("P1_E20_REFERENCE_BOOTSTRAP.csv")
    check(len(draws) == len(other) == len(primary) == 10000, "Replicate count")
    for i, (a, b, c) in enumerate(zip(draws, other, primary), 1):
        check(a["replicate"] == b["replicate"] == c["replicate"] == str(i), "Replicate order")
        check(a["sampled_protein_count"] == b["sampled_protein_count"], "Sample sizes")
        close(float(a[COLS[1]]) - float(a[COLS[0]]), a[COLS[2]])
    ids = ["constant_minus_fullAA_epoch20", "constant_minus_fullAA_epoch40", COLS[2], "shuffled_training_minus_fullAA_epoch20"]
    table = index("S19_NUMERIC_ROWS.csv", "contrast")
    for i, values in enumerate(zip(*effects)):
        obj = end["results"][COLS[i]] if i < 3 else shuffle
        avg = mean(values)
        close(avg, obj["mean"])
        signs = [sum(x < 0 for x in values), sum(x == 0 for x in values), sum(x > 0 for x in values)]
        check(signs == [obj[k] for k in ("negative_proteins", "ties", "positive_proteins")], "Signs")
        bounds = interval([float(r[COLS[i]]) for r in draws] if i < 3 else [float(r["estimate"]) for r in other])
        for x, y in zip(bounds, obj["ci95"]):
            close(x, y)
        if i == 0:
            bounds = interval([float(r["estimate"]) for r in primary])
            p1 = index("PRIMARY_RESULTS_REFERENCE.csv", "family")["P1_FHS_fullAA_constant",]
            close(avg, p1["mean"])
            close(bounds[0], p1["ci_low"])
            close(bounds[1], p1["ci_high"])
        summary = table[ids[i],]
        check(summary["rng_seed"] == ("20261107" if i == 0 else "20261111"), "Interval version")
        close(avg, summary["mean"])
        close(bounds[0], summary["ci_low"])
        close(bounds[1], summary["ci_high"])
        print(f"{ids[i]} {avg:+.8f} [{bounds[0]:+.8f}, {bounds[1]:+.8f}] signs (-/0/+) {signs}")
    print("PASS S1 | 512 proteins | 223 clusters | 3 fixed seeds | saved draws only")

if __name__ == "__main__":
    main()
