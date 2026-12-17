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

DATA = ROOT / "figure_sources" / "source_data"

def main():
    inventory()
    distribution = index("Figure2_data.csv", "family", "sample_id")
    points = index("Figure3_seed_data.csv", "family", "seed")
    summaries = index("PRIMARY_RESULTS.csv", "family")
    check(len(distribution) == 1324 and len(points) == 9 and len(summaries) == 3, "Row counts")
    check({r["figure"] for r in distribution.values()} == {"Figure 1"}, "Historical figure tag")
    groups = []
    for family, expected, focused in [("P1_FHS_fullAA_constant", 512, 501),
                                      ("P2_FHS_whole_shuffle", 512, 506),
                                      ("P3_recentPDB300_fullAA_constant", 300, 287)]:
        g = {sid: float(row["mean_difference"]) for (f, sid), row in distribution.items() if f == family}
        groups.append(set(g))
        r = summaries[family,]
        check(len(g) == expected == int(r["n"]), family)
        check(sum(abs(v) <= .3 for v in g.values()) == focused, "Focused window")
        for col, count in [("n_positive", sum(x > 0 for x in g.values())), ("n_negative", sum(x < 0 for x in g.values())), ("n_zero", sum(x == 0 for x in g.values()))]:
            check(int(r[col]) == count, col)
        close(mean(g.values()), r["mean"])
        check(float(r["ci_low"]) <= float(r["mean"]) <= float(r["ci_high"]), "Interval order")
        vals = []
        for label in ("20261023", "20261024", "20261025"):
            point = points[family, label]
            check(point["seed_identity"].startswith("INFERRED" if expected == 300 else "RECORDED"), "Identity")
            vals.append(float(point["mean_difference"]))
        for stat, field in [(mean, "mean"), (min, "seed_min"), (max, "seed_max"), (statistics.stdev, "seed_sd")]:
            close(stat(vals), r[field], 1e-8)
        print(f"{family} n={expected} mean={mean(g.values()):+.8f} focused={focused}")
    check(groups[0] == groups[1], "FHS identifiers")
    audit = rows("FigureS4_data.csv")
    check(len(audit) == 2016 and len({r["sid"] for r in audit}) == 8, "Audit rows")
    check(Counter((r["method"], "1QGP" in r["sid"]) for r in audit) ==
          {("A", False): 1260, ("A", True): 180, ("B", False): 504, ("B", True): 72}, "Method groups")
    v = [float(r["abs_delta"]) for r in audit]
    check(all(math.isfinite(x) and x >= 0 for x in v), "Absolute gaps")
    check(v.count(0) == 151 and sum(x > 1e-9 for x in v) == 1547, "Gap counts")
    print("PASS S2 | 2016 components | 252 for 1QGP | 151 zeros | 1547 above 1e-9")

if __name__ == "__main__":
    main()
