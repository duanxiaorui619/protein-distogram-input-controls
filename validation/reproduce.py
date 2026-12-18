"""Run the current study's offline checks and connect S3 estimates to S4 and S5."""
import argparse
import csv
import math
import os
from pathlib import Path
from statistics import mean
import subprocess
import sys

HERE = Path(__file__).resolve().parent
S3 = HERE / "review" / "S3"
S4 = HERE / "review" / "S4"
INPUTS = HERE / "S5" / "data"
SEEDS = ("20261023", "20261024", "20261025")


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def table(name):
    return rows(S4 / "tables" / ("Table" + name + ".csv"))


def require(condition, detail):
    if not condition:
        raise ValueError("Cross-check failed: " + str(detail))


def close(a, b, where, tol=2e-11):
    if not math.isclose(float(a), float(b), abs_tol=tol, rel_tol=0):
        raise ValueError(f"{where}: {a} vs {b}")


def displayed(text, value, where):
    # Respect the precision of each printed cell, including four-decimal losses.
    digits = len(text.partition(".")[2])
    close(text.replace("−", "-"), value, where, 0.5 * 10 ** (-digits) + 1e-12)


def link_inputs():
    import numpy as np

    chains = rows(INPUTS / "chains.csv")
    coords = np.load(INPUTS / "ca.npy", allow_pickle=False)
    members = {r["entry_id"]: r for r in rows(S3 / "membership.csv")}
    samples = {r["sample_id"]: r for r in rows(S3 / "samples.csv")}
    require((len(members), len(samples)) == (1602, 812), "sample keys")
    pairs = {"FHS": 0, "Holdout": 0}
    cursor = {"train": 0, "dev": 0}
    for c in chains:
        sid, split = c["sample_id"], c["split"]
        if split in cursor:
            cursor[split] += 1
            m = members.pop(sid)
            segment = "dev" if split == "dev" else ("core" if cursor[split] <= 1024 else "added")
            require(m["segment"] == segment and int(m["position"]) == cursor[split], sid)
        else:
            m = samples.pop(sid)
            require(m["dataset"] == split, sid)
            start, n = int(c["offset"]), int(c["length"])
            keep = np.isfinite(coords[start:start+n]).all(axis=1)
            # Preserve gaps by using offsets in the original sequence.
            idx = np.flatnonzero(keep)
            sep = idx[None, :] - idx[:, None]
            counts = [int(((sep >= lo) & (sep < hi)).sum()) for lo, hi in
                      ((4, 12), (12, 24), (24, n+1))]
            require(counts == [int(m[k + "_n"]) for k in ("short", "middle", "long")], sid)
            pairs[split] += sum(counts)
        for field in ("pdb", "chain", "length", "resolved", "sequence_sha256"):
            require(c[field] == m[field], (sid, field))
    require(not members and not samples, "unmatched S3 keys")
    for field in ("pdb", "sequence_sha256"):
        fresh = [c[field] for c in chains if c["split"] == "Holdout"]
        others = {c[field] for c in chains if c["split"] != "Holdout"}
        require(len(set(fresh)) == 300 and not set(fresh).intersection(others), field)
    print("Linked S3 to S5. Eligible residue pairs:", pairs)


def link_results():
    losses = {}
    groups = {}
    for r in rows(S3 / "scores.csv"):
        key = r["dataset"], r["model"], r["train_n"]
        sid = r["sample_id"]
        groups.setdefault(key, set()).add(sid)
        losses[key, sid, r["seed"], r["epoch"], r["input"]] = float(r["nll"])
    intervals = {(r["dataset"], r["model"], r["train_n"], r["contrast"]):
                 [float(r[k]) for k in ("estimate", "low95", "high95")]
                 for r in rows(S3 / "intervals.csv")}
    points = {(r["set"], r["sample_id"]): r["D_nats"]
              for r in rows(S4 / "figures" / "Figure3_AB.csv")}
    seed_points = {(r["set"], r["seed"]): r["D_nats"]
                   for r in rows(S4 / "figures" / "Figure3_C.csv")}
    fig2 = {(r["set"], r["endpoint"]): r for r in rows(S4 / "figures" / "Figure2.csv")}
    table2 = {(r["Test set"], r["Epoch"]): r for r in table("2")}
    for key, panel, absolute, ci_panel in [
        (("FHS", "Pair-track", "1024"), "S3A", None, None),
        (("Holdout", "Pair-track", "1024"), "S3B", None, None),
        (("Holdout", "Pair-track", "1536"), "S4B", "S4A", "S4C"),
        (("FHS", "Base", "1024"), "S5B", "S5A", "S5C"),
    ]:
        name = "FHS-512" if key[0] == "FHS" else "Holdout"
        ids = sorted(groups[key])
        absolute_rows = {r["Seed"]: r for r in table(absolute)} if absolute else {}
        for row in table(panel):
            seed = row["Seed"]
            seeds = SEEDS if seed == "Mean" else (seed,)
            vals = {}
            for epoch in ("20", "40"):
                for mode in ("native", "constant"):
                    vals[epoch, mode] = [
                        mean(losses[key, sid, j, epoch, mode] for j in seeds) for sid in ids]
                    if absolute:
                        displayed(absolute_rows[seed][mode.title() + " " + epoch],
                                  mean(vals[epoch, mode]), absolute)
            e20, e40 = [[c - n for c, n in zip(vals[e, "constant"], vals[e, "native"])]
                        for e in ("20", "40")]
            diff = [b - a for a, b in zip(e20, e40)]
            for field, series in zip(("Δ20", "Δ40", "D"), (e20, e40, diff)):
                displayed(row[field], mean(series), (panel, seed, field))
            counts = (sum(x < 0 for x in diff), diff.count(0), sum(x > 0 for x in diff))
            require(" / ".join(map(str, counts)) == row["D < 0 / = 0 / > 0"], (panel, seed))
            if ci_panel:
                continue
            if seed != "Mean":
                close(seed_points.pop((name, seed)), mean(diff), "Figure 3C")
                continue
            for sid, d in zip(ids, diff):
                close(points.pop((name, sid)), d, ("Figure 3", sid))
            for epoch, contrast in (("20", "E20"), ("40", "E40"), ("change", "D")):
                target = intervals[key + (contrast,)]
                fig = fig2.pop((name, epoch))
                for col, v in zip(("estimate", "low95", "high95"), target):
                    close(fig[col], v, ("Figure 2", name, epoch, col))
                t = table2.pop((name, "40 − 20" if epoch == "change" else epoch))
                if epoch != "change":
                    for mode in ("native", "constant"):
                        displayed(t[mode.title() + " NLL"], mean(vals[epoch, mode]), "Table 2")
                displayed(t["Contrast"], target[0], "Table 2 contrast")
                for cell, v in zip(t["95% interval"].strip("[]").split(", "), target[1:], strict=True):
                    displayed(cell, v, "Table 2 interval")
        if ci_panel:
            names = ["E20", "E40", "D"] + (["D_gap"] if ci_panel == "S4C" else [])
            for row, contrast in zip(table(ci_panel), names, strict=True):
                for cell, v in zip(("Mean", "Lower", "Upper"), intervals[key + (contrast,)]):
                    displayed(row[cell], v, (ci_panel, contrast))
    require(not any((points, seed_points, fig2, table2)), "orphan plot or table rows")
    cal = {(x["train_n"], x["aggregation"], x["seed"]): x for x in rows(S3 / "calibration.csv")}
    holdout = [r for r in table("3") if r["Test set"] == "Holdout"]
    require(len(holdout) == 4, "Table 3 holdout rows")
    for row in holdout:
        size = row["Training n"].replace(",", "")
        rule = {"Pooled": "pooled", "Per protein": "protein"}[row["Aggregation"]]
        ref = cal[size, rule, "mean"]
        for col in ("Native", "Constant", "Difference"):
            displayed(row[col], float(ref[col.lower()]), ("Table 3", size, rule))
        require(row["Lower error"] == min(("Native", "Constant"), key=lambda c: float(ref[c.lower()])),
                "Table 3 ranking")
    for size in ("1024", "1536"):
        reversals = sum(float(cal[size, "pooled", seed]["difference"]) < 0 <
                        float(cal[size, "protein", seed]["difference"]) for seed in SEEDS)
        print(f"Holdout, {size} training chains: ranking reversal in {reversals}/3 seeds")
        require(reversals == 2, "seed-specific calibration rankings")
    print("Linked S3 to Figures 2-3, Table 2, the holdout rows of Table 3 and Tables S3-S5.")


def run(script, *args):
    subprocess.run([sys.executable, "-B", "-X", "utf8", str(script), *args],
                   cwd=script.parent, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", action="store_true", help="Also render 10 PDF and 10 SVG figures")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        parser.error("Use Python without optimisation. Clear PYTHONOPTIMIZE.")
    print("Python", sys.version.split()[0], "in", HERE, flush=True)
    run(HERE / "review" / "check_all.py")
    run(HERE / "S5" / "verify.py")
    link_inputs()
    link_results()
    if args.figures:
        for script in ("plot_main.py", "plot_supplement.py"):
            run(S4 / script)
        print("Figure output:", S4 / "rendered")
    print("PASS: current study, saved-score analysis and cross-checks. No model inference or training.")


if __name__ == "__main__":
    main()
