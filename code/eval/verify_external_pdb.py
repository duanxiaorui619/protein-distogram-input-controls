"""Verify the frozen external PDB set: file hashes, coordinate integrity, independence invariants.

Run from the external_pdb directory:  python verify_external_pdb.py
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
STD = set("ACDEFGHIKLMNPQRSTVWY")
fails = []


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


top = json.load(open(ROOT / "EXTERNAL_PDB_MANIFEST.json", encoding="utf-8"))
for name, meta in top["files"].items():
    p = ROOT / name
    if not p.exists():
        fails.append(f"missing file {name}")
        continue
    h = sha256_file(p)
    if h != meta["sha256"]:
        fails.append(f"hash mismatch {name}: {h} != {meta['sha256']}")
    if p.stat().st_size != meta["bytes"]:
        fails.append(f"size mismatch {name}")
print(f"[1] hashes checked: {len(top['files'])} files, fails={len(fails)}")

rows = list(csv.DictReader(open(ROOT / "external_pdb_manifest.csv", encoding="utf-8")))
z = np.load(ROOT / "external_pdb_coords.npz", allow_pickle=False)
print(f"[2] manifest rows={len(rows)} npz arrays={len(z.files)}")

if len(rows) != 300:
    fails.append(f"expected 300 rows, got {len(rows)}")
if len({r["sample_id"] for r in rows}) != len(rows):
    fails.append("duplicate sample_id")
if len({r["sequence"] for r in rows}) != len(rows):
    fails.append("duplicate sequence")
if len({r["pdb_id"] for r in rows}) != len(rows):
    fails.append("duplicate pdb_id")

for r in rows:
    L = int(r["length"])
    c = z[r["sample_id"] + "__coords"]
    m = z[r["sample_id"] + "__mask"]
    if c.shape != (L, 3) or m.shape != (L,):
        fails.append(f"shape mismatch {r['sample_id']}")
    if int(m.sum()) != int(r["n_CA"]):
        fails.append(f"n_CA mismatch {r['sample_id']}")
    if not np.isfinite(c).all():
        fails.append(f"non-finite coord {r['sample_id']}")
    if set(r["sequence"]) - STD:
        fails.append(f"non-standard residue {r['sample_id']}")
    if not (40 <= L <= 256) or int(r["n_CA"]) < 40 or float(r["missing_ratio"]) > 0.10:
        fails.append(f"filter violation {r['sample_id']}")
print(f"[3] per-sample checks done, fails={len(fails)}")

wa = ROOT / "work" / "stageA_pdb_ids.txt"
if wa.exists():
    stage_a_ids = set(wa.read_text(encoding="utf-8").split())
    overlap = {r["pdb_id"] for r in rows} & stage_a_ids
    if overlap:
        fails.append(f"Stage-A entry overlap: {sorted(overlap)[:5]}")
    print(f"[4] Stage-A entry-ID overlap: {len(overlap)}")

wa = ROOT / "work" / "stageA_chains.csv"
if wa.exists():
    hashes = {r["sequence_sha256"] for r in csv.DictReader(open(wa, encoding="utf-8"))}
    exact = {r["sequence_sha256"] for r in rows} & hashes
    if exact:
        fails.append(f"exact Stage-A sequence overlap: {len(exact)}")
    print(f"[5] exact Stage-A sequence overlap: {len(exact)}")

strict = ROOT / "work" / "final_vs_stageA_strict.m8"
if strict.exists():
    n = sum(1 for line in open(strict, encoding="utf-8") if line.strip())
    if n:
        fails.append(f"strict MMseqs2 hits: {n}")
    print(f"[6] strict 30%/80% MMseqs2 hits: {n}")

print()
if fails:
    print("VERIFY_FAIL")
    for f in fails[:20]:
        print("  -", f)
    sys.exit(1)
print("VERIFY_PASS")
