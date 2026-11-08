"""stats_lib.py -- statistical utilities for the Phase-2 quality-gate analysis (F1/F2).

Implements, from scratch (statsmodels is not installed in this environment):
  * a REML linear mixed model with crossed random intercepts (Wald inference),
  * protein/cluster bootstrap, paired sign-flip permutation, exact sign test,
  * Holm / Benjamini-Hochberg multiplicity adjustment,
  * MDE calculation.

All randomised procedures use numpy.random.default_rng with fixed seeds.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy import linalg, optimize
from scipy import stats as sps

# ---------------------------------------------------------------- global config
REV = Path(r"D:\protein_recovery_work\peerj_revision_20261030")
RUNS = REV / "phase2" / "runs_data"
DATA = REV / "phase2" / "data"
STATS = REV / "phase2" / "stats"
FHS_MANIFEST = Path(
    r"D:\protein_recovery_work\postC22_stage1_fhs512_heldout_20261030_184403\FHS512_MANIFEST.csv"
)
CLUSTERS_TSV = Path(
    r"D:\protein_recovery_work\sequence_model_stageA_20261027_102225_966683\clusters.tsv"
)

SEEDS = (20261023, 20261024, 20261025)
TRAIN_SIZES = (128, 256, 512, 1024)
EPOCHS = (20, 40)
MODES = ("fullAA", "constant")
ARCHS = ("base", "pairtrack")
LAYERS = ("4_11", "12_23", "24_plus")
BANDS = ("40-80", "81-151", "152-256")

BOOT_B = 10000
PERM_B = 10000
BOOT_SEED = 20261030
PRIMARY_SPLIT = "fhs"  # FHS-512 = validation set (never tuned on)


# ------------------------------------------------------------------ data layer
def arm_dir(arch: str, size: int, seed: int, epoch: int, mode: str) -> Path:
    return RUNS / arch / f"train{size}" / f"seed{seed}_b{epoch}_{mode}"


def load_eval(arch: str, size: int, seed: int, epoch: int, mode: str, split: str) -> dict:
    p = arm_dir(arch, size, seed, epoch, mode) / f"eval_{split}.json"
    return json.loads(p.read_text(encoding="utf-8"))


def band_of(length: int) -> str:
    if 40 <= length <= 80:
        return "40-80"
    if 81 <= length <= 151:
        return "81-151"
    if 152 <= length <= 256:
        return "152-256"
    raise ValueError(f"length out of expected eval range: {length}")


def load_metadata() -> dict:
    """protein metadata per split: sample_id -> {cluster_id, length, band, ci}."""
    import csv

    meta = {"fhs": {}, "dev": {}}
    with FHS_MANIFEST.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            L = int(row["sequence_length"])
            b = band_of(L)
            assert b == row["length_band"], (row["sample_id"], b, row["length_band"])
            meta["fhs"][row["sample_id"]] = {
                "cluster_id": row["cluster_id"],
                "length": L,
                "band": b,
            }
    with (DATA / "dev66_manifest.csv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            L = int(row["sequence_length"])
            meta["dev"][row["sample_id"]] = {
                "cluster_id": row["cluster_id"],
                "length": L,
                "band": band_of(L),
            }
    # cross-check against the global clusters.tsv registry
    reg = {}
    with CLUSTERS_TSV.open(encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            reg[row["sample_id"]] = row["cluster_id"]
    for split in meta:
        for sid, m in meta[split].items():
            assert reg[sid] == m["cluster_id"], (split, sid)
    return meta


def build_dataset():
    """Return (long_df_records, delta_records, meta).

    long_df_records: one dict per (arch, size, seed, epoch, condition, split, sample_id, layer)
    delta_records:   one dict per (arch, size, seed, epoch, split, sample_id) with
                     per-layer and macro Delta = constant NLL - fullAA NLL (positive -> fullAA better),
                     plus absolute fullAA NLL values.
    """
    meta = load_metadata()
    long_rows = []
    delta_rows = []
    for split in ("fhs", "dev"):
        ids_ref = None
        for arch in ARCHS:
            for size in TRAIN_SIZES:
                for seed in SEEDS:
                    for epoch in EPOCHS:
                        vals = {}
                        for mode in MODES:
                            recs = load_eval(arch, size, seed, epoch, mode, split)["per_protein"]
                            d = {}
                            for r in recs:
                                sid = r["sample_id"]
                                assert r["split"] == split
                                layer_nll = {}
                                counts = {}
                                for lam in LAYERS:
                                    lp = r["layers"][lam]
                                    assert lp["count"] > 0
                                    layer_nll[lam] = float(lp["nll"])
                                    counts[lam] = int(lp["count"])
                                macro = float(np.mean([layer_nll[lam] for lam in LAYERS]))
                                assert abs(macro - float(r["macro_NLL"])) < 1e-6
                                d[sid] = {
                                    "layers": layer_nll,
                                    "counts": counts,
                                    "macro": macro,
                                    "overall": float(r["layers"]["overall"]["nll"]),
                                    "counts_overall": int(r["layers"]["overall"]["count"]),
                                }
                            vals[mode] = d
                        ids = set(vals["fullAA"]) & set(vals["constant"])
                        assert len(ids) == len(vals["fullAA"]) == len(vals["constant"])
                        if ids_ref is None:
                            ids_ref = set(ids)
                        assert ids_ref == ids, "protein id set changed across arms"
                        for sid in sorted(ids):
                            fa = vals["fullAA"][sid]
                            co = vals["constant"][sid]
                            assert fa["counts"] == co["counts"], (arch, size, seed, epoch, split, sid)
                            for lam in LAYERS:
                                long_rows.append(
                                    dict(
                                        arch=arch, train_size=size, seed=seed, epoch=epoch,
                                        condition="fullAA", split=split, sample_id=sid, layer=lam,
                                        nll=fa["layers"][lam], count=fa["counts"][lam],
                                        cluster_id=meta[split][sid]["cluster_id"],
                                        length=meta[split][sid]["length"], band=meta[split][sid]["band"],
                                    )
                                )
                                long_rows.append(
                                    dict(
                                        arch=arch, train_size=size, seed=seed, epoch=epoch,
                                        condition="constant", split=split, sample_id=sid, layer=lam,
                                        nll=co["layers"][lam], count=co["counts"][lam],
                                        cluster_id=meta[split][sid]["cluster_id"],
                                        length=meta[split][sid]["length"], band=meta[split][sid]["band"],
                                    )
                                )
                            row = dict(
                                arch=arch, train_size=size, seed=seed, epoch=epoch, split=split,
                                sample_id=sid,
                                cluster_id=meta[split][sid]["cluster_id"],
                                length=meta[split][sid]["length"],
                                band=meta[split][sid]["band"],
                                fullAA_macro=fa["macro"], constant_macro=co["macro"],
                                macro=co["macro"] - fa["macro"],
                            )
                            for lam in LAYERS:
                                row[f"fullAA_{lam}"] = fa["layers"][lam]
                                row[f"constant_{lam}"] = co["layers"][lam]
                                row[lam] = co["layers"][lam] - fa["layers"][lam]
                                row[f"count_{lam}"] = fa["counts"][lam]
                            row["fullAA_overall"] = fa["overall"]
                            row["constant_overall"] = co["overall"]
                            row["delta_overall"] = co["overall"] - fa["overall"]
                            row["count_overall"] = fa["counts_overall"]
                            delta_rows.append(row)
    return long_rows, delta_rows, meta


# --------------------------------------------------------------- resampling
def bootstrap_mean(values: np.ndarray, B: int = BOOT_B, seed: int = BOOT_SEED):
    """Percentile bootstrap over independent units (input sorted for determinism)."""
    v = np.sort(np.asarray(values, dtype=float))
    n = len(v)
    rng = np.random.default_rng(seed)
    W = rng.multinomial(n, np.full(n, 1.0 / n), size=B)
    means = (W @ v) / n
    return {
        "mean": float(v.mean()),
        "se": float(v.std(ddof=1) / math.sqrt(n)),
        "ci95": [float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))],
        "n": int(n),
        "boot_sd": float(means.std(ddof=1)),
    }


def bootstrap_median(values: np.ndarray, B: int = 2000, seed: int = BOOT_SEED):
    """Percentile bootstrap over independent units for the median (sorted input)."""
    v = np.sort(np.asarray(values, dtype=float))
    n = len(v)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(B, n))
    med = np.median(v[idx], axis=1)
    return {
        "median": float(np.median(v)),
        "ci95": [float(np.percentile(med, 2.5)), float(np.percentile(med, 97.5))],
        "B": int(B),
    }


def bootstrap_cluster_mean(values: np.ndarray, cluster_ids: np.ndarray, B: int = BOOT_B,
                           seed: int = BOOT_SEED, weighting: str = "observation"):
    """Cluster bootstrap: resample clusters with replacement (equal probability).

    weighting='observation': mean over all observations of the resampled clusters
                              (clusters enter with their size).
    weighting='cluster':     mean of the resampled clusters' means (cluster-equal).
    """
    v = np.asarray(values, dtype=float)
    cl = np.asarray(cluster_ids)
    order = np.argsort(cl, kind="stable")
    v = v[order]
    cl_sorted = cl[order]
    uniq, starts, counts = np.unique(cl_sorted, return_index=True, return_counts=True)
    sums = np.add.reduceat(v, starts)
    cm = sums / counts
    rng = np.random.default_rng(seed)
    nclus = len(uniq)
    W = rng.multinomial(nclus, np.full(nclus, 1.0 / nclus), size=B)
    if weighting == "cluster":
        stats_ = (W @ cm) / nclus
    else:
        stats_ = (W @ sums) / (W @ counts)
    return {
        "mean": float(v.mean()),
        "n_clusters": int(nclus),
        "weighting": weighting,
        "ci95": [float(np.percentile(stats_, 2.5)), float(np.percentile(stats_, 97.5))],
        "boot_sd": float(stats_.std(ddof=1)),
    }


def sign_flip_test(values: np.ndarray, B: int = PERM_B, seed: int = BOOT_SEED):
    """Two-sided paired sign-flip randomisation test for the mean."""
    v = np.asarray(values, dtype=float)
    n = len(v)
    obs = abs(v.mean())
    rng = np.random.default_rng(seed)
    signs = rng.choice(np.array([-1.0, 1.0]), size=(B, n))
    null = np.abs((signs * v).mean(axis=1))
    p = float((1 + np.sum(null >= obs - 1e-15)) / (B + 1))
    return {"mean": float(v.mean()), "p_two_sided": p, "B": int(B)}

def aligned_permutation_mean(values: np.ndarray, groups: np.ndarray, B: int = PERM_B,
                             seed: int = BOOT_SEED):
    """Aligned permutation test: permute group labels within the full sample.

    Used for unpaired group contrasts (e.g. length-band x condition interactions are
    paired within protein, so sign-flip is used there; this is a fallback).
    """
    v = np.asarray(values, dtype=float)
    g = np.asarray(groups)
    uniq = np.unique(g)
    obs = float(v.mean())
    rng = np.random.default_rng(seed)
    null = np.empty(B)
    for b in range(B):
        gp = rng.permutation(g)
        # statistic: difference between first and last group means (unused generic form)
        null[b] = np.mean([v[gp == u].mean() for u in uniq[:1]]) - np.mean([v[gp == u].mean() for u in uniq[-1:]])
    return {"obs": obs, "null": null, "p_two_sided": float((1 + np.sum(np.abs(null) >= abs(obs))) / (B + 1))}


def exact_sign_test(values: np.ndarray):
    v = np.asarray(values, dtype=float)
    pos = int(np.sum(v > 0))
    neg = int(np.sum(v < 0))
    n = pos + neg
    res = sps.binomtest(pos, n, 0.5, alternative="two-sided") if n > 0 else None
    return {"n_pos": pos, "n_neg": neg, "n_zero": int(np.sum(v == 0)), "p": float(res.pvalue) if res else None}


def cluster_level_sign_test(values: np.ndarray, cluster_ids: np.ndarray):
    v = np.asarray(values, dtype=float)
    cl = np.asarray(cluster_ids)
    order = np.argsort(cl, kind="stable")
    v = v[order]
    cl = cl[order]
    uniq, starts, counts = np.unique(cl, return_index=True, return_counts=True)
    cm = np.add.reduceat(v, starts) / counts
    return exact_sign_test(cm)


def holm(pvals: dict) -> dict:
    items = sorted(((k, float(p)) for k, p in pvals.items() if p is not None), key=lambda x: x[1])
    m = len(items)
    out = {}
    prev = 0.0
    for i, (k, p) in enumerate(items):
        adj = min(1.0, max(prev, (m - i) * p))
        prev = adj
        out[k] = adj
    return out


def bh(pvals: dict) -> dict:
    items = sorted(((k, float(p)) for k, p in pvals.items() if p is not None), key=lambda x: x[1])
    m = len(items)
    out = {}
    prev = 1.0
    for i in range(m - 1, -1, -1):
        k, p = items[i]
        adj = min(prev, p * m / (i + 1))
        prev = adj
        out[k] = adj
    return out


def mde(sd: float, n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    z_a = float(sps.norm.ppf(1 - alpha / 2))
    z_b = float(sps.norm.ppf(power))
    return (z_a + z_b) * float(sd) / math.sqrt(n)


# ------------------------------------------------------------- REML mixed model
class CrossedREML:
    """REML linear mixed model with crossed random intercepts.

    y = X beta + sum_g Z_g u_g + eps,  u_g ~ N(0, sigma2_g I),  eps ~ N(0, sigma2_e I)

    The profiled REML likelihood is evaluated through the Woodbury identity
      M = I + Z G Z' / sigma2_e,      M^-1 = I - Z (D + Z'Z)^-1 Z',  D = diag(1/gamma)
      log|M| = sum_g n_g log gamma_g + log|D + Z'Z|
    so only q x q dense algebra is needed (q = number of random-effect levels).
    """

    def __init__(self, y, X, groups, group_names=None, max_iter=400):
        self.y = np.asarray(y, dtype=float)
        self.X = np.asarray(X, dtype=float)
        self.groups = [np.asarray(g, dtype=int) for g in groups]
        self.group_names = group_names or [f"g{i}" for i in range(len(groups))]
        self.N, self.p = self.X.shape
        self.q = sum(int(g.max()) + 1 for g in self.groups)
        self.codes = []
        self.counts = []
        self.offset = []
        off = 0
        for g in self.groups:
            nlev = int(g.max()) + 1
            self.counts.append(np.bincount(g, minlength=nlev).astype(float))
            self.codes.append(g + off)
            self.offset.append(off)
            off += nlev
        self.nlev = [len(c) for c in self.counts]
        # cross-tab blocks of Z'Z
        self.blocks = {}
        for i in range(len(self.groups)):
            for j in range(i, len(self.groups)):
                gi, gj = self.groups[i], self.groups[j]
                C = np.zeros((self.nlev[i], self.nlev[j]))
                np.add.at(C, (gi, gj), 1.0)
                self.blocks[(i, j)] = C
        # aggregated Z'y and Z'X per group
        self.Zy = []
        self.ZX = []
        for i, g in enumerate(self.groups):
            nlev = self.nlev[i]
            zy = np.zeros(nlev)
            np.add.at(zy, g, self.y)
            zx = np.zeros((nlev, self.p))
            np.add.at(zx, g, self.X)
            self.Zy.append(zy)
            self.ZX.append(zx)
        self.XtX = self.X.T @ self.X
        self.Xty = self.X.T @ self.y
        self.yty = float(self.y @ self.y)
        self.ZtZ = self._build()  # with gamma = 1 placeholder -> structurally fixed part
        self.res = None

    # ---- matrices ----
    def _build(self):
        q = self.q
        M = np.zeros((q, q))
        for i in range(len(self.groups)):
            for j in range(i, len(self.groups)):
                C = self.blocks[(i, j)]
                oi, oj = self.offset[i], self.offset[j]
                M[oi:oi + self.nlev[i], oj:oj + self.nlev[j]] = C
                if i != j:
                    M[oj:oj + self.nlev[j], oi:oi + self.nlev[i]] = C.T
        return M

    def _negreml(self, log_gamma):
        gamma = np.exp(np.clip(log_gamma, -30, 30))
        D = np.zeros(self.q)
        for i, g in enumerate(gamma):
            D[self.offset[i]:self.offset[i] + self.nlev[i]] = 1.0 / g
        A = self.ZtZ + np.diag(D)
        try:
            cf = linalg.cho_factor(A, lower=True)
            logdet_A = 2.0 * np.sum(np.log(np.diag(cf[0])))
        except linalg.LinAlgError:
            return 1e25
        # X'M^-1 X = XtX - (ZX)' A (ZX)
        ZXall = np.vstack(self.ZX)  # q x p
        Zyall = np.concatenate(self.Zy)
        AZX = linalg.cho_solve(cf, ZXall)
        AZy = linalg.cho_solve(cf, Zyall)
        XtMX = self.XtX - ZXall.T @ AZX
        XtMy = self.Xty - ZXall.T @ AZy
        ytMy = self.yty - Zyall @ AZy
        try:
            cf2 = linalg.cho_factor(XtMX, lower=True)
            logdet_XtMX = 2.0 * np.sum(np.log(np.diag(cf2[0])))
            beta = linalg.cho_solve(cf2, XtMy)
        except linalg.LinAlgError:
            return 1e25
        S = float(ytMy - beta @ XtMy)
        if not np.isfinite(S) or S <= 0:
            return 1e25
        s2e = S / (self.N - self.p)
        logdet_G = float(sum(self.nlev[i] * np.log(gamma[i]) for i in range(len(gamma))))
        ll = -0.5 * ((self.N - self.p) * (math.log(s2e) + 1.0) + logdet_G + logdet_A + logdet_XtMX)
        self._last = dict(beta=beta, s2e=s2e, XtMX=XtMX, S=S)
        return -ll if np.isfinite(ll) else 1e25

    def fit(self, starts=None, polish=True):
        k = len(self.groups)
        if starts is None:
            starts = [np.zeros(k), np.full(k, -2.0), np.full(k, 2.0)]
        best = None
        for s in starts:
            try:
                r = optimize.minimize(
                    self._negreml, np.asarray(s, float), method="L-BFGS-B",
                    bounds=[(-25, 25)] * k,
                    options=dict(maxiter=200, ftol=1e-12, gtol=1e-9, maxls=50),
                )
                cand = r
                if polish:
                    r2 = optimize.minimize(self._negreml, r.x, method="Nelder-Mead",
                                           options=dict(maxiter=2000, xatol=1e-9, fatol=1e-10))
                    if r2.fun <= r.fun:
                        cand = r2
                if best is None or cand.fun < best.fun:
                    best = cand
            except Exception:
                continue
        if best is None:
            raise RuntimeError("LMM optimisation failed")
        self._negreml(best.x)
        gamma = np.exp(np.clip(best.x, -30, 30))
        last = self._last
        s2e = last["s2e"]
        cov = s2e * linalg.inv(last["XtMX"])
        se = np.sqrt(np.diag(cov))
        b = last["beta"]
        var = {self.group_names[i]: float(gamma[i] * s2e) for i in range(k)}
        self.res = dict(
            beta={f"x{j}": float(b[j]) for j in range(self.p)},
            se={f"x{j}": float(se[j]) for j in range(self.p)},
            cov=cov,
            var_components=dict(var, residual=float(s2e)),
            icc_cluster=None,
            neg2ll=float(-2 * (-best.fun)),
            converged=bool(best.success),
            n_obs=int(self.N), n_fixed=int(self.p), n_random_levels=int(self.q),
            log_gamma=[float(v) for v in best.x],
            XtMX=last["XtMX"],
        )
        return self.res

    def coef(self, j, name=None):
        b = self.res["beta"][f"x{j}"]
        se = self.res["se"][f"x{j}"]
        z = 1.959963984540054
        return {
            "name": name or f"x{j}",
            "coef": b, "se": se,
            "ci95_z": [b - z * se, b + z * se],
            "ci95_t": [b - float(sps.t.ppf(0.975, self.N - self.p)) * se,
                       b + float(sps.t.ppf(0.975, self.N - self.p)) * se],
            "z": b / se if se > 0 else None,
            "p_z": float(2 * (1 - sps.norm.cdf(abs(b / se)))) if se > 0 else None,
        }

    def joint(self, L, name=""):
        """Wald test for a linear combination L @ beta (1-D)."""
        L = np.asarray(L, float).reshape(-1)
        b = np.array([self.res["beta"][f"x{j}"] for j in range(self.p)])
        cov = self.res["cov"]
        est = float(L @ b)
        se = float(math.sqrt(max(L @ cov @ L, 0.0)))
        z = 1.959963984540054
        return {
            "name": name, "estimate": est, "se": se,
            "ci95": [est - z * se, est + z * se],
            "z": est / se if se > 0 else None,
            "p": float(2 * (1 - sps.norm.cdf(abs(est / se)))) if se > 0 else None,
        }


def design_matrix(df, formula_terms, coding: dict | None = None):
    """Build a fixed-effect design matrix from a list of column specs.

    Each spec is (kind, name): kind in {'intercept', 'dummy', 'numeric'}
      dummy: (name, level, ref) -> indicator name==level (ref excluded)
    Returns X, column names.
    """
    cols = []
    names = []
    for spec in formula_terms:
        if spec[0] == "intercept":
            cols.append(np.ones(len(df)))
            names.append("intercept")
        elif spec[0] == "dummy":
            _, col, level, ref = spec
            cols.append(np.asarray(df[col] == level, float))
            names.append(f"{col}[{level}|{ref}]")
        elif spec[0] == "numeric":
            _, col = spec
            cols.append(np.asarray(df[col], float))
            names.append(col)
        else:
            raise ValueError(spec)
    return np.column_stack(cols), names


# --------------------------------------------------------------- small helpers
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def jsonable(o):
    if isinstance(o, dict):
        return {k: jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def _to_gzip_csv(rows, path: Path, fieldnames=None):
    import csv, gzip

    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fns = fieldnames or list(rows[0].keys())
    with gzip.open(path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fns)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in fns})


def _to_csv(rows, path: Path, fieldnames=None):
    import csv

    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fns = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fns)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in fns})
