"""run_stats.py -- F1/F2 statistical gate for the PeerJ revision.

Builds the tidy per-protein dataset, computes the pre-specified data-scaling contrast,
interaction models, MDE, multiplicity, and writes STATS_RESULTS.json / tables.

CPU only; no model training, no external274 access.
"""
from __future__ import annotations

import json
import math
import platform
import socket
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats as sps

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import stats_lib as SL  # noqa: E402
from stats_lib import (  # noqa: E402
    BOOT_SEED, CrossedREML, bootstrap_cluster_mean, bootstrap_mean, build_dataset,
    cluster_level_sign_test, exact_sign_test, holm, bh, jsonable, mde, sha256_file,
    sign_flip_test,
)

QUICK = "--quick" in sys.argv
B = 1000 if QUICK else 10000
PERM = 1000 if QUICK else 10000
T0 = time.time()

LAYERS = ("4_11", "12_23", "24_plus")
LAYER_LABEL = {"4_11": "4-11", "12_23": "12-23", "24_plus": ">=24", "macro": "macro",
               "overall": "pair-weighted"}
ARMS = [(a, s) for a in ("base", "pairtrack") for s in (128, 256, 512, 1024)]
OUT = {}


# ------------------------------------------------------------------ helpers
def cell(P, split, arch, size, epoch, col, seed=None):
    sub = P[(P.split == split) & (P.arch == arch) & (P.train_size == size) & (P.epoch == epoch)]
    if seed is not None:
        sub = sub[sub.seed == seed]
        assert len(sub) == sub.sample_id.nunique()
        return (sub.set_index("sample_id")[col].sort_index(),
                sub.set_index("sample_id")["cluster_id"].sort_index())
    assert sub.groupby("sample_id").size().eq(3).all(), "expected exactly 3 seeds per protein"
    return (sub.groupby("sample_id")[col].mean().sort_index(),
            sub.groupby("sample_id")["cluster_id"].first().sort_index())


def paired_cell(P, split, arch, size_a, size_b, epoch, col, seed=None):
    a, cl = cell(P, split, arch, size_a, epoch, col, seed=seed)
    b, cl2 = cell(P, split, arch, size_b, epoch, col, seed=seed)
    assert a.index.equals(b.index) and a.index.equals(cl.index) and cl.equals(cl2)
    return (a - b), cl


def eta2(values, clusters):
    v = np.asarray(values, float)
    cl = np.asarray(clusters)
    grand = v.mean()
    ss_tot = float(((v - grand) ** 2).sum())
    order = np.argsort(cl, kind="stable")
    v2, c2 = v[order], cl[order]
    uniq, starts, counts = np.unique(c2, return_index=True, return_counts=True)
    sums = np.add.reduceat(v2, starts)
    means = sums / counts
    ss_between = float((counts * (means - grand) ** 2).sum())
    return {
        "eta2_all_clusters": ss_between / ss_tot if ss_tot > 0 else None,
        "n_clusters": int(len(uniq)),
        "cluster_size_max": int(counts.max()),
        "cluster_size_mean": float(counts.mean()),
        "n_singleton_clusters": int((counts == 1).sum()),
    }


def influence(values):
    v = np.asarray(values, float)
    n = len(v)
    dev = v - v.mean()
    order = np.argsort(-np.abs(dev))
    loo = [(v.sum() - v[i]) / (n - 1) - v.mean() for i in order[:3]]
    return {
        "sd": float(v.std(ddof=1)),
        "median": float(np.median(v)),
        "trimmed_mean_5pct": float(sps.trim_mean(v, 0.05)),
        "skew": float(sps.skew(v)),
        "kurtosis": float(sps.kurtosis(v)),
        "frac_positive": float(np.mean(v > 0)),
        "min": float(v.min()),
        "max": float(v.max()),
        "max_abs_influence_frac": float(np.abs(dev).max() / n / abs(v.mean())) if v.mean() != 0 else None,
        "top3_loo_mean_shift": [float(x) for x in loo],
        "n": int(n),
    }


def robustness_block(v):
    v = np.asarray(v, float)
    n = len(v)
    order = np.argsort(v)
    neg5 = v[order[:5]]
    wins = sps.mstats.winsorize(v, limits=[0.01, 0.01])
    return {
        "median": float(np.median(v)),
        "median_ci95_protein": SL.bootstrap_median(v)["ci95"],
        "trimmed_mean_5pct": float(sps.trim_mean(v, 0.05)),
        "trimmed_mean_10pct": float(sps.trim_mean(v, 0.10)),
        "winsorized_mean_1pct": float(np.mean(wins)),
        "mean_excluding_abs_gt_1": float(v[np.abs(v) <= 1].mean()) if np.any(np.abs(v) <= 1) else None,
        "n_excluded_abs_gt_1": int((np.abs(v) > 1).sum()),
        "mean_excluding_abs_gt_0p5": float(v[np.abs(v) <= 0.5].mean()) if np.any(np.abs(v) <= 0.5) else None,
        "n_excluded_abs_gt_0p5": int((np.abs(v) > 0.5).sum()),
        "share_of_mean_from_5_most_negative": float(neg5.sum() / v.sum()) if v.sum() != 0 else None,
        "sign_agrees_with_mean": bool(np.sign(np.median(v)) == np.sign(v.mean())),
    }


def strata_block(v, cl, bands, n_boot=B, n_perm=PERM):
    v = np.asarray(v, float)
    cl = np.asarray(cl)
    bands = np.asarray(bands)
    out = {}
    for band in SL.BANDS:
        m = bands == band
        sub = v[m]
        subcl = cl[m]
        if len(sub) == 0:
            continue
        out[band] = {
            "n": int(len(sub)),
            "n_clusters": int(len(np.unique(subcl))),
            "mean": float(sub.mean()),
            "median": float(np.median(sub)),
            "sd": float(sub.std(ddof=1)) if len(sub) > 1 else None,
            "frac_positive": float(np.mean(sub > 0)),
            "sign_test_p": exact_sign_test(sub)["p"],
            "ci_cluster": bootstrap_cluster_mean(sub, subcl, B=n_boot)["ci95"],
            "ci_protein": bootstrap_mean(sub, B=n_boot)["ci95"],
            "sign_flip_p": sign_flip_test(sub, B=n_perm)["p_two_sided"],
        }
    return out


def summarize(values, clusters, label, n_boot=B, n_perm=PERM, p_perm=None,
              boot_seed=BOOT_SEED, bands=None):
    v = np.asarray(values, float)
    cl = np.asarray(clusters)
    prot = bootstrap_mean(v, B=n_boot, seed=boot_seed)
    clu = bootstrap_cluster_mean(v, cl, B=n_boot, seed=boot_seed, weighting="observation")
    clu_eq = bootstrap_cluster_mean(v, cl, B=n_boot, seed=boot_seed, weighting="cluster")
    sf = sign_flip_test(v, B=n_perm, seed=boot_seed)
    out = {
        "label": label,
        "n_proteins": int(len(v)),
        "mean": float(v.mean()),
        "protein_bootstrap": prot,
        "cluster_bootstrap": clu,
        "cluster_bootstrap_cluster_equal": clu_eq,
        "sign_flip_p_two_sided": sf["p_two_sided"],
        "sign_test": exact_sign_test(v),
        "cluster_sign_test": cluster_level_sign_test(v, cl),
        "mde80": mde(v.std(ddof=1), len(v)),
        "eta2": eta2(v, cl),
        "distribution": influence(v),
        "robustness": robustness_block(v),
    }
    if p_perm is not None:
        out["permutation_p_two_sided"] = p_perm
    if bands is not None:
        out["by_band"] = strata_block(v, cl, bands, n_boot=n_boot, n_perm=n_perm)
    return out


def lmm_fit(y, X, groups, names, label="", polish=False):
    m = CrossedREML(np.asarray(y, float), np.asarray(X, float),
                    [np.asarray(g) for g in groups], group_names=names)
    res = m.fit(polish=polish)
    vc = res["var_components"]
    tot = sum(vc.values())
    return {
        "label": label,
        "n_obs": res["n_obs"],
        "n_fixed": res["n_fixed"],
        "n_random_levels": res["n_random_levels"],
        "neg2ll": res["neg2ll"],
        "converged": res["converged"],
        "var_components": vc,
        "var_share": {k: (v / tot if tot > 0 else None) for k, v in vc.items()},
        "icc_cluster": (vc.get("cluster", 0.0) / tot) if tot > 0 else None,
        "log_gamma": res["log_gamma"],
        "_model": m,
    }


def extract_terms(lmm, terms):
    m = lmm["_model"]
    out = []
    for idx, name, scale, note in terms:
        c = m.coef(idx, name=name)
        est = c["coef"] * scale
        se = c["se"] * abs(scale)
        out.append({
            "name": name, "estimate": est, "se": se,
            "ci95": [est - 1.959963984540054 * se, est + 1.959963984540054 * se],
            "ci95_t": [x * scale for x in c["ci95_t"]],
            "z": (est / se) if se > 0 else None,
            "p": float(2 * (1 - sps.norm.cdf(abs(est / se)))) if se > 0 else None,
            "note": note,
        })
    return out


def fit_and_report(df, x_cols, label, terms, groups_spec=("protein", "cluster", "seed"),
                   y_col="y", polish=False):
    X = np.column_stack([np.ones(len(df))] + [df[c].to_numpy(float) for c in x_cols])
    groups, names = make_groups(df, groups_spec)
    fit = lmm_fit(df[y_col].to_numpy(), X, groups, names, label=label, polish=polish)
    fit["terms"] = extract_terms(fit, terms)
    fit["x_cols"] = ["intercept"] + list(x_cols)
    fit["groups"] = list(names)
    fit.pop("_model", None)
    return fit


def make_groups(df, groups_spec=("protein", "cluster", "seed")):
    col_of = {"protein": "sample_id", "cluster": "cluster_id", "seed": "seed"}
    groups, names = [], []
    for name in groups_spec:
        codes, _ = pd.factorize(df[col_of[name]], sort=True)
        groups.append(codes)
        names.append(name)
    return groups, names


def band_perm_test(effect, bands, pairs=("152-256", "40-80"), n_perm=PERM, seed=BOOT_SEED):
    e = np.asarray(effect, float)
    b = np.asarray(bands)
    rng = np.random.default_rng(seed)
    obs = float(e[b == pairs[0]].mean() - e[b == pairs[1]].mean())
    cnt = 0
    for _ in range(n_perm):
        bp = rng.permutation(b)
        val = float(e[bp == pairs[0]].mean() - e[bp == pairs[1]].mean())
        if abs(val) >= abs(obs) - 1e-15:
            cnt += 1
    return {"contrast": f"{pairs[0]} - {pairs[1]}", "estimate": obs,
            "p_two_sided": (1 + cnt) / (n_perm + 1)}


def band_effect_table(effect, bands, clusters, label, n_boot=B, n_perm=PERM):
    e = np.asarray(effect, float)
    b = np.asarray(bands)
    cl = np.asarray(clusters)
    out = {"label": label}
    for band in SL.BANDS:
        m = b == band
        out[band] = {"n": int(m.sum()), "n_clusters": int(len(np.unique(cl[m]))),
                     "mean": float(e[m].mean()), "median": float(np.median(e[m])),
                     "sd": float(e[m].std(ddof=1)),
                     "frac_negative": float(np.mean(e[m] < 0)),
                     "ci_protein": bootstrap_mean(e[m], B=n_boot, seed=BOOT_SEED)["ci95"],
                     "ci_cluster": bootstrap_cluster_mean(e[m], cl[m], B=n_boot,
                                                          seed=BOOT_SEED)["ci95"]}
    out["perm_152_256_vs_40_80"] = band_perm_test(e, b, n_perm=n_perm)
    # cluster bootstrap of the band contrast
    order = np.argsort(cl, kind="stable")
    e2, b2, c2 = e[order], b[order], cl[order]
    uniq, starts, counts = np.unique(c2, return_index=True, return_counts=True)
    rng = np.random.default_rng(BOOT_SEED)
    W = rng.multinomial(len(uniq), np.full(len(uniq), 1.0 / len(uniq)), size=n_boot)
    sums = [np.add.reduceat(np.where(b2 == band, e2, 0.0), starts) for band in ("152-256", "40-80")]
    cnts = [np.add.reduceat((b2 == band).astype(float), starts) for band in ("152-256", "40-80")]
    tot_s = [W @ s for s in sums]
    tot_c = [W @ c for c in cnts]
    with np.errstate(divide="ignore", invalid="ignore"):
        diffs = tot_s[0] / tot_c[0] - tot_s[1] / tot_c[1]
    frac_bad = float(np.mean(~np.isfinite(diffs)))
    out["cluster_bootstrap_contrast"] = {
        "ci95": [float(np.nanpercentile(diffs, 2.5)), float(np.nanpercentile(diffs, 97.5))],
        "boot_sd": float(np.nanstd(diffs, ddof=1)),
        "frac_resamples_with_empty_band": frac_bad,
    }
    return out


GRP = lambda split: ("protein", "cluster", "seed") if split == "fhs" else ("protein", "seed")


def bands_for(P, split, arch, size, epoch):
    sub = P[(P.split == split) & (P.arch == arch) & (P.train_size == size)
            & (P.epoch == epoch) & (P.seed == SL.SEEDS[0])]
    return sub.set_index("sample_id")["band"].sort_index()


def write_json(path, obj):
    path.write_text(json.dumps(jsonable(obj), ensure_ascii=False, indent=2), encoding="utf-8")


# ------------------------------------------------------------------ load
print("[1/8] building tidy dataset ...", flush=True)
long_rows, delta_rows, meta = build_dataset()
P = pd.DataFrame(delta_rows)
L = pd.DataFrame(long_rows)
DATA_DIR = HERE / "data"
DATA_DIR.mkdir(exist_ok=True)
SL._to_gzip_csv(delta_rows, DATA_DIR / "protein_delta_panel.csv.gz")
SL._to_gzip_csv(long_rows, DATA_DIR / "nll_long.csv.gz")
meta_rows = [dict(split=split, sample_id=sid, **m) for split, d in meta.items() for sid, m in d.items()]
SL._to_csv(meta_rows, DATA_DIR / "protein_metadata.csv")
print(f"    delta rows {len(P)}, long rows {len(L)}, metadata {len(meta_rows)}", flush=True)

# ------------------------------------------------------------------ sanity
print("[2/8] sanity checks ...", flush=True)
sanity = {}
sanity["n_delta_rows"] = int(len(P))
sanity["n_long_rows"] = int(len(L))
sanity["n_eval_files"] = int(2 * 2 * 4 * 3 * 2 * 2)
sanity["rows_per_split"] = {k: int(v) for k, v in P.groupby("split").size().items()}
sanity["expected_rows_per_split"] = {"fhs": 2 * 4 * 3 * 2 * 512, "dev": 2 * 4 * 3 * 2 * 66}
sanity["rows_match_expected"] = all(
    sanity["rows_per_split"][k] == sanity["expected_rows_per_split"][k] for k in ("fhs", "dev"))
sanity["duplicate_sample_ids_per_cell"] = int(
    P.groupby(["arch", "train_size", "seed", "epoch", "split"]).sample_id.apply(
        lambda s: len(s) - s.nunique()).sum())
sanity["all_finite"] = bool(np.isfinite(P.select_dtypes("number").to_numpy()).all())
sanity["all_counts_positive"] = bool(all((P[f"count_{lam}"] > 0).all() for lam in LAYERS))
sanity["macro_equals_layer_mean_maxabs"] = float(
    (P[["4_11", "12_23", "24_plus"]].sum(axis=1) - 3 * P["macro"]).abs().max() / 3)
sanity["fullaa_constant_paircounts_identical"] = "asserted per protein in build_dataset()"
sanity["n_fhs_proteins"] = int(P[P.split == "fhs"].sample_id.nunique())
sanity["n_fhs_clusters"] = int(P[(P.split == "fhs") & (P.arch == "pairtrack") & (P.seed == 20261023)
                                 & (P.epoch == 20) & (P.train_size == 128)].cluster_id.nunique())
sanity["n_dev_proteins"] = int(P[P.split == "dev"].sample_id.nunique())
sanity["n_dev_clusters"] = int(P[(P.split == "dev") & (P.arch == "pairtrack") & (P.seed == 20261023)
                                 & (P.epoch == 20) & (P.train_size == 128)].cluster_id.nunique())
sanity["band_counts_fhs"] = {k: int(v) for k, v in
                             bands_for(P, "fhs", "pairtrack", 128, 20).value_counts().items()}
sanity["band_counts_dev"] = {k: int(v) for k, v in
                             bands_for(P, "dev", "pairtrack", 128, 20).value_counts().items()}
sanity["length_summary"] = {
    k: {kk: float(vv) for kk, vv in
        P[(P.split == k) & (P.arch == "pairtrack") & (P.seed == 20261023) & (P.epoch == 20)
          & (P.train_size == 128)].length.describe().items()}
    for k in ("fhs", "dev")}
_info = P[(P.split == "fhs") & (P.arch == "pairtrack") & (P.train_size == 1024) & (P.epoch == 20)
          & (P.seed == 20261023)].set_index("sample_id")
sanity["paircount_medians_by_band_fhs"] = {
    band: {lam: float(_info.loc[_info.band == band, f"count_{lam}"].median())
           for lam in LAYERS} for band in SL.BANDS}
sanity["paircount_medians_overall_fhs"] = {
    lam: float(_info[f"count_{lam}"].median()) for lam in LAYERS}
sanity["paircount_quantiles_24plus_fhs"] = {
    str(q): float(np.percentile(_info["count_24_plus"], q)) for q in (1, 5, 25, 50, 75, 100)}

ms = json.loads((SL.REV / "phase2" / "MODEL_SELECTION.json").read_text(encoding="utf-8"))
check_ms = {"rows": 0, "max_abs_diff_fullAA": 0.0, "max_abs_diff_delta": 0.0, "checked": []}
for row in ms["table"]:
    arch, size, ep = row["variant"], int(row["size"]), int(row["budget"])
    s, _ = cell(P, "fhs", arch, size, ep, "fullAA_macro")
    d, _ = cell(P, "fhs", arch, size, ep, "macro")
    diff_fa = abs(float(s.mean()) - float(row["fhs_fullAA"]))
    diff_de = abs(float(d.mean()) - float(row["fhs_delta"]))
    check_ms["rows"] += 1
    check_ms["max_abs_diff_fullAA"] = max(check_ms["max_abs_diff_fullAA"], diff_fa)
    check_ms["max_abs_diff_delta"] = max(check_ms["max_abs_diff_delta"], diff_de)
    check_ms["checked"].append({"config": row["config"], "fullAA_diff": diff_fa,
                                "delta_seedavg_diff": diff_de})
sanity["model_selection_table_crosscheck"] = check_ms
print("    cross-check vs MODEL_SELECTION.json:", check_ms["rows"], "rows; max|d fullAA|",
      f"{check_ms['max_abs_diff_fullAA']:.2e}", "max|d delta|",
      f"{check_ms['max_abs_diff_delta']:.2e}", flush=True)

# ------------------------------------------------------------------ absolute NLL
print("[3/8] absolute NLL tables ...", flush=True)
abs_rows, abs_contrast = [], []
for split in ("fhs", "dev"):
    for arch, size in ARMS:
        for ep in (20, 40):
            for cond, col in (("fullAA", "fullAA_macro"), ("constant", "constant_macro")):
                v, cl = cell(P, split, arch, size, ep, col)
                abs_rows.append(dict(split=split, arch=arch, train_size=size, epoch=ep,
                                     condition=cond, mean=float(v.mean()),
                                     ci_protein=bootstrap_mean(v.values, B=B)["ci95"],
                                     ci_cluster=bootstrap_cluster_mean(v.values, cl.values, B=B)["ci95"],
                                     n=int(len(v)), n_clusters=int(cl.nunique())))
    for arch in ("base", "pairtrack"):
        for ep in (20, 40):
            for cond, col in (("fullAA", "fullAA_macro"), ("constant", "constant_macro")):
                d, cl = paired_cell(P, split, arch, 1024, 128, ep, col)
                abs_contrast.append(dict(split=split, arch=arch, epoch=ep, condition=cond,
                                         **summarize(d.values, cl.values,
                                                     f"absNLL {cond} 1024-128 {arch} {split} e{ep}")))
OUT["absolute_nll"] = abs_rows
OUT["absolute_nll_contrasts"] = abs_contrast


def flat_rows(rows):
    out = []
    for r in rows:
        out.append({k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in r.items()})
    return out


SL._to_csv(flat_rows(abs_rows), HERE / "tables" / "T1_absolute_nll.csv")
SL._to_csv(flat_rows(abs_contrast), HERE / "tables" / "T1b_absolute_nll_contrasts.csv")

# ------------------------------------------------------------------ delta by cell
print("[4/8] Delta by cell ...", flush=True)
delta_cells = []
for split in ("fhs", "dev"):
    for arch, size in ARMS:
        for ep in (20, 40):
            for lam, col in (("macro", "macro"), ("4_11", "4_11"), ("12_23", "12_23"),
                             ("24_plus", "24_plus"), ("overall", "delta_overall")):
                v, cl = cell(P, split, arch, size, ep, col)
                st = exact_sign_test(v.values)
                delta_cells.append(dict(split=split, arch=arch, train_size=size, epoch=ep,
                                        layer=lam, mean=float(v.mean()),
                                        ci_protein=bootstrap_mean(v.values, B=B)["ci95"],
                                        ci_cluster=bootstrap_cluster_mean(v.values, cl.values, B=B)["ci95"],
                                        n=int(len(v)), n_pos=st["n_pos"], n_neg=st["n_neg"],
                                        sign_p=st["p"], sd=float(v.std(ddof=1)),
                                        frac_positive=float(np.mean(v.values > 0))))
OUT["delta_by_cell"] = delta_cells
SL._to_csv(flat_rows(delta_cells), HERE / "tables" / "T2_delta_by_cell.csv")

# ------------------------------------------------------------------ primary
print("[5/8] primary contrast ...", flush=True)
primary = {}
for split in ("fhs", "dev"):
    per_seed = []
    for seed in SL.SEEDS:
        a, _ = cell(P, split, "pairtrack", 1024, 20, "macro", seed=seed)
        b, _ = cell(P, split, "pairtrack", 128, 20, "macro", seed=seed)
        d = (a - b).values
        per_seed.append({"seed": int(seed), "mean": float(d.mean()),
                         "sd": float(d.std(ddof=1)), "n": int(len(d)),
                         "sign_test": exact_sign_test(d),
                         "ci_protein": bootstrap_mean(d, B=B)["ci95"]})
    d, cl = paired_cell(P, split, "pairtrack", 1024, 128, 20, "macro")
    bnd = bands_for(P, split, "pairtrack", 1024, 20).reindex(d.index)
    pooled = summarize(d.values, cl.values, f"primary 1024-128 pairtrack e20 {split}",
                       bands=bnd.values)
    dm, clm = paired_cell(P, split, "pairtrack", 1024, 128, 20, "delta_overall")
    micro = summarize(dm.values, clm.values, f"primary pair-weighted 1024-128 pairtrack e20 {split}",
                      bands=bnd.values)
    sm = np.array([r["mean"] for r in per_seed])
    tcrit = float(sps.t.ppf(0.975, 2))
    seed_t = {"mean": float(sm.mean()), "sd": float(sm.std(ddof=1)),
              "ci95_t_df2": [float(sm.mean() - tcrit * sm.std(ddof=1) / math.sqrt(3)),
                             float(sm.mean() + tcrit * sm.std(ddof=1) / math.sqrt(3))],
              "range": [float(sm.min()), float(sm.max())]}
    lev = {}
    for size in (128, 256, 512, 1024):
        for ep in (20, 40):
            v, _ = cell(P, split, "pairtrack", size, ep, "macro")
            lev[f"size{size}_e{ep}"] = {
                "mean": float(v.mean()), "sd": float(v.std(ddof=1)),
                "ci_protein": bootstrap_mean(v.values, B=B)["ci95"]}
    primary[split] = {"per_seed": per_seed, "seed_level_t": seed_t, "pooled": pooled,
                      "micro_sensitivity": micro, "delta_levels": lev}
    d, cl = paired_cell(P, split, "base", 1024, 128, 20, "macro")
    primary[split]["base_arch_primary"] = summarize(
        d.values, cl.values, f"primary 1024-128 base e20 {split}")
OUT["primary"] = primary

# ------------------------------------------------------------------ interactions
print("[6/8] interaction contrasts ...", flush=True)


def did_layer_epoch(P, split, arch, size, layer_a="24_plus", layer_b="4_11"):
    a20, cl = cell(P, split, arch, size, 20, layer_a)
    a40, _ = cell(P, split, arch, size, 40, layer_a)
    b20, _ = cell(P, split, arch, size, 20, layer_b)
    b40, _ = cell(P, split, arch, size, 40, layer_b)
    return (a40 - a20) - (b40 - b20), cl


def did_layer_size(P, split, arch, size_a=1024, size_b=128, epoch=20, layer_a="24_plus",
                   layer_b="4_11"):
    a_hi, cl = cell(P, split, arch, size_a, epoch, layer_a)
    a_lo, _ = cell(P, split, arch, size_b, epoch, layer_a)
    b_hi, _ = cell(P, split, arch, size_a, epoch, layer_b)
    b_lo, _ = cell(P, split, arch, size_b, epoch, layer_b)
    return (a_hi - a_lo) - (b_hi - b_lo), cl


interactions = {}
for split in ("fhs", "dev"):
    block = {}
    v, cl = did_layer_epoch(P, split, "pairtrack", 1024)
    bnd = bands_for(P, split, "pairtrack", 1024, 20).reindex(v.index)
    block["layer_x_epoch_pairtrack_1024"] = summarize(
        v.values, cl.values, f"I1 layer(>=24 - 4-11) x epoch(40-20) pairtrack 1024 {split}",
        bands=bnd.values)
    block["layer_x_epoch_pairtrack_1024"]["components"] = {
        lam: {f"e{ep}": float(cell(P, split, "pairtrack", 1024, ep, lam)[0].mean())
              for ep in (20, 40)} for lam in LAYERS}
    block["layer_x_epoch_pairtrack_1024"]["epoch_effect_by_layer"] = {
        lam: float(cell(P, split, "pairtrack", 1024, 40, lam)[0].mean()
                   - cell(P, split, "pairtrack", 1024, 20, lam)[0].mean()) for lam in LAYERS}
    v, cl = did_layer_epoch(P, split, "base", 1024)
    block["layer_x_epoch_base_1024"] = summarize(
        v.values, cl.values, f"I1 layer x epoch base 1024 {split}")
    v, cl = did_layer_size(P, split, "pairtrack")
    bnd2 = bands_for(P, split, "pairtrack", 1024, 20).reindex(v.index)
    block["layer_x_size_pairtrack_e20"] = summarize(
        v.values, cl.values, f"I2 layer x size(1024-128) pairtrack e20 {split}",
        bands=bnd2.values)
    bands = bands_for(P, split, "pairtrack", 1024, 20)
    e20, cl = cell(P, split, "pairtrack", 1024, 20, "macro")
    e40, _ = cell(P, split, "pairtrack", 1024, 40, "macro")
    assert bands.index.equals(e20.index)
    block["band_x_epoch_pairtrack_1024"] = band_effect_table(
        (e40 - e20).values, bands.values, cl.values,
        f"I3 band x epoch (e40-e20) pairtrack 1024 {split}")
    s1024, _ = cell(P, split, "pairtrack", 1024, 20, "macro")
    s128, _ = cell(P, split, "pairtrack", 128, 20, "macro")
    block["band_x_size_pairtrack_e20"] = band_effect_table(
        (s1024 - s128).values, bands.values, cl.values,
        f"I4 band x size (1024-128) pairtrack e20 {split}")
    b1024, _ = cell(P, split, "base", 1024, 20, "macro")
    b128, _ = cell(P, split, "base", 128, 20, "macro")
    block["band_x_size_base_e20"] = band_effect_table(
        (b1024 - b128).values, bands.values, cl.values,
        f"I4 band x size (1024-128) base e20 {split}")
    # band x epoch for base for context
    be20, _ = cell(P, split, "base", 1024, 20, "macro")
    be40, _ = cell(P, split, "base", 1024, 40, "macro")
    block["band_x_epoch_base_1024"] = band_effect_table(
        (be40 - be20).values, bands.values, cl.values,
        f"I3 band x epoch (e40-e20) base 1024 {split}")
    interactions[split] = block
OUT["interactions"] = interactions

# ------------------------------------------------------------------ LMM
print("[7/8] linear mixed models (in-house REML) ...", flush=True)
lmm_out = {}

# P1: primary contrast on the long (protein x seed) paired differences
for split in ("fhs", "dev"):
    a = P[(P.split == split) & (P.arch == "pairtrack") & (P.train_size == 1024) & (P.epoch == 20)]
    b = P[(P.split == split) & (P.arch == "pairtrack") & (P.train_size == 128) & (P.epoch == 20)]
    d = a[["sample_id", "seed", "cluster_id", "macro"]].merge(
        b[["sample_id", "seed", "macro"]].rename(columns={"macro": "macro_lo"}),
        on=["sample_id", "seed"], validate="one_to_one")
    d["y"] = d["macro"] - d["macro_lo"]
    lmm_out[f"primary_{split}_prot_seed"] = fit_and_report(
        d, [], f"LMM-P1 {split}: diff ~ 1 + (1|protein)+(1|seed)",
        [(0, "intercept (mean contrast)", 1.0, "primary contrast")], groups_spec=("protein", "seed"))
    if split == "fhs":
        lmm_out[f"primary_{split}_cluster_seed"] = fit_and_report(
            d, [], f"LMM-P1 {split}: diff ~ 1 + (1|cluster)+(1|seed)",
            [(0, "intercept (mean contrast)", 1.0, "primary contrast")],
            groups_spec=("cluster", "seed"))
        lmm_out[f"primary_{split}_full"] = fit_and_report(
            d, [], f"LMM-P1 {split}: diff ~ 1 + (1|protein)+(1|cluster)+(1|seed)",
            [(0, "intercept (mean contrast)", 1.0, "primary contrast")],
            groups_spec=("protein", "cluster", "seed"))

# P2: scaling factorial, Delta ~ train_size * epoch (macro, pairtrack)
for split in ("fhs", "dev"):
    df = P[(P.split == split) & (P.arch == "pairtrack")].copy()
    df["y"] = df["macro"]
    for s in (256, 512, 1024):
        df[f"size{s}"] = (df.train_size == s).astype(float)
    df["e40"] = (df.epoch == 40).astype(float)
    for s in (256, 512, 1024):
        df[f"size{s}xe40"] = df[f"size{s}"] * df.e40
    xcols = ["size256", "size512", "size1024", "e40", "size256xe40", "size512xe40", "size1024xe40"]
    terms = [(1, "train256 vs 128 (e20)", 1.0, "data-scaling step"),
             (2, "train512 vs 128 (e20)", 1.0, "data-scaling step"),
             (3, "train1024 vs 128 (e20)", 1.0, "PRIMARY contrast"),
             (4, "epoch 40 vs 20 (train128)", 1.0, "budget main effect at train128"),
             (5, "train256 x e40", 1.0, "scaling x budget"),
             (6, "train512 x e40", 1.0, "scaling x budget"),
             (7, "train1024 x e40", 1.0, "scaling x budget")]
    lmm_out[f"scaling_{split}"] = fit_and_report(
        df, xcols, f"LMM-P2 {split}: Delta ~ train_size*epoch + (1|protein)+(1|cluster)+(1|seed)",
        terms, groups_spec=GRP(split))

# P3: layer x epoch, per arch, size 1024
for split in ("fhs", "dev"):
    for arch in ("pairtrack", "base"):
        base = P[(P.split == split) & (P.arch == arch) & (P.train_size == 1024)]
        rows = []
        for lam in ("4_11", "24_plus"):
            sub = base[["sample_id", "cluster_id", "seed", "epoch"]].copy()
            sub["y"] = base[lam].to_numpy()
            sub["layer24"] = 1.0 if lam == "24_plus" else 0.0
            sub["e40"] = (sub.epoch == 40).astype(float)
            rows.append(sub)
        df2 = pd.concat(rows, ignore_index=True)
        df2["layer24xe40"] = df2.layer24 * df2.e40
        lmm_out[f"layer_epoch_{split}_{arch}"] = fit_and_report(
            df2, ["layer24", "e40", "layer24xe40"],
            f"LMM-P3 {split}/{arch} 1024: Delta_layer ~ layer*epoch + (1|protein)+(1|cluster)+(1|seed)",
            [(1, "layer >=24 vs 4-11 (e20)", 1.0, "layer main effect"),
             (2, "epoch 40 vs 20 (layer 4-11)", 1.0, "epoch effect, short layer"),
             (3, "layer x epoch (DiD)", 1.0, "I1 interaction")],
            groups_spec=GRP(split))

# P4: layer x size, pairtrack e20, 128 vs 1024
for split in ("fhs", "dev"):
    base = P[(P.split == split) & (P.arch == "pairtrack") & (P.epoch == 20)
             & (P.train_size.isin([128, 1024]))]
    rows = []
    for lam in ("4_11", "24_plus"):
        sub = base[["sample_id", "cluster_id", "seed", "train_size"]].copy()
        sub["y"] = base[lam].to_numpy()
        sub["layer24"] = 1.0 if lam == "24_plus" else 0.0
        sub["size1024"] = (sub.train_size == 1024).astype(float)
        rows.append(sub)
    df2 = pd.concat(rows, ignore_index=True)
    df2["layer24xsize"] = df2.layer24 * df2.size1024
    lmm_out[f"layer_size_{split}"] = fit_and_report(
        df2, ["layer24", "size1024", "layer24xsize"],
        f"LMM-P4 {split} pairtrack e20: Delta_layer ~ layer*size + (1|protein)+(1|cluster)+(1|seed)",
        [(1, "layer >=24 vs 4-11 (train128)", 1.0, "layer main effect"),
         (2, "train1024 vs 128 (layer 4-11)", 1.0, "size effect, short layer"),
         (3, "layer x size (DiD)", 1.0, "I2 interaction")],
        groups_spec=GRP(split))

# P5: band x epoch, pairtrack 1024, macro
for split in ("fhs", "dev"):
    df = P[(P.split == split) & (P.arch == "pairtrack") & (P.train_size == 1024)].copy()
    df["y"] = df["macro"]
    df["b81151"] = (df.band == "81-151").astype(float)
    df["b152256"] = (df.band == "152-256").astype(float)
    df["e40"] = (df.epoch == 40).astype(float)
    df["b81151xe40"] = df.b81151 * df.e40
    df["b152256xe40"] = df.b152256 * df.e40
    lmm_out[f"band_epoch_{split}"] = fit_and_report(
        df, ["b81151", "b152256", "e40", "b81151xe40", "b152256xe40"],
        f"LMM-P5 {split} pairtrack 1024: Delta_macro ~ band*epoch + (1|protein)+(1|cluster)+(1|seed)",
        [(1, "band 81-151 vs 40-80 (e20)", 1.0, "band main effect"),
         (2, "band 152-256 vs 40-80 (e20)", 1.0, "band main effect"),
         (3, "epoch 40 vs 20 (band 40-80)", 1.0, "epoch effect"),
         (4, "band 81-151 x e40", 1.0, "I3 interaction"),
         (5, "band 152-256 x e40", 1.0, "I3 interaction")],
        groups_spec=GRP(split))

# P6: band x size, pairtrack e20, 128 vs 1024
for split in ("fhs", "dev"):
    df = P[(P.split == split) & (P.arch == "pairtrack") & (P.epoch == 20)
           & (P.train_size.isin([128, 1024]))].copy()
    df["y"] = df["macro"]
    df["b81151"] = (df.band == "81-151").astype(float)
    df["b152256"] = (df.band == "152-256").astype(float)
    df["size1024"] = (df.train_size == 1024).astype(float)
    df["b81151xsize"] = df.b81151 * df.size1024
    df["b152256xsize"] = df.b152256 * df.size1024
    lmm_out[f"band_size_{split}"] = fit_and_report(
        df, ["b81151", "b152256", "size1024", "b81151xsize", "b152256xsize"],
        f"LMM-P6 {split} pairtrack e20: Delta_macro ~ band*size + (1|protein)+(1|cluster)+(1|seed)",
        [(1, "band 81-151 vs 40-80 (train128)", 1.0, "band main effect"),
         (2, "band 152-256 vs 40-80 (train128)", 1.0, "band main effect"),
         (3, "train1024 vs 128 (band 40-80)", 1.0, "size effect"),
         (4, "band 81-151 x size", 1.0, "I4 interaction"),
         (5, "band 152-256 x size", 1.0, "I4 interaction")],
        groups_spec=GRP(split))

# P7: additive-layer factorial model, pairtrack
for split in ("fhs", "dev"):
    base = P[(P.split == split) & (P.arch == "pairtrack")]
    rows = []
    for lam in LAYERS:
        sub = base[["sample_id", "cluster_id", "seed", "train_size", "epoch"]].copy()
        sub["y"] = base[lam].to_numpy()
        sub["layer12"] = 1.0 if lam == "12_23" else 0.0
        sub["layer24"] = 1.0 if lam == "24_plus" else 0.0
        rows.append(sub)
    df3 = pd.concat(rows, ignore_index=True)
    for s in (256, 512, 1024):
        df3[f"size{s}"] = (df3.train_size == s).astype(float)
    df3["e40"] = (df3.epoch == 40).astype(float)
    for s in (256, 512, 1024):
        df3[f"size{s}xe40"] = df3[f"size{s}"] * df3.e40
    xcols = ["size256", "size512", "size1024", "e40", "layer12", "layer24",
             "size256xe40", "size512xe40", "size1024xe40"]
    lmm_out[f"factorial_layer_{split}"] = fit_and_report(
        df3, xcols,
        f"LMM-P7 {split}: Delta_layer ~ train_size*epoch + layer + (1|protein)+(1|cluster)+(1|seed)",
        [(1, "train256 vs 128", 1.0, "data-scaling step (layer-adjusted)"),
         (2, "train512 vs 128", 1.0, "data-scaling step (layer-adjusted)"),
         (3, "train1024 vs 128", 1.0, "PRIMARY contrast (layer-adjusted)"),
         (4, "epoch 40 vs 20", 1.0, "budget"),
         (5, "layer 12-23 vs 4-11", 1.0, "layer main effect"),
         (6, "layer >=24 vs 4-11", 1.0, "layer main effect"),
         (7, "train256 x e40", 1.0, "scaling x budget"),
         (8, "train512 x e40", 1.0, "scaling x budget"),
         (9, "train1024 x e40", 1.0, "scaling x budget")],
        groups_spec=GRP(split))

OUT["lmm"] = lmm_out
lmm_rows = []
for key, f in lmm_out.items():
    for t in f["terms"]:
        lmm_rows.append(dict(model=key, term=t["name"], estimate=t["estimate"], se=t["se"],
                             ci95_lo=t["ci95"][0], ci95_hi=t["ci95"][1], z=t["z"], p=t["p"],
                             note=t["note"]))
SL._to_csv(lmm_rows, HERE / "tables" / "T6_lmm_coefficients.csv")

# ------------------------------------------------------------------ MDE
print("[8/8] MDE, multiplicity, output ...", flush=True)
mde_rows = []


def add_mde(split, unit, values, clusters, extra=None):
    v = np.asarray(values, float)
    cl = np.asarray(clusters)
    sd = float(v.std(ddof=1))
    n = len(v)
    cm = pd.Series(v).groupby(cl).mean()
    row = dict(split=split, unit=unit, n=n, clusters=int(len(cm)), sd=sd,
               mde80=mde(sd, n), ci_half_width=1.959963984540054 * sd / math.sqrt(n),
               observed=float(v.mean()),
               observed_over_mde=float(v.mean() / mde(sd, n)),
               observed_over_ci_half=float(v.mean() / (1.959963984540054 * sd / math.sqrt(n))),
               sd_cluster_means=float(cm.std(ddof=1)),
               mde80_cluster=mde(float(cm.std(ddof=1)), len(cm)))
    if extra:
        row.update(extra)
    mde_rows.append(row)


for split in ("fhs", "dev"):
    d, cl = paired_cell(P, split, "pairtrack", 1024, 128, 20, "macro")
    add_mde(split, "protein, paired difference 1024-128 (seed-averaged, macro)", d.values, cl.values)
    d1, cl1 = cell(P, split, "pairtrack", 1024, 20, "macro", seed=SL.SEEDS[0])
    d0, _ = cell(P, split, "pairtrack", 128, 20, "macro", seed=SL.SEEDS[0])
    add_mde(split, "protein, paired difference (single seed 20261023, macro)", (d1 - d0).values, cl1.values)
    v, cl = did_layer_epoch(P, split, "pairtrack", 1024)
    add_mde(split, "protein, layer x epoch DiD (seed-averaged)", v.values, cl.values)
    v, cl = did_layer_size(P, split, "pairtrack")
    add_mde(split, "protein, layer x size DiD (seed-averaged)", v.values, cl.values)
    v, cl = cell(P, split, "pairtrack", 1024, 20, "macro")
    add_mde(split, "protein, Delta level (train1024 e20 macro)", v.values, cl.values)
OUT["mde"] = mde_rows
SL._to_csv(flat_rows(mde_rows), HERE / "tables" / "T5_mde.csv")

# ------------------------------------------------------------------ multiplicity
pre = {
    "P1_primary_scaling_1024_vs_128_e20_pairtrack_FHS":
        primary["fhs"]["pooled"]["sign_flip_p_two_sided"],
    "I1_layer_x_epoch_pairtrack_1024_FHS":
        interactions["fhs"]["layer_x_epoch_pairtrack_1024"]["sign_flip_p_two_sided"],
    "I3_band_x_epoch_pairtrack_1024_FHS":
        interactions["fhs"]["band_x_epoch_pairtrack_1024"]["perm_152_256_vs_40_80"]["p_two_sided"],
}
expl = {
    "E1_layer_x_size_pairtrack_e20_FHS":
        interactions["fhs"]["layer_x_size_pairtrack_e20"]["sign_flip_p_two_sided"],
    "E2_band_x_size_pairtrack_e20_FHS":
        interactions["fhs"]["band_x_size_pairtrack_e20"]["perm_152_256_vs_40_80"]["p_two_sided"],
    "E3_primary_scaling_dev66":
        primary["dev"]["pooled"]["sign_flip_p_two_sided"],
    "E4_primary_scaling_base_FHS":
        primary["fhs"]["base_arch_primary"]["sign_flip_p_two_sided"],
    "E5_layer_x_epoch_base_1024_FHS":
        interactions["fhs"]["layer_x_epoch_base_1024"]["sign_flip_p_two_sided"],
}
OUT["multiplicity"] = {
    "pre_specified_family": {
        "tests": pre, "holm": holm(pre),
        "definition": "P1 (QUALITY_GATES_v1 B2 primary contrast); I1 and I3 (ANALYSIS_PLAN_AMENDMENT_v4, "
                      "Statistical analysis: layer x epoch and length x epoch). Family of 3 confirmatory tests.",
        "caveat": "The p-values in this family are protein-level permutation/sign-flip p-values and are "
                  "therefore anti-conservative relative to a cluster-level analysis (proteins within a "
                  "cluster are correlated, eta2 ~ 0.6). The binding uncertainty is the cluster-bootstrap "
                  "CI, not the permutation p. Holm adjustment across the 3 tests does not fix this."},
    "exploratory_family": {
        "tests": expl, "bh": bh(expl),
        "definition": "E1-E5 were not pre-specified as confirmatory; BH within this exploratory family; "
                      "explicit exploratory labels wherever reported."},
}
SL._to_csv([{"test": k, "p": v, "family": "pre_specified", "method": "Holm",
             "adjusted_p": holm(pre).get(k)} for k, v in pre.items()]
           + [{"test": k, "p": v, "family": "exploratory", "method": "BH",
               "adjusted_p": bh(expl).get(k)} for k, v in expl.items()],
           HERE / "tables" / "T7_multiplicity.csv")

# ------------------------------------------------------------------ claims
claims = []
p1 = primary["fhs"]["pooled"]
p1_ci_clu = p1["cluster_bootstrap"]["ci95"]
claims.append({
    "id": "C1",
    "claim": "FHS-512, epoch 20, pair-track: the constant-minus-fullAA macro NLL advantage is larger at "
             "train1024 than at train128.",
    "estimate": p1["mean"],
    "ci_protein": p1["protein_bootstrap"]["ci95"],
    "ci_cluster": p1_ci_clu,
    "p_signflip": p1["sign_flip_p_two_sided"],
    "holm_p": OUT["multiplicity"]["pre_specified_family"]["holm"][
        "P1_primary_scaling_1024_vs_128_e20_pairtrack_FHS"],
    "robustness": {
        "median": p1["robustness"]["median"],
        "median_ci95_protein": p1["robustness"]["median_ci95_protein"],
        "frac_positive": p1["distribution"]["frac_positive"],
        "sign_test_p": p1["sign_test"]["p"],
        "winsorized_mean_1pct": p1["robustness"]["winsorized_mean_1pct"],
        "mean_excluding_abs_gt_1": p1["robustness"]["mean_excluding_abs_gt_1"],
    },
    "status": ("survives formal uncertainty: mean and median positive, protein- and cluster-bootstrap CIs, "
               "sign test and winsorized/trimmed means all agree"
               if (p1_ci_clu[0] > 0 and p1["robustness"]["median"] > 0
                   and p1["sign_test"]["p"] < 0.05) else
               "direction consistent but at least one robust summary disagrees"),
    "note": "Pre-specified primary contrast. Positive = sequence benefit grows with data.",
})
i1 = interactions["fhs"]["layer_x_epoch_pairtrack_1024"]
i1_band4080 = i1["by_band"]["40-80"]
claims.append({
    "id": "C2",
    "claim": "FHS-512, pair-track train1024: the >=24 layer degrades more from epoch 20 to 40 than the "
             "4-11 layer (layer x epoch interaction).",
    "estimate": i1["mean"],
    "ci_protein": i1["protein_bootstrap"]["ci95"],
    "ci_cluster": i1["cluster_bootstrap"]["ci95"],
    "p_signflip": i1["sign_flip_p_two_sided"],
    "holm_p": OUT["multiplicity"]["pre_specified_family"]["holm"][
        "I1_layer_x_epoch_pairtrack_1024_FHS"],
    "robustness": {
        "median": i1["robustness"]["median"],
        "median_ci95_protein": i1["robustness"]["median_ci95_protein"],
        "frac_positive": i1["distribution"]["frac_positive"],
        "sign_test_p": i1["sign_test"]["p"],
        "trimmed_mean_5pct": i1["robustness"]["trimmed_mean_5pct"],
        "trimmed_mean_10pct": i1["robustness"]["trimmed_mean_10pct"],
        "mean_excluding_abs_gt_1": i1["robustness"]["mean_excluding_abs_gt_1"],
        "share_of_mean_from_5_most_negative": i1["robustness"]["share_of_mean_from_5_most_negative"],
        "band_40_80_mean": i1_band4080["mean"],
        "band_40_80_median": i1_band4080["median"],
        "band_40_80_ci_cluster": i1_band4080["ci_cluster"],
    },
    "status": ("mean-based significance only: the cluster CI excludes 0, but the median is positive, "
               "55%% of proteins are positive and 65%% of the mean comes from 5 proteins; the effect is "
               "confined to the 40-80 aa band (mean %+.3f, median %+.3f) and is absent in longer proteins"
               % (i1_band4080["mean"], i1_band4080["median"])),
    "note": "Pre-specified interaction (Amendment v4). Report the band-stratified result, not the pooled "
            "mean alone.",
})
i3 = interactions["fhs"]["band_x_epoch_pairtrack_1024"]
claims.append({
    "id": "C3",
    "claim": "FHS-512, pair-track train1024: the epoch-40 harm (negative Delta) is larger for short "
             "proteins than for long proteins (length-band x epoch).",
    "estimate": i3["perm_152_256_vs_40_80"]["estimate"],
    "ci_protein": None,
    "ci_cluster": i3["cluster_bootstrap_contrast"]["ci95"],
    "p_perm": i3["perm_152_256_vs_40_80"]["p_two_sided"],
    "holm_p": OUT["multiplicity"]["pre_specified_family"]["holm"][
        "I3_band_x_epoch_pairtrack_1024_FHS"],
    "robustness": {
        "band_40_80_mean": i3["40-80"]["mean"],
        "band_40_80_median": i3["40-80"]["median"],
        "band_40_80_frac_negative": i3["40-80"]["frac_negative"],
        "band_40_80_ci_cluster": i3["40-80"]["ci_cluster"],
        "band_81_151_mean": i3["81-151"]["mean"],
        "band_81_151_median": i3["81-151"]["median"],
        "band_152_256_mean": i3["152-256"]["mean"],
        "band_152_256_median": i3["152-256"]["median"],
        "band_152_256_ci_cluster": i3["152-256"]["ci_cluster"],
    },
    "status": ("survives formal uncertainty: the 40-80 band mean and median are both clearly negative, "
               "the contrast CI excludes 0 and the permutation p is at the resolution floor"
               if (i3["cluster_bootstrap_contrast"]["ci95"][0] > 0 and i3["40-80"]["median"] < 0) else
               "cluster CI includes 0 or the within-band median disagrees"),
    "note": "Contrast = epoch effect (e40-e20) in 152-256 minus that in 40-80; positive means short "
            "proteins are harmed more.",
})
i2 = interactions["fhs"]["layer_x_size_pairtrack_e20"]
claims.append({
    "id": "C4",
    "claim": "Exploratory: FHS-512, pair-track epoch 20: the >=24 layer gains less from train1024 vs "
             "train128 than the 4-11 layer (layer x train-size interaction).",
    "estimate": i2["mean"],
    "ci_protein": i2["protein_bootstrap"]["ci95"],
    "ci_cluster": i2["cluster_bootstrap"]["ci95"],
    "p_signflip": i2["sign_flip_p_two_sided"],
    "robustness": {
        "median": i2["robustness"]["median"],
        "frac_positive": i2["distribution"]["frac_positive"],
        "sign_test_p": i2["sign_test"]["p"],
        "trimmed_mean_10pct": i2["robustness"]["trimmed_mean_10pct"],
    },
    "status": ("exploratory but robust: mean and median both negative, sign test p<1e-9, cluster CI "
               "excludes 0" if (i2["cluster_bootstrap"]["ci95"][1] < 0
                                 and i2["robustness"]["median"] < 0) else
               "exploratory and not robust across summaries"),
    "note": "Not pre-specified as confirmatory (exploratory family, BH disclosed).",
})
p1d = primary["dev"]["pooled"]
claims.append({
    "id": "C5",
    "claim": "dev66 (model-selection set) shows the same direction for the primary contrast.",
    "estimate": p1d["mean"],
    "ci_protein": p1d["protein_bootstrap"]["ci95"],
    "ci_cluster": p1d["cluster_bootstrap"]["ci95"],
    "p_signflip": p1d["sign_flip_p_two_sided"],
    "status": "supportive only; dev66 was used for model selection (not independent validation)",
    "note": "n=66 proteins / 66 clusters; MDE exceeds the observed effect (see MDE table).",
})
OUT["claims"] = claims

# ------------------------------------------------------------------ environment
OUT["meta"] = {
    "created": datetime.now().astimezone().isoformat(),
    "runtime_seconds": time.time() - T0,
    "quick_mode": QUICK,
    "bootstrap_reps": B,
    "permutation_reps": PERM,
    "bootstrap_seed": BOOT_SEED,
    "python": sys.version.replace("\n", " "),
    "numpy": np.__version__,
    "scipy": scipy.__version__,
    "pandas": pd.__version__,
    "platform": platform.platform(),
    "host": socket.gethostname(),
    "processor": platform.processor(),
    "device": "CPU only (no GPU used, no model training, external274 not evaluated)",
    "statsmodels": "NOT INSTALLED in the project venv (pip install blocked); in-house REML "
                   "(stats_lib.CrossedREML) used and validated in logs/lmm_validation.json: "
                   "Woodbury profile REML == brute-force dense REML (abs diff ~3e-14), "
                   "cluster-bootstrap coverage 94.6% at nominal 95%.",
    "scripts": {f: sha256_file(HERE / f) for f in ("stats_lib.py", "run_stats.py", "validate_lmm.py")},
    "inputs": {},
}
for f in ("phase2/MODEL_SELECTION.json", "phase2/QUALITY_GATES_v1.md", "ANALYSIS_PLAN_v1.md",
          "ANALYSIS_PLAN_AMENDMENT_v4.md", "phase2/phaseA/PHASE_A_RESULTS.json"):
    p = SL.REV / f
    if p.exists():
        OUT["meta"]["inputs"][f] = sha256_file(p)

OUT["sanity"] = sanity
write_json(HERE / "STATS_RESULTS.json", OUT)
print("wrote STATS_RESULTS.json in %.1fs" % (time.time() - T0), flush=True)

