"""Scoring of the three arms as pre-specified in PROJECT.md Sections 2.3 to 2.7 and 3.

The frozen helpers (`normalize`, `fold_features`, `read_features`) are loaded from study/frozen/compare.py
without writing bytecode into that directory (it is checksummed). Folds are the frozen assignments in
baseline_predictions.csv, so a run on a subset of complete compounds keeps the frozen fold of each compound.
Nothing here is tuned: ridge alpha=1 (frozen), logistic C chosen only inside training folds.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[2]
FROZEN = ROOT / "study" / "frozen"
SEED = 20261202
C_GRID = (0.001, 0.01, 0.1, 1, 10, 100)
N_BOOT = 10_000


def load_frozen():
    old = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location("frozen_compare", FROZEN / "compare.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        sys.dont_write_bytecode = old
    return mod


def credit(y: np.ndarray, pred: np.ndarray) -> np.ndarray:
    return (1 + np.sign(y) * np.sign(pred)) / 2


def _design(blocks_train, blocks_test, normalize):
    a, b = [], []
    for tr, te in zip(blocks_train, blocks_test):
        t, v = normalize(tr, te)
        a.append(t)
        b.append(v)
    return np.column_stack(a), np.column_stack(b)


def _logistic_fit_predict(A, yb, groups, B):
    """C chosen by inner 5-fold GroupKFold accuracy on the training fold only; ties go to the smaller C."""
    n_groups = len(set(groups))
    k = min(5, n_groups)
    acc = {}
    for C in C_GRID:
        hits = 0
        for tr, va in GroupKFold(n_splits=k).split(A, yb, groups):
            if len(set(yb[tr])) < 2:
                pred = np.full(len(va), yb[tr][0])
            else:
                m = LogisticRegression(C=C, max_iter=5000).fit(A[tr], yb[tr])
                pred = m.predict(A[va])
            hits += int((pred == yb[va]).sum())
        acc[C] = hits / len(yb)
    best = max(acc.values())
    C = min(c for c, v in acc.items() if v == best)
    m = LogisticRegression(C=C, max_iter=5000).fit(A, yb)
    return m.decision_function(B), C


def predict_oof(arms: dict[str, list[np.ndarray]], y: np.ndarray, folds: np.ndarray, groups: np.ndarray, model: str = "ridge"):
    """Out-of-fold predictions per arm on the frozen folds. `arms` maps name -> list of feature blocks (each
    normalised separately, then concatenated). Returns (predictions dict, line_prior array, chosen C dict)."""
    normalize = load_frozen().normalize
    n = len(y)
    out = {k: np.zeros(n) for k in arms}
    prior = np.zeros(n)
    chosen = {k: {} for k in arms}
    for f in sorted(set(folds)):
        test = folds == f
        train = ~test
        prior[test] = np.sign(np.sign(y[train]).sum())
        for name, blocks in arms.items():
            A, B = _design([b[train] for b in blocks], [b[test] for b in blocks], normalize)
            if model == "ridge":
                out[name][test] = Ridge(alpha=1, solver="lsqr", tol=1e-8).fit(A, y[train]).predict(B)
            else:
                dec, C = _logistic_fit_predict(A, (y[train] > 0).astype(int), groups[train], B)
                out[name][test] = dec
                chosen[name][int(f)] = C
    return out, prior, chosen


def paired_bootstrap(diff: np.ndarray, groups: np.ndarray | None = None, n_boot: int = N_BOOT, seed: int = SEED):
    """Percentile 95% interval of the mean of `diff`, resampling drugs (or whole groups) with replacement."""
    rng = np.random.default_rng(seed)
    n = len(diff)
    if groups is None:
        idx = rng.integers(0, n, size=(n_boot, n))
        means = diff[idx].mean(axis=1)
    else:
        uniq = np.unique(groups)
        members = [np.where(groups == g)[0] for g in uniq]
        means = np.empty(n_boot)
        for b in range(n_boot):
            pick = rng.integers(0, len(uniq), size=len(uniq))
            sel = np.concatenate([members[i] for i in pick])
            means[b] = diff[sel].mean()
    lo, hi = np.percentile(means, [2.5, 97.5])
    return float(diff.mean()), float(lo), float(hi)


def trapezoid_feature(lfc: np.ndarray, doses: np.ndarray) -> np.ndarray:
    """lfc: (n_doses, 2 lines [PC3, VCaP], genes). Frozen definition (compare.read_features)."""
    z = np.log(doses)
    return np.trapezoid(lfc[:, 0, :] - lfc[:, 1, :], x=z, axis=0) / (z[-1] - z[0])


def row_correlations(rows: np.ndarray, ref: np.ndarray) -> dict[str, np.ndarray]:
    """Pearson and Spearman correlation across genes between each row of `rows` and the fixed vector `ref`.
    A constant row gives nan (reported, not replaced)."""
    from scipy.stats import rankdata

    def pearson(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        a = a - a.mean(axis=1, keepdims=True)
        b = b - b.mean()
        den = np.sqrt((a * a).sum(axis=1) * (b * b).sum())
        with np.errstate(invalid="ignore", divide="ignore"):
            return (a @ b) / den

    rows = np.asarray(rows, dtype=np.float64)
    ref = np.asarray(ref, dtype=np.float64)
    ranks = np.apply_along_axis(rankdata, 1, rows)
    return {"pearson": pearson(rows, ref), "spearman": pearson(ranks, rankdata(ref))}


def summarise_correlations(values: np.ndarray) -> dict:
    v = np.asarray(values, dtype=float)
    ok = v[np.isfinite(v)]
    q = np.quantile(ok, [0.25, 0.5, 0.75]) if len(ok) else [float("nan")] * 3
    return {"n": int(len(v)), "n_undefined": int(len(v) - len(ok)), "mean": float(ok.mean()) if len(ok) else None,
            "q25": float(q[0]), "median": float(q[1]), "q75": float(q[2]),
            "min": float(ok.min()) if len(ok) else None, "max": float(ok.max()) if len(ok) else None,
            "n_positive": int((ok > 0).sum())}


def per_line_features(x, gene_cols: list[str], inchi_keys: list[str]) -> np.ndarray:
    """Trapezoid-integrated LFC per compound and line (frozen integration, no PC3 minus VCaP): (n, 2 [PC-3, VCaP], genes)."""
    out = np.empty((len(inchi_keys), 2, len(gene_cols)))
    sub = x[x.inchi_key.isin(set(inchi_keys))]
    for li, label in enumerate(("PC-3", "VCaP")):
        part = sub[sub.cell_line == label]
        for i, ik in enumerate(inchi_keys):
            g = part[part.inchi_key == ik].sort_values("dose_uM")
            z = np.log(g["dose_uM"].to_numpy(float))
            out[i, li] = np.trapezoid(g[gene_cols].to_numpy(float), x=z, axis=0) / (z[-1] - z[0])
    return out
