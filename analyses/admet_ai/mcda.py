"""Four MCDA methods and tie-aware consensus; no file I/O or model calls.

Inputs are dimensionless benefit utilities (higher is preferred). Raw values,
feature directions and biological meaning remain the responsibility of ingest.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata

METHODS = ("weighted_sum", "topsis", "vikor", "promethee_ii")


def weights_checked(weights, count):
    w = np.asarray(weights, dtype=float)
    if w.shape != (count,) or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
        raise ValueError("Weights must be finite, nonnegative, and sum to >0")
    return w / w.sum()


def matrix_checked(matrix):
    u = np.asarray(matrix, dtype=float)
    if u.ndim != 2 or u.shape[1] == 0 or not np.isfinite(u).all():
        raise ValueError("A finite candidate-by-feature matrix is required; no imputation")
    if (u < -1e-12).any() or (u > 1 + 1e-12).any():
        raise ValueError("Expected benefit utilities in [0,1]")
    return np.clip(u, 0, 1)


def tied_ranks(scores, higher=True, method="average", tolerance=1e-12):
    s = np.asarray(scores, dtype=float)
    if not np.isfinite(s).all() or s.ndim != 1:
        raise ValueError("Scores must be a finite vector")
    if len(s) == 0:
        return np.array([], dtype=float)
    # Numerical tolerance only; it is not a biological equivalence threshold.
    rounded = np.rint(s / tolerance) * tolerance
    return rankdata(-rounded if higher else rounded, method=method)


def top_k_membership(ranks, k):
    """Fractionally allocate a cutoff tie, rather than choose IDs arbitrarily."""
    ranks = np.asarray(ranks, dtype=float)
    if k < 1:
        raise ValueError("k must be positive")
    out = np.zeros(len(ranks), dtype=float)
    for value in np.unique(ranks):
        same = ranks == value
        better = int((ranks < value).sum())
        out[same] = np.clip((min(k, len(ranks)) - better) / same.sum(), 0, 1)
    return out


def pareto_layers(utilities):
    u = matrix_checked(utilities)
    dominates = (u[:, None] >= u[None, :]).all(axis=2) & (u[:, None] > u[None, :]).any(axis=2)
    remaining = np.ones(len(u), dtype=bool)
    layers = np.zeros(len(u), dtype=int)
    layer = 1
    while remaining.any():
        ids = np.flatnonzero(remaining)
        front = ids[~dominates[np.ix_(ids, ids)].any(axis=0)]
        layers[front], remaining[front] = layer, False
        layer += 1
    return layers


def run_methods(utilities, weights, v=.5, q=.05, p=.2, tolerance=1e-12):
    """Conventional method internals, applied to an explicit utility matrix.

    TOPSIS: vector normalization, observed ideal/nadir. VIKOR: range-normalized
    regret, including degenerate components. PROMETHEE II: linear preference
    with indifference q, full preference p, and net preference flow.
    """
    u = matrix_checked(utilities)
    w = weights_checked(weights, u.shape[1])
    if not (0 <= v <= 1 and 0 <= q < p <= 1):
        raise ValueError("Require v in [0,1] and 0 <= q < p <= 1")
    n = len(u)
    if n == 0:
        return {"scores": {m: [] for m in METHODS}, "ranks": {m: [] for m in METHODS},
                "vikor_diagnostics": {"status": "no eligible candidates"}}
    weighted_sum = u @ w
    norm = np.linalg.norm(u, axis=0)
    weighted = np.divide(u, norm, out=np.zeros_like(u), where=norm > 0) * w
    ideal, nadir = weighted.max(axis=0), weighted.min(axis=0)
    to_ideal = np.linalg.norm(weighted - ideal, axis=1)
    to_nadir = np.linalg.norm(weighted - nadir, axis=1)
    topsis = np.divide(to_nadir, to_ideal + to_nadir,
                       out=np.full(n, .5), where=to_ideal + to_nadir > 0)
    high, low = u.max(axis=0), u.min(axis=0)
    gaps = np.divide(high - u, high - low, out=np.zeros_like(u), where=high - low > 0)
    weighted_gaps = gaps * w
    s, r = weighted_gaps.sum(axis=1), weighted_gaps.max(axis=1)
    s_range, r_range = np.ptp(s), np.ptp(r)
    sn = (s - s.min()) / s_range if s_range > tolerance else np.zeros(n)
    rn = (r - r.min()) / r_range if r_range > tolerance else np.zeros(n)
    vikor = v * sn + (1 - v) * rn
    # Preserve cross-criterion differences; only a positive benefit difference
    # contributes to a directional pairwise preference.
    differences = u[:, None, :] - u[None, :, :]
    preferences = np.clip((differences - q) / (p - q), 0, 1) @ w
    np.fill_diagonal(preferences, 0)
    promethee = (preferences.sum(axis=1) - preferences.sum(axis=0)) / (n - 1) if n > 1 else np.zeros(1)
    scores = dict(zip(METHODS, (weighted_sum, topsis, vikor, promethee)))
    ranks = {m: tied_ranks(a, higher=m != "vikor", tolerance=tolerance).tolist()
             for m, a in scores.items()}
    order = np.argsort(vikor, kind="stable")
    advantage = bool(n == 1 or vikor[order[1]] - vikor[order[0]] >= 1 / (n - 1) - tolerance)
    first = np.flatnonzero(np.isclose(vikor, vikor.min(), atol=tolerance, rtol=0))
    stable = bool(any(s[i] <= s.min() + tolerance or r[i] <= r.min() + tolerance for i in first))
    if n == 1:
        compromise = [0]
    elif advantage and stable:
        compromise = first.tolist()
    elif not advantage:
        compromise = np.flatnonzero(vikor - vikor.min() < 1 / (n - 1) + tolerance).tolist()
    else:
        # No arbitrary ID choice at the first/second score boundary.
        compromise = np.flatnonzero(vikor <= vikor[order[1]] + tolerance).tolist()
    return {
        "scores": {m: a.tolist() for m, a in scores.items()}, "ranks": ranks,
        "vikor_diagnostics": {"S": s.tolist(), "R": r.tolist(), "acceptable_advantage": advantage,
                              "acceptable_stability": stable, "compromise_indices": compromise,
                              "note": "Q gives an ordering; a uniquely justified compromise winner additionally requires the reported conditions."}}


def consensus(method_ranks, method_weights, tolerance=1e-12):
    if set(method_ranks) != set(METHODS) or set(method_weights) != set(METHODS):
        raise ValueError("Consensus requires exactly the four declared methods")
    ranks = np.asarray([method_ranks[m] for m in METHODS], dtype=float)
    if ranks.ndim != 2 or not np.isfinite(ranks).all():
        raise ValueError("Invalid method ranks")
    n = ranks.shape[1]
    w = weights_checked([method_weights[m] for m in METHODS], len(METHODS))
    if n == 0:
        return {"score": [], "rank": [], "midrank": []}
    if ((ranks < 1) | (ranks > n)).any():
        raise ValueError("Method ranks outside eligible cohort")
    points = 1 - (ranks - 1) / (n - 1) if n > 1 else np.ones_like(ranks)
    score = w @ points
    return {"score": score.tolist(),
            "rank": tied_ranks(score, method="min", tolerance=tolerance).astype(int).tolist(),
            "midrank": tied_ranks(score, tolerance=tolerance).tolist()}


def evaluate(utilities, weights, method_weights, **kwargs):
    result = run_methods(utilities, weights, **kwargs)
    result["consensus"] = consensus(result["ranks"], method_weights, kwargs.get("tolerance", 1e-12))
    result["pareto_layer"] = pareto_layers(utilities).tolist()
    return result
