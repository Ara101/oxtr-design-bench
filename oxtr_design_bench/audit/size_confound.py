"""
The size confound: when two methods agree only because both read molecular size.

THE FAULT THIS EXISTS FOR. Predicted affinity and docking score can correlate
strongly over a shortlist, which looks like two independent methods corroborating
each other. In the project this bench learns from, that apparent agreement was
r = -0.76 over the docked candidates -- and molecular weight correlated with
docking at -0.81 and with the predicted affinity at +0.88 over the same set.
Partial out weight and the agreement fell to -0.17 (p = 0.48). A weight-stratified
follow-up, where the two were decorrelated by construction, found MW vs docking
r = -0.70 and no shared signal once size was removed: within-bin r = -0.19,
95% CI [-0.45, +0.11].

And that collinearity belonged to the SELECTION, not to the models: over the full
library the predicted affinity was uncorrelated with weight (r = -0.006). The top
of a ranking is simply a narrow slice where size, predicted affinity and docking
score happen to line up.

TWO CONSEQUENCES, BOTH ENFORCED HERE.

1. Any agreement or consensus claim must be reported with the size-partialled
   statistic beside it, or not reported. ``report()`` returns all three numbers
   together -- raw, partialled, and pooled from within size bins -- so quoting
   the flattering one alone takes deliberate effort.

2. To ask the question cleanly you need a sample where size and the property are
   decorrelated BY CONSTRUCTION. ``stratified_sample`` builds one: a factorial
   grid over size and the property. In its balanced mode every property level
   draws equally from every size stratum, which makes the decorrelation a
   property of the design rather than a hope -- and when the pool cannot support
   that, it says so instead of returning a collinear sample.

The within-bin estimate is the one that decides, but note what it is and is not.
Binning removes the BETWEEN-bin size effect; size still varies inside a bin, so
the residual linear effect is regressed out within each bin as well. Measured on
synthetic data where two methods were near-pure functions of size, binning alone
left r = -0.50 where the truth was zero -- which is why the within-bin partialling
is not optional. What could still survive is a size dependence that is nonlinear
inside a single narrow bin.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np


@dataclass
class CorrelationStat:
    r: float | None
    p: float | None
    n: int
    ci: tuple[float, float] | None = None
    note: str = ""

    def display(self) -> str:
        if self.r is None:
            return f"not estimable (n={self.n})"
        ci = f" 95% CI [{self.ci[0]:+.3f}, {self.ci[1]:+.3f}]" if self.ci else ""
        p = f" p={self.p:.4g}" if self.p is not None else ""
        return f"r={self.r:+.3f}{ci}{p} (n={self.n})"

    def as_dict(self) -> dict[str, Any]:
        return {"r": self.r, "p": self.p, "n": self.n,
                "ci_95": list(self.ci) if self.ci else None, "note": self.note}


@dataclass
class SizeConfoundReport:
    verdict: str = "NOT_RUN"
    size_vs_a: CorrelationStat | None = None
    size_vs_b: CorrelationStat | None = None
    raw: CorrelationStat | None = None
    partialled: CorrelationStat | None = None
    within_bin: CorrelationStat | None = None
    n_bins: int = 0
    labels: tuple[str, str, str] = ("a", "b", "size")
    messages: list[str] = field(default_factory=list)

    @property
    def consensus_claim_permitted(self) -> bool:
        """Whether a 'these two methods agree' claim is supportable.

        The within-bin estimate decides when it exists, because it removes the
        size effect both between bins and inside them. Falling back to the global
        partialled statistic is a linear-only correction and is labelled as such.
        """
        for stat in (self.within_bin, self.partialled):
            if stat is not None and stat.r is not None and stat.p is not None:
                return bool(stat.p < 0.05)
        return False

    def as_dict(self) -> dict[str, Any]:
        a, b, s = self.labels
        return {
            "check": "size_confound",
            "verdict": self.verdict,
            "labels": {"a": a, "b": b, "size": s},
            f"{s}_vs_{a}": self.size_vs_a.as_dict() if self.size_vs_a else None,
            f"{s}_vs_{b}": self.size_vs_b.as_dict() if self.size_vs_b else None,
            "raw": self.raw.as_dict() if self.raw else None,
            f"partialling_{s}": self.partialled.as_dict() if self.partialled else None,
            f"within_{s}_bins": self.within_bin.as_dict() if self.within_bin else None,
            "n_bins": self.n_bins,
            "consensus_claim_permitted": self.consensus_claim_permitted,
            "decides_the_verdict": (
                f"within_{s}_bins" if self.within_bin and self.within_bin.r is not None
                else f"partialling_{s}"),
            "messages": self.messages,
        }

    def summary(self) -> str:
        a, b, s = self.labels
        lines = [
            f"  {s} vs {a:<22s} {self.size_vs_a.display() if self.size_vs_a else '-'}",
            f"  {s} vs {b:<22s} {self.size_vs_b.display() if self.size_vs_b else '-'}",
            "",
            f"  {a} vs {b:<24s} {self.raw.display() if self.raw else '-'}",
            f"    controlling {s:<18s} "
            f"{self.partialled.display() if self.partialled else '-'}",
            f"    within {s} bins{'':<12s} "
            f"{self.within_bin.display() if self.within_bin else '-'}"
            + (f"  ({self.n_bins} bins)" if self.n_bins else ""),
        ]
        return "\n".join(lines)


# ---------------------------------------------------------------------------
def _pearson(x: np.ndarray, y: np.ndarray) -> CorrelationStat:
    n = int(len(x))
    if n < 3:
        return CorrelationStat(None, None, n, note="fewer than 3 points")
    if np.std(x) == 0 or np.std(y) == 0:
        return CorrelationStat(None, None, n, note="a variable is constant")
    try:
        from scipy import stats as st
        res = st.pearsonr(x, y)
        r, p = float(res.statistic), float(res.pvalue)
    except Exception:
        r = float(np.corrcoef(x, y)[0, 1])
        p = None
    ci = None
    if n > 3 and abs(r) < 1.0:
        z = np.arctanh(r)
        se = 1.0 / np.sqrt(n - 3)
        ci = (float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se)))
    return CorrelationStat(r, p, n, ci)


def partial_correlation(x: Sequence[float], y: Sequence[float],
                        z: Sequence[float]) -> CorrelationStat:
    """Correlation of x and y with the LINEAR effect of z removed.

    Linear only, which is the honest limitation: a nonlinear size dependence
    survives this correction. That is why the within-bin estimate is reported
    too, and why it is the one that decides.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    x, y, z = x[ok], y[ok], z[ok]
    if len(x) < 4 or np.std(z) == 0:
        return CorrelationStat(None, None, int(len(x)),
                               note="too few points, or the control is constant")
    rx = x - np.polyval(np.polyfit(z, x, 1), z)
    ry = y - np.polyval(np.polyfit(z, y, 1), z)
    stat = _pearson(rx, ry)
    stat.note = "linear partialling only; a nonlinear size effect would survive it"
    return stat


def within_bin_correlation(x: Sequence[float], y: Sequence[float],
                           bins: Sequence[Any], min_per_bin: int = 4,
                           size: Sequence[float] | None = None
                           ) -> tuple[CorrelationStat, int]:
    """Fisher-z pooled correlation computed WITHIN size bins.

    Binning alone is NOT enough, and getting this wrong is easy. Size still
    varies inside a bin, so for two methods that are near-pure functions of size
    the within-bin correlation stays high -- measured at r = -0.50 on synthetic
    data where the truth is zero, with five bins over a normal distribution.

    So when ``size`` is supplied, the residual LINEAR size effect is also
    partialled out INSIDE each bin before pooling. That removes the between-bin
    effect by construction and the within-bin effect by regression, and because
    each bin is narrow, a locally nonlinear size dependence is nearly linear
    there and comes out too. What would survive is a size effect that is
    nonlinear within a single narrow bin, which is a much stronger assumption
    than the global linear partialling this is reported beside.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    s = np.asarray(size, dtype=float) if size is not None else None
    b = np.asarray(bins)
    zs: list[float] = []
    ws: list[float] = []
    used = 0
    for level in np.unique(b[~_isnan(b)]):
        m = (b == level) & np.isfinite(x) & np.isfinite(y)
        if s is not None:
            m = m & np.isfinite(s)
        # Partialling inside the bin costs a degree of freedom, so it needs one
        # more point than a plain correlation does.
        need = min_per_bin + (1 if s is not None else 0)
        if m.sum() < need:
            continue
        xb, yb = x[m], y[m]
        df_used = 3
        if s is not None and np.std(s[m]) > 0:
            sb = s[m]
            xb = xb - np.polyval(np.polyfit(sb, xb, 1), sb)
            yb = yb - np.polyval(np.polyfit(sb, yb, 1), sb)
            df_used = 4
        if np.std(xb) == 0 or np.std(yb) == 0:
            continue
        r = float(np.corrcoef(xb, yb)[0, 1])
        r = min(max(r, -0.999), 0.999)
        zs.append(float(np.arctanh(r)))
        ws.append(float(m.sum() - df_used))
        used += 1
    if not zs:
        return CorrelationStat(
            None, None, 0,
            note=f"no bin reached {min_per_bin} usable points"), 0
    w = np.array(ws, dtype=float)
    z = float(np.average(zs, weights=w))
    se = float(1.0 / np.sqrt(max(w.sum(), 1.0)))
    r = float(np.tanh(z))
    ci = (float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se)))
    try:
        from scipy import stats as st
        p = float(2 * (1 - st.norm.cdf(abs(z / se))))
    except Exception:
        p = None
    note = ("pooled within size bins, with the residual linear size effect "
            "removed inside each bin" if size is not None
            else "pooled within size bins; size still varies inside a bin, so "
                 "pass `size` to remove the residual effect too")
    return CorrelationStat(r, p, int(w.sum() + used * 3), ci, note=note), used


def _isnan(arr: np.ndarray) -> np.ndarray:
    try:
        return np.isnan(arr.astype(float))
    except (TypeError, ValueError):
        return np.array([x is None for x in arr])


# ---------------------------------------------------------------------------
def report(a: Sequence[float], b: Sequence[float], size: Sequence[float],
           labels: tuple[str, str, str] = ("method_a", "method_b", "mw"),
           n_bins: int = 5, min_per_bin: int = 4) -> SizeConfoundReport:
    """All three statistics together: raw, size-partialled, and within-bin.

    Returned as one object on purpose. An agreement claim needs the partialled
    and within-bin numbers beside the raw one, so this function does not offer a
    way to get the raw correlation alone.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    s = np.asarray(size, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(s)
    a, b, s = a[ok], b[ok], s[ok]

    rep = SizeConfoundReport(labels=labels)
    if len(a) < 4:
        rep.messages.append(f"only {len(a)} complete observations; nothing estimable")
        return rep

    rep.size_vs_a = _pearson(s, a)
    rep.size_vs_b = _pearson(s, b)
    rep.raw = _pearson(a, b)
    rep.partialled = partial_correlation(a, b, s)

    edges = np.quantile(s, np.linspace(0, 1, n_bins + 1))
    bins = np.clip(np.digitize(s, edges[1:-1]), 0, n_bins - 1)
    rep.within_bin, rep.n_bins = within_bin_correlation(a, b, bins, min_per_bin,
                                                        size=s)

    la, lb, ls = labels
    strong = [n for n, st in ((la, rep.size_vs_a), (lb, rep.size_vs_b))
              if st and st.r is not None and abs(st.r) >= 0.5]
    if strong:
        rep.messages.append(
            f"{ls} correlates at |r| >= 0.5 with {', '.join(strong)}. Any apparent "
            f"agreement between {la} and {lb} may be both of them reading size.")

    if rep.consensus_claim_permitted:
        rep.verdict = "PASS"
        chosen = (rep.within_bin if rep.within_bin and rep.within_bin.r is not None
                  else rep.partialled)
        rep.messages.append(
            f"{la} and {lb} share signal beyond {ls} ({chosen.display()}). Consensus "
            f"between them carries information neither {ls} nor either method alone "
            f"provides -- report it WITH this statistic.")
    else:
        rep.verdict = "FAIL"
        rep.messages.append(
            f"{la} and {lb} share no detectable signal once {ls} is removed. "
            f"Consensus between them is therefore NOT independent evidence and must "
            f"not be reported as agreement.")
    if rep.within_bin and rep.within_bin.r is None:
        rep.messages.append(
            f"the within-{ls}-bin estimate could not be computed ({rep.within_bin.note}), "
            f"so the verdict rests on linear partialling alone. Widen the sample or "
            f"use stratified_sample() to build one that can answer this.")
    return rep


def stratified_sample(values: dict[str, Sequence[float]],
                      size_key: str,
                      property_key: str,
                      n_size_bins: int = 5,
                      n_property_bins: int = 4,
                      per_cell: int = 3,
                      seed: int = 42,
                      balanced: bool = True) -> dict[str, Any]:
    """Pick a sample in which size and the property are decorrelated by design.

    TWO MODES, AND THE DEFAULT IS THE ONE THAT KEEPS ITS PROMISE.

    ``balanced=True`` (default) builds a GLOBAL factorial grid: property bins are
    cut over the whole pool, and every property level draws the SAME number of
    molecules from every size stratum. Equal counts in every cell make size and
    property independent in the sample as a matter of arithmetic rather than of
    luck. The cost is that a property level no size stratum can fill is dropped,
    and if the pool is strongly collinear most levels are dropped -- which is
    the honest answer, because such a pool cannot be decorrelated by
    subsampling: the supports barely overlap.

    ``balanced=False`` cuts property quantiles WITHIN each size bin instead, so
    every size stratum spans its own property range. It keeps n much higher and
    reduces the collinearity, but does not remove it -- a low-size bin's top
    quantile can still sit below a high-size bin's bottom quantile.

    Either way the residual correlation of the chosen sample is measured and
    returned, so a sample that failed to decorrelate announces itself rather
    than being used.
    """
    size = np.asarray(values[size_key], dtype=float)
    prop = np.asarray(values[property_key], dtype=float)
    if len(size) != len(prop):
        raise ValueError("size and property arrays differ in length")
    ok = np.where(np.isfinite(size) & np.isfinite(prop))[0]
    if len(ok) < n_size_bins * n_property_bins:
        return {"indices": [], "counts": [], "residual_r": None,
                "n_selected": 0, "balanced": balanced,
                "dropped_property_levels": [],
                "message": (f"only {len(ok)} complete rows for a "
                            f"{n_size_bins}x{n_property_bins} grid; nothing sampled")}

    rng = np.random.default_rng(seed)
    s, p = size[ok], prop[ok]
    s_edges = np.quantile(s, np.linspace(0, 1, n_size_bins + 1))
    s_bin = np.clip(np.digitize(s, s_edges[1:-1]), 0, n_size_bins - 1)

    chosen: list[int] = []
    counts: list[list[int]] = []
    dropped_levels: list[int] = []

    if balanced:
        p_edges = np.quantile(p, np.linspace(0, 1, n_property_bins + 1))
        p_bin = np.clip(np.digitize(p, p_edges[1:-1]), 0, n_property_bins - 1)
        cells = {(sb, pb): np.where((s_bin == sb) & (p_bin == pb))[0]
                 for sb in range(n_size_bins) for pb in range(n_property_bins)}
        # One take count per property level: the emptiest size stratum at that
        # level decides it, so every level is represented equally across sizes
        # and the two factors come out independent by construction.
        take_per_level: dict[int, int] = {}
        for pb in range(n_property_bins):
            smallest = min(len(cells[(sb, pb)]) for sb in range(n_size_bins))
            take = int(min(per_cell, smallest))
            take_per_level[pb] = take
            if take == 0:
                dropped_levels.append(pb)
        for sb in range(n_size_bins):
            row: list[int] = []
            for pb in range(n_property_bins):
                cell = cells[(sb, pb)]
                take = take_per_level[pb]
                row.append(take)
                if take:
                    pick = rng.choice(len(cell), take, replace=False)
                    chosen.extend(int(ok[cell[i]]) for i in pick)
            counts.append(row)
    else:
        for sb in range(n_size_bins):
            m = np.where(s_bin == sb)[0]
            row = []
            if len(m) == 0:
                counts.append([0] * n_property_bins)
                continue
            p_local = np.quantile(p[m], np.linspace(0, 1, n_property_bins + 1))
            p_bin_local = np.clip(np.digitize(p[m], p_local[1:-1]),
                                  0, n_property_bins - 1)
            for pb in range(n_property_bins):
                cell = m[p_bin_local == pb]
                take = int(min(per_cell, len(cell)))
                row.append(take)
                if take:
                    pick = rng.choice(len(cell), take, replace=False)
                    chosen.extend(int(ok[cell[i]]) for i in pick)
            counts.append(row)

    chosen = sorted(set(chosen))
    residual = _pearson(size[chosen], prop[chosen]) if len(chosen) >= 4 else None

    out: dict[str, Any] = {
        "indices": chosen,
        "counts": counts,
        "n_selected": len(chosen),
        "balanced": balanced,
        "size_bin_edges": [round(float(e), 3) for e in s_edges],
        "dropped_property_levels": dropped_levels,
        "residual_r": residual.r if residual else None,
        "residual_p": residual.p if residual else None,
    }
    if not chosen:
        out["message"] = (
            f"nothing could be sampled: no {property_key} level is populated "
            f"across all {n_size_bins} {size_key} strata. The two are too "
            f"collinear in this pool to decorrelate by subsampling, because their "
            f"supports barely overlap. Acquire molecules that fill the empty "
            f"cells, or accept that this pool cannot answer the question.")
    elif dropped_levels:
        kept = n_property_bins - len(dropped_levels)
        out["message"] = (
            f"{len(dropped_levels)} of {n_property_bins} {property_key} levels "
            f"were dropped because no {size_key} stratum could fill them; the "
            f"sample is balanced over the {kept} that remain"
            + (f" (residual r={residual.r:+.3f})"
               if residual and residual.r is not None else "")
            + f". The dropped levels are a real restriction on what a result from "
              f"this sample can speak about.")
    elif residual and residual.r is not None and abs(residual.r) > 0.3:
        out["message"] = (
            f"the sample is still collinear (r={residual.r:+.3f}). Widen the grid, "
            f"raise per_cell, or use balanced=True; a within-bin analysis on this "
            f"sample would not settle the question.")
    else:
        out["message"] = (
            f"{size_key} and {property_key} are decorrelated in the sample"
            + (f" (r={residual.r:+.3f})"
               if residual and residual.r is not None else "")
            + "; a within-bin correlation here cannot be explained by size.")
    return out
