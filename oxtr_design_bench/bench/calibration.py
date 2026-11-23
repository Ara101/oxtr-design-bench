"""
Calibration: does a 90% interval actually cover 90% of the measured values?

A shortlist needs two things from a predictor, and the second is usually missing.
Ranking tells you which molecules to look at. Calibration tells you how much to
believe each number -- and an uncalibrated interval is worse than no interval,
because it looks like a quantified uncertainty while being a decoration.

This module measures coverage at several nominal levels and reports the gap. An
interval that covers 60% of values at a nominal 90% is reported as such, not
widened and re-quoted.

It also measures the ABSTENTION RATE, which here is a headline result rather than
a footnote. A method that abstains on 90% of a set and is well calibrated on the
rest is honest and may be useful; a method that answers everything with
uncalibrated intervals is neither.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np

DEFAULT_LEVELS = (0.50, 0.80, 0.90, 0.95)

# How many standard errors a coverage gap may be before it stops being noise.
# Not 2.0: coverage is tested at four nominal levels at once, so a per-level
# |z| > 2 rule would flag a perfectly calibrated predictor about one time in
# five. 2.5 keeps the family-wise false-alarm rate near 5% across the four
# levels, which matters because this verdict is meant to be believed.
Z_TOLERANCE = 2.5


@dataclass
class CoverageAtLevel:
    nominal: float
    empirical: float | None
    n: int
    mean_width: float | None = None

    @property
    def gap(self) -> float | None:
        if self.empirical is None:
            return None
        return round(self.empirical - self.nominal, 4)

    @property
    def standard_error(self) -> float | None:
        """Sampling error of the coverage estimate itself.

        A coverage gap has to be judged against this. With 100 intervals at a
        nominal 50%, the standard error is 5 percentage points, so a 5-point gap
        is noise; with 10,000 it is 0.5 points, and the same gap is real. A fixed
        tolerance would call noise miscalibration on small sets and miss genuine
        miscalibration on large ones.
        """
        if self.empirical is None or self.n < 2:
            return None
        return float(np.sqrt(self.nominal * (1.0 - self.nominal) / self.n))

    @property
    def z(self) -> float | None:
        se, gap = self.standard_error, self.gap
        if se is None or gap is None or se == 0:
            return None
        return round(gap / se, 3)

    def as_dict(self) -> dict[str, Any]:
        return {"nominal": self.nominal, "empirical": self.empirical,
                "gap": self.gap, "standard_error": (
                    round(self.standard_error, 4)
                    if self.standard_error is not None else None),
                "z": self.z, "n": self.n,
                "mean_interval_width": self.mean_width}


@dataclass
class CalibrationReport:
    verdict: str = "NOT_RUN"
    coverage: list[CoverageAtLevel] = field(default_factory=list)
    n_total: int = 0
    n_answered: int = 0
    mae: float | None = None
    rmse: float | None = None
    spearman: float | None = None
    messages: list[str] = field(default_factory=list)

    @property
    def abstention_rate(self) -> float | None:
        if not self.n_total:
            return None
        return round(1.0 - self.n_answered / self.n_total, 4)

    def as_dict(self) -> dict[str, Any]:
        return {
            "n_total": self.n_total,
            "n_answered": self.n_answered,
            "abstention_rate": self.abstention_rate,
            "mae": self.mae, "rmse": self.rmse, "spearman": self.spearman,
            "coverage": [c.as_dict() for c in self.coverage],
            "verdict": self.verdict,
            "messages": self.messages,
        }

    def summary(self) -> str:
        lines = [
            f"  answered {self.n_answered} of {self.n_total}"
            + (f" (abstained on {100 * self.abstention_rate:.1f}%)"
               if self.abstention_rate else ""),
        ]
        if self.mae is not None:
            lines.append(f"  MAE {self.mae:.3f}   RMSE {self.rmse:.3f}"
                         + (f"   Spearman {self.spearman:+.3f}"
                            if self.spearman is not None else ""))
        if self.coverage:
            lines.append(f"  {'nominal':>9s}{'empirical':>11s}{'gap':>8s}"
                         f"{'z':>7s}{'width':>9s}")
            for c in self.coverage:
                emp = f"{100 * c.empirical:.1f}%" if c.empirical is not None else "-"
                gap = f"{100 * c.gap:+.1f}" if c.gap is not None else "-"
                z = f"{c.z:+.1f}" if c.z is not None else "-"
                w = f"{c.mean_width:.2f}" if c.mean_width is not None else "-"
                lines.append(f"  {100 * c.nominal:>8.0f}%{emp:>11s}{gap:>8s}"
                             f"{z:>7s}{w:>9s}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
def coverage(measured: Sequence[float],
             lower: Sequence[float],
             upper: Sequence[float],
             nominal: float) -> CoverageAtLevel:
    """Empirical coverage of a set of intervals at one nominal level."""
    m = np.asarray(measured, dtype=float)
    lo = np.asarray(lower, dtype=float)
    hi = np.asarray(upper, dtype=float)
    ok = np.isfinite(m) & np.isfinite(lo) & np.isfinite(hi)
    if not ok.any():
        return CoverageAtLevel(nominal, None, 0)
    m, lo, hi = m[ok], lo[ok], hi[ok]
    inside = (m >= lo) & (m <= hi)
    return CoverageAtLevel(nominal, round(float(inside.mean()), 4), int(ok.sum()),
                           round(float((hi - lo).mean()), 4))


def normal_intervals(prediction: Sequence[float], sigma: Sequence[float] | float,
                     level: float) -> tuple[np.ndarray, np.ndarray]:
    """Symmetric normal intervals at one level.

    The simplest possible interval, used when a model supplies only a point
    prediction and a held-out error. It assumes normal, homoscedastic residuals,
    which is usually wrong in the tails -- which is exactly why coverage is
    measured rather than assumed.
    """
    try:
        from scipy import stats as st
        z = float(st.norm.ppf(0.5 + level / 2.0))
    except Exception:
        z = {0.5: 0.6745, 0.8: 1.2816, 0.9: 1.6449, 0.95: 1.9600}.get(
            round(level, 2), 1.6449)
    p = np.asarray(prediction, dtype=float)
    s = np.full_like(p, float(sigma)) if np.isscalar(sigma) \
        else np.asarray(sigma, dtype=float)
    return p - z * s, p + z * s


def assess(measured: Sequence[float],
           prediction: Sequence[float | None],
           sigma: Sequence[float] | float | None = None,
           intervals: dict[float, tuple[Sequence[float], Sequence[float]]] | None = None,
           levels: Sequence[float] = DEFAULT_LEVELS,
           n_total: int | None = None) -> CalibrationReport:
    """Measure accuracy and interval coverage, abstentions included.

    ``prediction`` entries of None are ABSTENTIONS and are excluded from the
    accuracy statistics and counted in the abstention rate. They are not treated
    as errors -- refusing to answer is not the same as answering wrongly, and
    conflating the two would punish the honest behaviour this bench rewards.
    """
    rep = CalibrationReport()
    m_all = np.asarray(measured, dtype=float)
    answered = [i for i, p in enumerate(prediction) if p is not None]
    rep.n_total = int(n_total if n_total is not None else len(prediction))
    rep.n_answered = len(answered)

    if not answered:
        rep.verdict = "ABSTAINED"
        rep.messages.append(
            "every prediction abstained, so there is nothing to calibrate. That is "
            "a reportable result: on this set the method declined to answer.")
        return rep

    m = m_all[answered]
    p = np.asarray([float(prediction[i]) for i in answered], dtype=float)
    resid = p - m
    rep.mae = round(float(np.abs(resid).mean()), 4)
    rep.rmse = round(float(np.sqrt((resid ** 2).mean())), 4)
    # A constant prediction vector has no rank correlation with anything. That is
    # informative -- the model is not discriminating at all -- so it is reported
    # as None with a message rather than letting scipy warn and return nan.
    if len(m) >= 3 and np.std(p) > 0 and np.std(m) > 0:
        try:
            from scipy import stats as st
            rep.spearman = round(float(st.spearmanr(m, p).statistic), 4)
        except Exception:
            rep.spearman = None
    elif len(m) >= 3 and np.std(p) == 0:
        rep.messages.append(
            "every prediction is the same value, so there is no ranking to "
            "assess. The model is not discriminating between these molecules.")

    if intervals:
        for level in sorted(intervals):
            lo, hi = intervals[level]
            lo = np.asarray(lo, dtype=float)[answered] if len(lo) == len(prediction) \
                else np.asarray(lo, dtype=float)
            hi = np.asarray(hi, dtype=float)[answered] if len(hi) == len(prediction) \
                else np.asarray(hi, dtype=float)
            rep.coverage.append(coverage(m, lo, hi, float(level)))
    elif sigma is not None:
        s = (np.full(len(answered), float(sigma)) if np.isscalar(sigma)
             else np.asarray(sigma, dtype=float)[answered])
        for level in levels:
            lo, hi = normal_intervals(p, s, float(level))
            rep.coverage.append(coverage(m, lo, hi, float(level)))
    else:
        rep.messages.append(
            "no intervals and no sigma supplied, so accuracy is reported but "
            "calibration is not assessed. A point prediction without an interval "
            "cannot be trusted to a stated degree.")

    if rep.coverage:
        gaps = [c.gap for c in rep.coverage if c.gap is not None]
        worst = max((abs(g) for g in gaps), default=None)
        zs = [abs(c.z) for c in rep.coverage if c.z is not None]
        worst_z = max(zs, default=None)
        if worst is None:
            rep.verdict = "NOT_RUN"
        elif worst <= 0.02 or (worst_z is not None and worst_z <= Z_TOLERANCE):
            # Within sampling error of nominal, or materially exact. Both routes
            # matter: the first keeps a huge set from being failed over a
            # statistically significant but meaningless gap, the second keeps a
            # small set from passing on noise.
            rep.verdict = "CALIBRATED"
            rep.messages.append(
                f"empirical coverage is within sampling error of nominal at every "
                f"level (worst gap {100 * worst:.1f} pp"
                + (f", {worst_z:.1f} standard errors" if worst_z is not None else "")
                + f", n={rep.n_answered}).")
        elif worst <= 0.15:
            rep.verdict = "APPROXIMATE"
            rep.messages.append(
                f"coverage is off by up to {100 * worst:.1f} percentage points"
                + (f" ({worst_z:.1f} standard errors)" if worst_z is not None else "")
                + ". Intervals are indicative, not nominal; quote them with this gap.")
        else:
            rep.verdict = "MISCALIBRATED"
            under = [c for c in rep.coverage if c.gap is not None and c.gap < -0.15]
            rep.messages.append(
                f"coverage is off by up to {100 * worst:.1f} percentage points"
                + (f"; at nominal {100 * under[0].nominal:.0f}% the interval covers "
                   f"only {100 * under[0].empirical:.1f}% of measured values. "
                   f"These intervals must not be quoted as uncertainties."
                   if under else "."))
    else:
        rep.verdict = "UNQUANTIFIED"

    if rep.abstention_rate:
        rep.messages.append(
            f"abstention rate {100 * rep.abstention_rate:.1f}%: the statistics above "
            f"describe the {rep.n_answered} molecule(s) the method would speak about, "
            f"not the {rep.n_total} it was given.")
    return rep


def binomial_interval(successes: int, trials: int, level: float = 0.95
                      ) -> tuple[float, float] | None:
    """Wilson interval, for hit rates over folds too small for anything else."""
    if trials <= 0:
        return None
    try:
        from scipy import stats as st
        z = float(st.norm.ppf(0.5 + level / 2.0))
    except Exception:
        z = 1.96
    phat = successes / trials
    denom = 1 + z ** 2 / trials
    centre = (phat + z ** 2 / (2 * trials)) / denom
    half = z * np.sqrt(phat * (1 - phat) / trials + z ** 2 / (4 * trials ** 2)) / denom
    return (round(max(0.0, centre - half), 4), round(min(1.0, centre + half), 4))
