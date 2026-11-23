"""
Audit check 5: is the model allowed to speak about this molecule at all?

A random forest returns the mean of whichever leaves a query falls into. For a
query far outside the training distribution that mean is near-arbitrary, and two
forests differing in any detail will disagree about it completely. The number
still prints. Nothing in it says "extrapolation".

In the project this bench learns from, ZERO of 7,498 generated molecules were
inside any scoring model's applicability domain. Every predicted affinity in
that run was an extrapolation, and the ranking was an ordering of extrapolations.

THE THRESHOLD IS SELF-CALIBRATED. It is the 5th percentile of the training set's
own leave-one-out nearest-neighbour similarity -- so a query is compared against
the density of the data the model was actually fitted on, not against a constant
from a paper about a different dataset. A query below that floor is less
well-supported than the training data itself.

OUT OF DOMAIN MEANS ABSTAIN. Not a wider interval, not a flag beside a number:
no number. An abstention is a reportable result and the abstention RATE is one
of the headline numbers of this bench.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import erf, sqrt
from typing import Any, Iterable, Sequence

import numpy as np

# A widely used ECFP similarity floor, reported for comparability with the
# literature and never used as the gate.
TC_REFERENCE = 0.30


@dataclass
class DomainSummary:
    target: str
    n_train: int
    floor: float
    train_self_nn_median: float
    query_nn_median: float | None
    query_nn_max: float | None
    n_in_domain: int
    n_queries: int
    frac_below_reference: float | None = None

    @property
    def abstention_rate(self) -> float | None:
        if not self.n_queries:
            return None
        return round(1.0 - self.n_in_domain / self.n_queries, 4)

    def as_dict(self) -> dict[str, Any]:
        return {
            "target": self.target,
            "n_train": self.n_train,
            "self_calibrated_floor": round(self.floor, 4),
            "train_self_nn_median": round(self.train_self_nn_median, 4),
            "query_nn_median": (round(self.query_nn_median, 4)
                                if self.query_nn_median is not None else None),
            "query_nn_max": (round(self.query_nn_max, 4)
                             if self.query_nn_max is not None else None),
            "n_in_domain": self.n_in_domain,
            "n_queries": self.n_queries,
            "abstention_rate": self.abstention_rate,
            "frac_below_literature_reference": self.frac_below_reference,
            "literature_reference": TC_REFERENCE,
        }


@dataclass
class ApplicabilityReport:
    verdict: str = "NOT_RUN"
    per_target: list[DomainSummary] = field(default_factory=list)
    joint_in_domain: int = 0
    n_queries: int = 0
    per_query: list[dict[str, Any]] = field(default_factory=list)
    messages: list[str] = field(default_factory=list)

    @property
    def joint_abstention_rate(self) -> float | None:
        if not self.n_queries:
            return None
        return round(1.0 - self.joint_in_domain / self.n_queries, 4)

    def as_dict(self) -> dict[str, Any]:
        return {
            "check": "applicability_domain",
            "verdict": self.verdict,
            "per_target": [s.as_dict() for s in self.per_target],
            "n_queries": self.n_queries,
            "joint_in_domain": self.joint_in_domain,
            "joint_abstention_rate": self.joint_abstention_rate,
            "messages": self.messages,
        }


# ---------------------------------------------------------------------------
def self_nearest_neighbour(fps: Sequence) -> np.ndarray:
    """Leave-one-out nearest-neighbour similarity within one set."""
    from rdkit import DataStructs

    out = np.empty(len(fps), dtype=float)
    for i, q in enumerate(fps):
        sims = DataStructs.BulkTanimotoSimilarity(q, list(fps))
        sims[i] = -1.0            # exclude self, never the whole row
        out[i] = max(sims)
    return out


def nearest_neighbour(query_fps: Sequence, ref_fps: Sequence) -> np.ndarray:
    from rdkit import DataStructs

    if not ref_fps:
        return np.full(len(query_fps), np.nan)
    return np.array([max(DataStructs.BulkTanimotoSimilarity(q, list(ref_fps)))
                     for q in query_fps], dtype=float)


def sigma_from_mae(mae: float) -> float:
    """For a zero-mean normal, MAE = sigma * sqrt(2/pi)."""
    return float(mae) * sqrt(np.pi / 2.0)


def one_sided_confidence(threshold: float, sigma: float) -> float:
    """P(true value > 0) for a prediction sitting exactly at ``threshold``."""
    if sigma <= 0:
        return 1.0
    return 0.5 * (1.0 + erf(threshold / (sigma * sqrt(2.0))))


def margin_sigma(sigmas: Iterable[float]) -> float:
    """A difference of predictions has the quadrature sum of their errors.

    A selectivity margin is OXTR minus a counter-target, so its uncertainty is
    larger than either prediction's -- which is why a margin threshold set at
    the size of a single model's error is not a margin at all.
    """
    arr = np.asarray(list(sigmas), dtype=float)
    return float(np.sqrt((arr ** 2).sum()))


def threshold_confidence(margins: Sequence[float], sigma: float,
                         thresholds: Sequence[float] | None = None
                         ) -> list[dict[str, Any]]:
    """Turn a hard margin cut into a calibrated statement."""
    if thresholds is None:
        base = [1.0, 1.25, 1.5, 2.0]
        base += [round(sigma * z, 4) for z in (1.2816, 1.6449, 2.3263)]
        thresholds = sorted(set(base))
    arr = np.asarray([m for m in margins if m is not None], dtype=float)
    rows = []
    for t in thresholds:
        n = int((arr >= t).sum()) if arr.size else 0
        rows.append({
            "threshold_log_units": round(float(t), 4),
            "n_pass": n,
            "pct": round(100.0 * n / arr.size, 3) if arr.size else None,
            "sigma_multiples": round(float(t) / sigma, 3) if sigma > 0 else None,
            "one_sided_confidence": round(one_sided_confidence(float(t), sigma), 4),
        })
    return rows


# ---------------------------------------------------------------------------
def audit_applicability(modality,
                        queries: list,
                        training: dict[str, list],
                        require_all: bool = True) -> ApplicabilityReport:
    """Measure the domain of every training corpus against the query set.

    ``training`` maps target name -> list of Entities. One corpus per model,
    because a counter-screen model has its own training data and its own domain:
    a molecule can be inside the OXTR domain and outside the V1aR one, and a
    selectivity margin built from both is then half extrapolation.
    """
    rep = ApplicabilityReport(n_queries=len(queries))
    if not queries:
        rep.messages.append("no queries supplied; the check did not run")
        return rep
    if not training:
        rep.messages.append(
            "no training corpora supplied, so no domain can be measured. Every "
            "prediction downstream is of unknown support and must abstain.")
        rep.verdict = "FAIL"
        return rep

    q_fps, q_kept = modality.fingerprints(queries)
    if not q_fps:
        rep.messages.append("no query could be featurized")
        rep.verdict = "FAIL"
        return rep

    inside = np.ones(len(q_fps), dtype=bool)
    per_query_cols: dict[str, np.ndarray] = {}

    for target in sorted(training):
        train_fps, _ = modality.fingerprints(training[target])
        if len(train_fps) < 2:
            rep.messages.append(
                f"{target}: fewer than two parseable training molecules, so no "
                f"domain floor can be computed. Predictions for {target} abstain.")
            inside[:] = False
            continue
        self_nn = self_nearest_neighbour(train_fps)
        floor = float(np.percentile(self_nn, 5))
        nn = nearest_neighbour(q_fps, train_fps)
        per_query_cols[target] = nn
        in_t = nn >= floor
        if require_all:
            inside &= in_t
        rep.per_target.append(DomainSummary(
            target=target, n_train=len(train_fps), floor=floor,
            train_self_nn_median=float(np.median(self_nn)),
            query_nn_median=float(np.median(nn)),
            query_nn_max=float(np.nanmax(nn)),
            n_in_domain=int(in_t.sum()), n_queries=len(nn),
            frac_below_reference=round(float((nn < TC_REFERENCE).mean()), 4)))

    rep.joint_in_domain = int(inside.sum())
    for row, idx in enumerate(q_kept):
        ent = queries[idx]
        rec = {"identifier": ent.identifier, "in_domain": bool(inside[row])}
        for target, nn in per_query_cols.items():
            rec[f"nn_tc_{target}"] = round(float(nn[row]), 4)
        rep.per_query.append(rec)

    rate = rep.joint_abstention_rate
    if rate is None:
        rep.verdict = "NOT_RUN"
    elif rep.joint_in_domain == 0:
        rep.verdict = "FAIL"
        rep.messages.append(
            f"ZERO of {rep.n_queries} queries are inside every model's domain. "
            f"Every prediction for this set would be an extrapolation, so the "
            f"pipeline must abstain on all of them. A ranking of extrapolations is "
            f"not a shortlist.")
    elif rate > 0.5:
        rep.verdict = "WARN"
        rep.messages.append(
            f"{100 * rate:.1f}% of queries abstain. The models can speak about a "
            f"minority of this set; report the abstention rate beside every "
            f"aggregate, or the aggregate describes a different set than the input.")
    else:
        rep.verdict = "PASS"
        rep.messages.append(
            f"{rep.joint_in_domain} of {rep.n_queries} queries are inside every "
            f"model's domain ({100 * (1 - rate):.1f}%).")

    for s in rep.per_target:
        if s.query_nn_median is not None and s.query_nn_median < s.floor:
            rep.messages.append(
                f"{s.target}: the MEDIAN query sits below the domain floor "
                f"({s.query_nn_median:.3f} < {s.floor:.3f}). This is not a tail "
                f"problem; the query set is mostly outside the training "
                f"distribution.")
    return rep
