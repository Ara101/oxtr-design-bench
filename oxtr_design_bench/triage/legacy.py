"""
The legacy fixed-weight composite, reimplemented so the comparison is honest.

This exists for one reason: to re-rank the same molecules by the procedure being
replaced, so the disagreement between old and new can be measured rather than
asserted. It is NOT offered as a fallback -- `triage/evidence.py` never calls it,
and when the redesigned procedure abstains the answer is an abstention.

The weights are the source project's, recorded here verbatim:

    OXTR affinity        2.0
    Gq-bias score        2.0
    vasopressin selectivity  1.5
    drug-likeness (QED)  1.0
    overall RL score     1.0
    synthesizability     0.5

Each term is min-max normalised across the set before weighting, which is what
the original did and is also the step that lets a non-reproducible term with a
wide raw range dominate.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np

LEGACY_WEIGHTS: dict[str, float] = {
    "pred_affinity": 2.0,
    "bias_score": 2.0,
    "pred_selectivity_min_counter": 1.5,
    "qed": 1.0,
    "legacy_overall_rl_score": 1.0,
    "sascore": 0.5,
}

# Higher is better for everything except SAScore, where easier means lower.
MINIMISE = {"sascore"}


@dataclass
class LegacyRanking:
    order: list[str] = field(default_factory=list)
    scores: dict[str, float] = field(default_factory=dict)
    ranks: dict[str, int] = field(default_factory=dict)
    weights: dict[str, float] = field(default_factory=lambda: dict(LEGACY_WEIGHTS))
    n_input: int = 0
    missing: dict[str, list[str]] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {"procedure": "legacy_fixed_weight_composite",
                "weights": self.weights, "n_input": self.n_input,
                "n_ranked": len(self.order),
                "order": self.order,
                "scores": {k: round(v, 6) for k, v in self.scores.items()},
                "objectives_with_missing_values": self.missing}

    def top(self, k: int) -> list[str]:
        return self.order[:k]


def _values(rows: dict[str, dict[str, Any]], name: str,
            ids: Sequence[str]) -> np.ndarray:
    return np.array([rows[i].get(name) if rows[i].get(name) is not None else np.nan
                     for i in ids], dtype=float)


def rank(merged: dict[str, dict[str, Any]],
         weights: dict[str, float] | None = None) -> LegacyRanking:
    """Rank by the legacy composite.

    ``merged`` maps candidate_id -> a flat dict carrying every term. A missing
    term is imputed at the SET MEDIAN, which is what a composite over a table
    with holes does implicitly -- recorded in ``missing`` so the imputation is
    visible rather than silent.
    """
    w = dict(weights or LEGACY_WEIGHTS)
    ids = sorted(merged)
    out = LegacyRanking(weights=w, n_input=len(ids))
    if not ids:
        return out

    total = np.zeros(len(ids), dtype=float)
    wsum = 0.0
    for name, weight in w.items():
        if weight <= 0:
            continue
        vals = _values(merged, name, ids)
        miss = np.isnan(vals)
        if miss.all():
            out.missing[name] = ["all"]
            continue
        if miss.any():
            out.missing[name] = [ids[i] for i in np.where(miss)[0]]
            vals = np.where(miss, np.nanmedian(vals), vals)
        lo, hi = float(np.min(vals)), float(np.max(vals))
        norm = np.full_like(vals, 0.5) if hi == lo else (vals - lo) / (hi - lo)
        if name in MINIMISE:
            norm = 1.0 - norm
        total += weight * norm
        wsum += weight
    if wsum > 0:
        total /= wsum

    out.scores = {i: float(s) for i, s in zip(ids, total)}
    out.order = sorted(ids, key=lambda i: (-out.scores[i], i))
    out.ranks = {i: n for n, i in enumerate(out.order, 1)}
    return out


def ablate(merged: dict[str, dict[str, Any]], k: int = 50
           ) -> list[dict[str, Any]]:
    """Leave-one-objective-out: how many of the top k are replaced.

    This is the measurement that showed the legacy ordering was decided by its
    three worst-behaved terms. Reproduced here so the same ablation can be run
    against the redesign, where the prediction is that dropping a Tier C
    objective changes nothing at all.
    """
    base = rank(merged)
    if k >= len(base.order):
        # The "top k" would be the whole set, so membership cannot change and
        # every count would be 0 regardless of how much the ORDER moved. Saying
        # so beats reporting a table of structural zeros.
        return [{"objective_dropped": name, "top_k": k, "members_replaced": None,
                 "spearman_rho": None,
                 "note": (f"k={k} covers all {len(base.order)} molecules, so "
                          f"membership cannot change; this ablation is "
                          f"uninformative at this k")}
                for name in LEGACY_WEIGHTS]
    base_top = set(base.top(k))
    rows = []
    for name in LEGACY_WEIGHTS:
        w = {n: v for n, v in LEGACY_WEIGHTS.items() if n != name}
        alt = rank(merged, w)
        alt_top = set(alt.top(k))
        common = [i for i in base.order if i in base_top and i in alt_top]
        rho = None
        if len(base.order) > 2:
            try:
                from scipy import stats as st
                shared = [i for i in base.order if i in alt.ranks]
                rho = round(float(st.spearmanr(
                    [base.ranks[i] for i in shared],
                    [alt.ranks[i] for i in shared]).statistic), 4)
            except Exception:
                rho = None
        rows.append({"objective_dropped": name,
                     "top_k": k,
                     "members_replaced": len(base_top) - len(common),
                     "spearman_rho": rho})
    rows.sort(key=lambda r: -r["members_replaced"])
    return rows
