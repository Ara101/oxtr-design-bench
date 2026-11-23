"""
Audit check 4: how big an "effect" does the method produce with no cause?

THE FAULT THIS CHECKS FOR. Compare predicted structures of two sequences and you
get a difference. Attribute that difference to the sequence change and you have
assumed the structure predictor is noiseless. It is not: two independent
predictions of the SAME sequence differ, and the difference is large enough to
rank ligands.

A p-value cannot rescue this. Paired over a few dozen ligands, a test has ample
power to resolve a sub-angstrom pocket difference between two predictions of one
sequence and will report p < 0.0001 for it. The p-value is answering "is this
difference reliable", and the difference is perfectly reliable -- it is just not
caused by the mutation.

The only honest reference is a null built the same way as the measurement:
several independent structures of the IDENTICAL sequence, differing only by
seed, scored through the same pipeline. The spread between them is the floor
every real effect has to clear.

With fewer than two structures of one sequence, that floor does not exist, and
every effect is reported CONFOUNDED. Not "small", not "n.s." -- confounded, as in
the experiment cannot separate the two explanations.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations
from typing import Any, Iterable, Mapping, Sequence

import numpy as np


@dataclass
class NullModel:
    """The reference distribution: same sequence, different structure."""

    n_pairs: int
    mean_abs_delta: float | None
    max_abs_delta: float | None
    basis: str
    structures_per_group: dict[str, int] = field(default_factory=dict)

    @property
    def available(self) -> bool:
        return self.n_pairs > 0 and self.max_abs_delta is not None

    def threshold(self, conformer_floor: float | None = None) -> float | None:
        """What an effect must exceed: the larger of the two measured noises."""
        if not self.available:
            return None
        if conformer_floor is None:
            return self.max_abs_delta
        return max(float(self.max_abs_delta), float(conformer_floor))

    def as_dict(self) -> dict[str, Any]:
        return {
            "n_pairs": self.n_pairs,
            "mean_abs_delta": self.mean_abs_delta,
            "max_abs_delta": self.max_abs_delta,
            "basis": self.basis,
            "structures_per_group": self.structures_per_group,
            "available": self.available,
        }


@dataclass
class GroupEffect:
    group: str
    n_entities: int
    mean_delta: float | None
    verdict: str          # resolved | within prediction noise | within conformer noise | CONFOUNDED
    p_value: float | None = None
    detail: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {"group": self.group, "n_entities": self.n_entities,
                "mean_delta": self.mean_delta, "verdict": self.verdict,
                "p_value": self.p_value, "detail": self.detail}


@dataclass
class NullReport:
    verdict: str = "NOT_RUN"
    null: NullModel | None = None
    effects: list[GroupEffect] = field(default_factory=list)
    conformer_floor: float | None = None
    messages: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "check": "null_model",
            "verdict": self.verdict,
            "null_model": self.null.as_dict() if self.null else None,
            "conformer_noise_floor": self.conformer_floor,
            "group_effects": [e.as_dict() for e in self.effects],
            "messages": self.messages,
        }


# ---------------------------------------------------------------------------
def build_null(reference_scores: Mapping[str, Mapping[str, float | None]],
               basis: str = "") -> NullModel:
    """Build the null from several structures of one identical sequence.

    ``reference_scores`` maps structure id -> entity -> score. Every structure
    here must be a prediction of the SAME sequence; the caller guarantees that,
    and the basis string records what was claimed.
    """
    ids = sorted(reference_scores)
    deltas: list[float] = []
    for i, j in combinations(ids, 2):
        a, b = reference_scores[i], reference_scores[j]
        shared = [e for e in set(a) & set(b)
                  if a[e] is not None and b[e] is not None]
        if len(shared) < 2:
            continue
        d = np.array([float(a[e]) - float(b[e]) for e in shared], dtype=float)
        deltas.append(float(d.mean()))

    if not deltas:
        return NullModel(0, None, None,
                         basis or "no usable pair of same-sequence structures",
                         {"reference": len(ids)})
    arr = np.abs(np.array(deltas, dtype=float))
    return NullModel(
        n_pairs=len(deltas),
        mean_abs_delta=round(float(arr.mean()), 4),
        max_abs_delta=round(float(arr.max()), 4),
        basis=basis or ("paired per-entity mean difference between two structures "
                        "of identical sequence"),
        structures_per_group={"reference": len(ids)})


def audit_null(reference_scores: Mapping[str, Mapping[str, float | None]],
               group_scores: Mapping[str, Mapping[str, Mapping[str, float | None]]],
               conformer_floor: float | None = None,
               basis: str = "") -> NullReport:
    """Compare each group's effect against a same-sequence null.

    ``group_scores`` maps group label -> structure id -> entity -> score. The
    reference group (the identical-sequence one) is passed separately as
    ``reference_scores`` and is what the null is built from.
    """
    rep = NullReport(conformer_floor=conformer_floor)
    rep.null = build_null(reference_scores, basis)
    thresh = rep.null.threshold(conformer_floor)

    ref_pooled = _pool(reference_scores)
    if not ref_pooled:
        rep.messages.append(
            "no reference scores, so no null and no comparison. Nothing here can "
            "be attributed to a sequence change.")
        return rep

    for group in sorted(group_scores):
        pooled = _pool(group_scores[group])
        shared = [e for e in set(pooled) & set(ref_pooled)]
        if len(shared) < 2:
            rep.effects.append(GroupEffect(
                group, len(shared), None, "CONFOUNDED",
                detail=f"only {len(shared)} entity/ies scored against both"))
            continue
        d = np.array([pooled[e] - ref_pooled[e] for e in shared], dtype=float)
        mean = float(d.mean())

        p = None
        if len(shared) >= 2:
            try:
                from scipy import stats as st
                p = float(st.ttest_rel(
                    [pooled[e] for e in shared],
                    [ref_pooled[e] for e in shared]).pvalue)
            except Exception:
                p = None

        if thresh is None:
            verdict = "CONFOUNDED"
            detail = ("no same-sequence null available, so this difference cannot "
                      "be separated from the difference between two independent "
                      "structure predictions")
        elif abs(mean) <= (rep.null.max_abs_delta or 0.0):
            verdict = "within prediction noise"
            detail = (f"|{mean:+.3f}| <= same-sequence max "
                      f"{rep.null.max_abs_delta:.3f}")
        elif conformer_floor is not None and abs(mean) <= float(conformer_floor):
            verdict = "within conformer noise"
            detail = f"|{mean:+.3f}| <= conformer floor {float(conformer_floor):.3f}"
        else:
            verdict = "resolved"
            detail = f"|{mean:+.3f}| > noise threshold {thresh:.3f}"
        if p is not None and p < 0.05 and verdict != "resolved":
            detail += (f"; p={p:.4g} is significant and irrelevant -- the "
                       f"difference is reliable but not attributable")
        rep.effects.append(GroupEffect(group, len(shared), round(mean, 4),
                                       verdict, p, detail))

    if not rep.null.available:
        rep.verdict = "CONFOUNDED"
        rep.messages.append(
            f"the null needs at least two independent structures of one identical "
            f"sequence; {rep.null.structures_per_group.get('reference', 0)} supplied. "
            f"Every effect above is CONFOUNDED with prediction noise and must not be "
            f"read as a sequence effect.")
    else:
        n_res = sum(1 for e in rep.effects if e.verdict == "resolved")
        rep.verdict = "PASS" if n_res else "WARN"
        rep.messages.append(
            f"same-sequence null from {rep.null.n_pairs} structure pair(s): "
            f"mean |delta| {rep.null.mean_abs_delta:.3f}, max "
            f"{rep.null.max_abs_delta:.3f}. An effect below this is prediction "
            f"noise, whatever its p-value.")
        if not n_res:
            rep.messages.append(
                "no group effect clears the null. That is a result: on this "
                "evidence the sequence changes do not move the score.")
    return rep


def _pool(by_structure: Mapping[str, Mapping[str, float | None]]
          ) -> dict[str, float]:
    """Mean score per entity across structures of one group."""
    acc: dict[str, list[float]] = {}
    for scores in by_structure.values():
        for entity, value in scores.items():
            if value is not None:
                acc.setdefault(entity, []).append(float(value))
    return {e: float(np.mean(v)) for e, v in acc.items() if v}
