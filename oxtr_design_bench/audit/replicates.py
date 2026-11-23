"""
Audit check 3: is the effect bigger than the method's own noise?

Docking a single conformer gives one number, and that number moves when the
starting conformer changes. The spread is of the same order as the per-candidate
differences a shortlist is built on, so a ranking over single-conformer scores
can be mostly noise -- and in the project this bench learns from, one molecule
reversed the sign of its dual-state preference between conformers.

So every score here is a mean over independent-seed conformers, reported with
its standard deviation and n, and every difference carries a verdict:

    resolved     |mean| > 2 * sd/sqrt(n)        the effect clears its own scatter
    unresolved   otherwise                       no direction may be claimed
    CONFOUNDED   no replicates available         the number is a single draw

CONFOUNDED is not a softer "unresolved". It means the uncertainty was never
measured, so nothing is known about whether the effect is real.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np


@dataclass
class ReplicateStat:
    name: str
    mean: float | None
    sd: float | None
    n: int
    values: tuple[float, ...] = ()

    @property
    def sem(self) -> float | None:
        if self.sd is None or self.n < 2:
            return None
        return float(self.sd / np.sqrt(self.n))

    def display(self) -> str:
        if self.mean is None:
            return "no data"
        if self.sd is None:
            return f"{self.mean:.2f} (n=1, no scatter measured)"
        return f"{self.mean:.2f} +/- {self.sd:.2f} (n={self.n})"

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "mean": self.mean, "sd": self.sd, "n": self.n}


@dataclass
class PairedDelta:
    name: str
    mean: float | None
    sd: float | None
    n: int
    verdict: str                 # resolved | unresolved | CONFOUNDED
    direction: str | None = None
    detail: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "delta_mean": self.mean, "delta_sd": self.sd,
                "n": self.n, "verdict": self.verdict, "direction": self.direction,
                "detail": self.detail}


@dataclass
class ReplicateReport:
    verdict: str = "NOT_RUN"
    per_entity: list[ReplicateStat] = field(default_factory=list)
    deltas: list[PairedDelta] = field(default_factory=list)
    noise_floor: float | None = None
    requested_replicates: int = 0
    messages: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "check": "replicates",
            "verdict": self.verdict,
            "requested_replicates": self.requested_replicates,
            "measured_noise_floor": self.noise_floor,
            "per_entity": [s.as_dict() for s in self.per_entity],
            "paired_deltas": [d.as_dict() for d in self.deltas],
            "messages": self.messages,
        }


# ---------------------------------------------------------------------------
def summarise(name: str, values: Iterable[float | None]) -> ReplicateStat:
    arr = np.asarray([v for v in values if v is not None], dtype=float)
    if arr.size == 0:
        return ReplicateStat(name, None, None, 0, ())
    sd = float(arr.std(ddof=1)) if arr.size > 1 else None
    return ReplicateStat(name, float(arr.mean()), sd, int(arr.size),
                         tuple(float(x) for x in arr))


def paired_delta(name: str,
                 a: Sequence[float | None],
                 b: Sequence[float | None],
                 positive_label: str = "higher",
                 negative_label: str = "lower",
                 k_sigma: float = 2.0) -> PairedDelta:
    """Delta = a - b, paired per replicate index.

    Pairing per conformer rather than comparing two means is what removes the
    conformer as a source of variance: the same 3D structure is scored in both
    conditions, so its idiosyncrasies cancel.
    """
    pairs = [(x, y) for x, y in zip(a, b) if x is not None and y is not None]
    if not pairs:
        return PairedDelta(name, None, None, 0, "CONFOUNDED",
                           detail="no paired replicates")
    d = np.array([x - y for x, y in pairs], dtype=float)
    n = int(d.size)
    mean = float(d.mean())
    if n < 2:
        return PairedDelta(
            name, round(mean, 3), None, n, "CONFOUNDED",
            direction=positive_label if mean > 0 else negative_label,
            detail="a single conformer pair: the scatter was never measured, so "
                   "nothing is known about whether this difference is real")
    sd = float(d.std(ddof=1))
    # Compared against floating-point noise, not against exactly zero: a
    # constant offset computed in floating point gives sd ~ 1e-16, not 0.0, and
    # an exact test would miss precisely the case this guards against.
    if sd <= 1e-9 * max(1.0, float(np.abs(d).max())):
        # Zero scatter across replicates is not infinite precision, it is a sign
        # the replicates are not independent -- the same conformer re-scored, the
        # same seed reused, or a cached result returned N times. Treating it as a
        # resolved effect would make any nonzero difference significant.
        return PairedDelta(
            name, round(mean, 3), 0.0, n, "CONFOUNDED",
            direction=None,
            detail=(f"zero scatter across {n} replicates. They are not "
                    f"independent -- check that each uses its own seed and "
                    f"conformer -- so no uncertainty was measured and this "
                    f"difference cannot be tested against one."))
    sem = sd / np.sqrt(n)
    resolved = abs(mean) > k_sigma * sem
    return PairedDelta(
        name, round(mean, 3), round(sd, 3), n,
        "resolved" if resolved else "unresolved",
        direction=(positive_label if mean > 0 else negative_label) if resolved else None,
        detail=(f"|{mean:+.3f}| {'>' if resolved else '<='} {k_sigma:.0f} x "
                f"SEM {sem:.3f}"))


def noise_floor(stats: Iterable[ReplicateStat]) -> float | None:
    """The method's own spread: the median per-entity sd across replicates.

    Measured from this run, not carried as a constant. A noise floor typed into
    the code is a claim about an experiment nobody re-ran.
    """
    sds = [s.sd for s in stats if s.sd is not None]
    if not sds:
        return None
    return round(float(np.median(sds)), 3)


def audit_replicates(scores: dict[str, dict[str, Sequence[float | None]]],
                     requested: int = 5,
                     conditions: tuple[str, str] | None = None,
                     k_sigma: float = 2.0) -> ReplicateReport:
    """Summarise a replicate run.

    ``scores`` maps entity name -> condition -> sequence of replicate values.
    With two conditions the paired delta between them is computed; with one, only
    the per-entity scatter is reported.
    """
    rep = ReplicateReport(requested_replicates=requested)
    if not scores:
        rep.messages.append("no replicate scores supplied; the check did not run")
        return rep

    all_conditions = sorted({c for v in scores.values() for c in v})
    pair = conditions or (tuple(all_conditions[:2]) if len(all_conditions) >= 2 else None)

    flat: list[ReplicateStat] = []
    for name in sorted(scores):
        for cond in sorted(scores[name]):
            st = summarise(f"{name}/{cond}", scores[name][cond])
            flat.append(st)
    rep.per_entity = flat
    rep.noise_floor = noise_floor(flat)

    short = [s for s in flat if 0 < s.n < requested]
    if short:
        rep.messages.append(
            f"{len(short)} entity/condition pair(s) have fewer than the "
            f"{requested} requested replicates; their scatter is estimated from "
            f"fewer draws and is correspondingly unreliable.")
    singles = [s for s in flat if s.n == 1]
    if singles:
        rep.messages.append(
            f"{len(singles)} entity/condition pair(s) have n=1. A single-conformer "
            f"score carries no measured uncertainty and must not be compared with "
            f"another one.")

    if pair:
        a_name, b_name = pair
        for name in sorted(scores):
            cond = scores[name]
            if a_name not in cond or b_name not in cond:
                continue
            rep.deltas.append(paired_delta(
                name, list(cond[a_name]), list(cond[b_name]),
                positive_label=f"prefers {b_name}", negative_label=f"prefers {a_name}",
                k_sigma=k_sigma))

    if rep.deltas:
        n_res = sum(1 for d in rep.deltas if d.verdict == "resolved")
        n_conf = sum(1 for d in rep.deltas if d.verdict == "CONFOUNDED")
        if n_conf == len(rep.deltas):
            rep.verdict = "CONFOUNDED"
        elif n_res == 0:
            rep.verdict = "WARN"
            rep.messages.append(
                f"none of {len(rep.deltas)} differences clears its own conformer "
                f"scatter. The method cannot resolve effects of this size here, so "
                f"do not rank on them.")
        elif n_res == len(rep.deltas):
            rep.verdict = "PASS"
        else:
            rep.verdict = "PARTIAL"
            rep.messages.append(
                f"{n_res} of {len(rep.deltas)} differences are resolved above "
                f"scatter; the rest are unresolved and carry no direction.")
        if rep.noise_floor is not None:
            rep.messages.append(
                f"measured conformer noise floor (median per-entity sd): "
                f"{rep.noise_floor:.3f}. An effect below this is not an effect.")
    else:
        rep.verdict = "PASS" if flat and not singles else "WARN"
        rep.messages.append(
            "only one condition supplied, so per-entity scatter is reported and no "
            "difference is assessed.")

    return rep
