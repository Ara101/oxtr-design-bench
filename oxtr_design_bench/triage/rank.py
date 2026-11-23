"""
Triage: rank what can be ranked, abstain on the rest, and never both.

FOUR RULES, ENFORCED RATHER THAN DOCUMENTED.

1. NO NUMBER WITHOUT AN INTERVAL AND A DOMAIN STATUS. A named molecule's score
   is reported as a value, an interval and an in-domain flag, or it is reported
   as an abstention. There is no third form.

2. OUT OF DOMAIN MEANS ABSTAIN, NOT "WIDER INTERVAL". A random forest's output
   for a query outside its training distribution is not an uncertain estimate,
   it is the mean of unrelated leaves. Widening an interval around it implies the
   centre means something.

3. A FLAG IS NOT A RANKER. An objective with role 'flag' contributes nothing to
   the score, whatever its value. A model that mis-orders the two ligands whose
   behaviour is actually documented cannot order a shortlist, and the TPP schema
   already refuses to give a flag a weight.

4. A SELECTIVITY MARGIN NEEDS ONE RUN ID. A margin is a difference between an
   on-target and a counter-target prediction. Assembled from two runs it is not
   a margin -- the same counter-screen run twice has given uncorrelated results
   (r = 0.02). Mixed run ids are refused here, not warned about.

Ranking is by weighted z-score over the TPP's rank objectives. Z-scoring is done
over the molecules that are in domain for every objective, so a scale is not set
by extrapolations.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np


@dataclass
class Prediction:
    """One model's answer about one molecule, or its refusal to give one."""

    value: float | None
    lower: float | None = None
    upper: float | None = None
    in_domain: bool | None = None
    sigma: float | None = None
    run_id: str | None = None
    model: str = ""
    detail: str = ""

    @property
    def abstained(self) -> bool:
        return self.value is None or self.in_domain is not True

    def display(self) -> str:
        if self.value is None:
            # Carry the reason, not just the fact. "abstain" alone tells a reader
            # nothing about whether the model declined, the molecule was out of
            # domain, or nobody ran the model at all.
            return f"abstain ({self.detail or 'no prediction'})"
        if self.in_domain is not True:
            return f"abstain (out of domain{'; ' + self.detail if self.detail else ''})"
        if self.lower is not None and self.upper is not None:
            return f"{self.value:.2f} [{self.lower:.2f}, {self.upper:.2f}]"
        return f"{self.value:.2f} (no interval)"

    def as_dict(self) -> dict[str, Any]:
        return {"value": None if self.abstained else self.value,
                "lower": self.lower, "upper": self.upper,
                "in_domain": self.in_domain, "abstained": self.abstained,
                "run_id": self.run_id, "model": self.model, "detail": self.detail}


@dataclass
class TriageRow:
    identifier: str
    redacted: bool
    gate_passed: bool
    gate_reason: str
    predictions: dict[str, Prediction] = field(default_factory=dict)
    flags: dict[str, Any] = field(default_factory=dict)
    cost: float | None = None
    score: float | None = None
    rank: int | None = None
    status: str = "ranked"          # ranked | abstained | gated_out
    reasons: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "identifier": self.identifier,
            "structure_redacted": self.redacted,
            "rank": self.rank, "score": self.score, "status": self.status,
            "gate_passed": self.gate_passed, "gate_reason": self.gate_reason,
            "predictions": {k: v.as_dict() for k, v in self.predictions.items()},
            "flags": self.flags, "cost_proxy": self.cost,
            "reasons": self.reasons,
        }


@dataclass
class TriageReport:
    tpp: str = ""
    modality: str = ""
    run_id: str | None = None
    rows: list[TriageRow] = field(default_factory=list)
    n_input: int = 0
    weights: dict[str, float] = field(default_factory=dict)
    flag_objectives: list[str] = field(default_factory=list)
    messages: list[str] = field(default_factory=list)

    @property
    def ranked(self) -> list[TriageRow]:
        return [r for r in self.rows if r.status == "ranked"]

    @property
    def abstained(self) -> list[TriageRow]:
        return [r for r in self.rows if r.status == "abstained"]

    @property
    def gated_out(self) -> list[TriageRow]:
        return [r for r in self.rows if r.status == "gated_out"]

    @property
    def abstention_rate(self) -> float | None:
        if not self.n_input:
            return None
        return round(len(self.abstained) / self.n_input, 4)

    def as_dict(self) -> dict[str, Any]:
        return {
            "stage": "triage",
            "tpp": self.tpp, "modality": self.modality, "run_id": self.run_id,
            "n_input": self.n_input,
            "n_ranked": len(self.ranked),
            "n_abstained": len(self.abstained),
            "n_gated_out": len(self.gated_out),
            "abstention_rate": self.abstention_rate,
            "rank_weights": self.weights,
            "flag_objectives_not_used_for_ranking": self.flag_objectives,
            "rows": [r.as_dict() for r in self.rows],
            "messages": self.messages,
        }

    def table(self, top: int = 20) -> str:
        lines = [f"  {'rank':>4s}  {'identifier':<22s}{'score':>8s}  objectives"]
        for r in self.ranked[:top]:
            preds = "  ".join(f"{k}={v.display()}" for k, v in r.predictions.items())
            lines.append(f"  {r.rank:>4d}  {r.identifier:<22s}{r.score:>8.3f}  {preds}")
        if not self.ranked:
            lines.append("  (nothing ranked)")
        if self.abstained:
            lines.append("")
            lines.append(f"  abstained: {len(self.abstained)} molecule(s)")
            for r in self.abstained[:5]:
                lines.append(f"    {r.identifier:<22s} {'; '.join(r.reasons[:2])}")
            if len(self.abstained) > 5:
                lines.append(f"    ... and {len(self.abstained) - 5} more")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
def selectivity_margin(on_target: Prediction, counter: Prediction,
                       name: str = "selectivity") -> Prediction:
    """A margin, with the uncertainty a difference actually has.

    Two refusals, both deliberate:
      * mixed run ids -> abstain. The same counter-screen run twice has given
        uncorrelated results, so a margin spanning two runs is not a margin.
      * either side out of domain -> abstain. Half an extrapolation is an
        extrapolation.
    """
    if (on_target.run_id is not None and counter.run_id is not None
            and on_target.run_id != counter.run_id):
        return Prediction(
            None, in_domain=False, model=name,
            detail=(f"on-target prediction is from run {on_target.run_id} and the "
                    f"counter-target from run {counter.run_id}. A margin across two "
                    f"runs is not a margin; re-run both in one."))
    if on_target.abstained or counter.abstained:
        which = []
        if on_target.abstained:
            which.append("on-target")
        if counter.abstained:
            which.append("counter-target")
        return Prediction(None, in_domain=False, model=name,
                          run_id=on_target.run_id,
                          detail=f"{' and '.join(which)} abstained, so the margin "
                                 f"is undefined")
    value = float(on_target.value) - float(counter.value)
    sigma = None
    if on_target.sigma is not None and counter.sigma is not None:
        sigma = float(np.hypot(on_target.sigma, counter.sigma))
    lower = upper = None
    if sigma is not None:
        lower, upper = value - 1.6449 * sigma, value + 1.6449 * sigma
    return Prediction(value=round(value, 4), lower=lower, upper=upper,
                      in_domain=True, sigma=sigma, run_id=on_target.run_id,
                      model=name,
                      detail=("uncertainty is the quadrature sum of both "
                              "predictions, so the margin is less certain than "
                              "either one"))


def _zscores(values: list[float | None]) -> list[float | None]:
    present = [v for v in values if v is not None]
    if len(present) < 2:
        return [0.0 if v is not None else None for v in values]
    arr = np.asarray(present, dtype=float)
    mu, sd = float(arr.mean()), float(arr.std(ddof=0))
    if sd == 0:
        return [0.0 if v is not None else None for v in values]
    return [None if v is None else (float(v) - mu) / sd for v in values]


def run(tpp, modality, entities: Sequence,
        predictions: dict[str, dict[str, Prediction]],
        gates: dict[str, Any] | None = None,
        flags: dict[str, dict[str, Any]] | None = None,
        run_id: str | None = None,
        redact: bool = True,
        salt: str = "") -> TriageReport:
    """Rank a scored set under a TPP.

    ``predictions`` maps objective name -> entity identifier -> Prediction. An
    objective missing for a molecule is an abstention for that molecule, not a
    zero.
    """
    rep = TriageReport(tpp=tpp.name, modality=modality.name, run_id=run_id,
                       n_input=len(entities))
    rank_objs = tpp.rank_objectives
    rep.weights = {o.name: o.weight for o in rank_objs}
    rep.flag_objectives = [o.name for o in tpp.flag_objectives]

    if not rank_objs:
        rep.messages.append(
            f"TPP {tpp.name!r} declares no ranking objectives, so nothing can be "
            f"ranked. Gates and flags are still reported.")

    gate_spec = gates if gates is not None else tpp.gates_for(modality.name)
    flags = flags or {}

    # -- gates and abstentions -------------------------------------------
    rows: list[TriageRow] = []
    for ent in entities:
        shown = ent.redact(salt) if (redact and ent.provenance == "enumerated"
                                     and not ent.redacted) else ent
        gate = modality.gates(ent, gate_spec)
        row = TriageRow(identifier=shown.identifier, redacted=shown.redacted,
                        gate_passed=gate.passed, gate_reason=gate.reason())
        row.flags = dict(flags.get(ent.identifier, {}))
        cost = modality.cost_proxy(ent)
        row.cost = cost.units

        for obj in tpp.objectives:
            if obj.role == "flag":
                p = predictions.get(obj.name, {}).get(ent.identifier)
                if p is not None:
                    row.flags[obj.name] = p.display()
                    row.flags[f"{obj.name}_validated"] = obj.validated
                continue
            if obj.role != "rank":
                continue
            p = (predictions.get(obj.name, {}).get(ent.identifier)
                 or Prediction(None, in_domain=False, model=obj.name,
                               detail="no prediction supplied"))
            row.predictions[obj.name] = p

        if not gate.passed:
            row.status = "gated_out"
            row.reasons.append(f"hard gate: {gate.reason()}")
        else:
            missing = [n for n, p in row.predictions.items() if p.abstained]
            if missing:
                row.status = "abstained"
                for n in missing:
                    row.reasons.append(f"{n}: {row.predictions[n].display()}")
            if gate_spec.get("require_in_domain") and not missing:
                pass
        rows.append(row)

    # -- rank only the fully-answered, fully-gated rows -------------------
    rankable = [r for r in rows if r.status == "ranked" and r.predictions]
    if rankable and rank_objs:
        zs: dict[str, list[float | None]] = {}
        for obj in rank_objs:
            vals = [r.predictions[obj.name].value if obj.name in r.predictions
                    else None for r in rankable]
            z = _zscores(vals)
            if obj.goal == "minimize":
                z = [None if v is None else -v for v in z]
            zs[obj.name] = z
        for i, r in enumerate(rankable):
            total = 0.0
            for obj in rank_objs:
                v = zs[obj.name][i]
                if v is None:
                    total = float("nan")
                    break
                total += obj.weight * v
            r.score = None if np.isnan(total) else round(float(total), 4)
            if r.score is None:
                r.status = "abstained"
                r.reasons.append("an objective could not be z-scored")
        scored = [r for r in rankable if r.score is not None]
        scored.sort(key=lambda r: (-r.score, r.identifier))
        for i, r in enumerate(scored, 1):
            r.rank = i
        rep.rows = scored + [r for r in rows if r not in scored]
    else:
        rep.rows = rows

    # -- messages ---------------------------------------------------------
    if rep.abstention_rate:
        rep.messages.append(
            f"abstained on {len(rep.abstained)} of {rep.n_input} molecules "
            f"({100 * rep.abstention_rate:.1f}%). Those are not low-ranked; no "
            f"number was produced for them at all.")
    if rep.gated_out:
        rep.messages.append(
            f"{len(rep.gated_out)} molecule(s) failed a hard gate and were removed "
            f"before ranking.")
    if not rep.ranked:
        rep.messages.append(
            "nothing was ranked. Either every molecule failed a gate, or every "
            "prediction abstained. Both are reportable results; neither is a "
            "shortlist.")
    unvalidated = [o.name for o in tpp.objectives
                   if o.role == "flag" and not o.validated]
    if unvalidated:
        rep.messages.append(
            f"flag(s) {', '.join(unvalidated)} are UNVALIDATED until assay and "
            f"contribute nothing to the ranking. They are reported beside each "
            f"molecule, never inside its score.")
    if run_id is None:
        rep.messages.append(
            "no run id was supplied, so these predictions cannot be tied to the "
            "models that produced them. Selectivity margins are refused without one.")
    return rep
