# ALTERNATIVE IMPLEMENTATION -- NOT USED BY THIS REPO'S PIPELINE.
# Category rules (applies_to, hard, soft_floor), the NA evidence tier and a
# SAscore-only profile. It lives in alternatives/category_rules/overlay and is applied
# to a scratch copy of the repo by alternatives/category_rules/run_alt.py.
# Read alternatives/category_rules/README.md first.
"""
Evidence-tiered ranking: desirability, Pareto fronts, and rank stability.

WHY THIS REPLACES A WEIGHTED SUM, RATHER THAN REWEIGHTING ONE.

The procedure this supersedes was a fixed-weight linear composite over six
predicted properties. A leave-one-objective-out ablation found the ordering was
decided entirely by its three worst-behaved terms -- dropping the bias score
replaced 37 of the top 50 members, affinity 16, selectivity 11 -- and not at all
by the three well-behaved ones, which each replaced 0. Underneath all of it, no
molecule in the library fell inside any scoring model's applicability domain.

Reweighting cannot repair that, because the weights were never the problem. The
problem is that unreliable predictions held ranking authority. So:

    TIER A   deterministic, or empirical with a published error   -> ranks
    TIER B   model prediction WITH quantified uncertainty AND the
             query inside the model's domain                      -> ranks, with an interval
    TIER C   out-of-domain, unvalidated, or non-reproducible       -> gate or flag only

Tier placement is a property of the PREDICTION, not the property: the same
affinity model is Tier B for an in-domain molecule and Tier C for an
out-of-domain one, so the final tier is decided here, per molecule.

THREE OUTPUTS, NOT ONE

  * Desirability aggregation (Derringer & Suich 1980) by GEOMETRIC mean, so any
    d = 0 eliminates the compound -- the correct semantics for a hard
    requirement, and the behaviour a weighted sum lacks.
  * Pareto non-dominated sorting, which needs NO weights at all. That is the
    point: it is the ranking that survives the objection that the weights were
    arbitrary.
  * Rank stability by Monte Carlo, because a point rank implies a precision the
    inputs lack. A molecule whose P(top-10) is 0.4 is not a lead, however good
    its mean rank.

Where desirability and Pareto disagree, both are reported. A molecule top-10 by
desirability but on front 4 is a weighting artifact, and surfacing that is the
job.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np


@dataclass
class TierAssignment:
    """The tier one objective reaches for one molecule, and why."""

    objective: str
    declared_tier: str
    effective_tier: str
    reason: str = ""

    @property
    def not_applicable(self) -> bool:
        """The objective's thresholds were not derived for this molecule's class."""
        return self.effective_tier == "NA"

    @property
    def demoted(self) -> bool:
        # NOT APPLICABLE is not a demotion: nothing was downgraded, the objective
        # simply does not speak about this class of molecule.
        return (self.effective_tier != self.declared_tier
                and not self.not_applicable)

    def as_dict(self) -> dict[str, Any]:
        return {"objective": self.objective, "declared_tier": self.declared_tier,
                "effective_tier": self.effective_tier, "demoted": self.demoted,
                "reason": self.reason}


@dataclass
class MoleculeEvidence:
    """Everything known about one molecule, with each number's tier."""

    identifier: str
    values: dict[str, float | None] = field(default_factory=dict)
    intervals: dict[str, tuple[float, float] | None] = field(default_factory=dict)
    tiers: dict[str, TierAssignment] = field(default_factory=dict)
    desirabilities: dict[str, float | None] = field(default_factory=dict)
    gate_failures: tuple[str, ...] = ()
    flags: dict[str, Any] = field(default_factory=dict)
    # Modality of the molecule ("small_molecule" or "peptide"). None means the
    # caller did not declare one, and every objective is treated as applicable.
    category: str | None = None

    @property
    def gated_out(self) -> bool:
        return bool(self.gate_failures)

    def rankable_objectives(self) -> list[str]:
        return [n for n, t in self.tiers.items()
                if t.effective_tier in ("A", "B")
                and self.desirabilities.get(n) is not None]

    def demotions(self) -> list[TierAssignment]:
        return [t for t in self.tiers.values() if t.demoted]

    def not_applicable(self) -> list[TierAssignment]:
        return [t for t in self.tiers.values() if t.not_applicable]


@dataclass
class RankedMolecule:
    identifier: str
    desirability: float | None = None
    desirability_rank: int | None = None
    pareto_front: int | None = None
    n_objectives_used: int = 0
    p_top: dict[int, float] = field(default_factory=dict)
    rank_interval: tuple[int, int] | None = None
    status: str = "ranked"              # ranked | abstained | gated_out
    reasons: list[str] = field(default_factory=list)
    demoted: list[str] = field(default_factory=list)
    not_applicable: list[str] = field(default_factory=list)
    floored: list[str] = field(default_factory=list)
    flags: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {
            "identifier": self.identifier,
            "status": self.status,
            "desirability": self.desirability,
            "desirability_rank": self.desirability_rank,
            "pareto_front": self.pareto_front,
            "n_objectives_used": self.n_objectives_used,
            "p_top_k": {str(k): round(v, 4) for k, v in self.p_top.items()},
            "rank_interval": (list(self.rank_interval) if self.rank_interval
                              else None),
            "tier_demotions": self.demoted,
            "not_applicable": self.not_applicable,
            "soft_floor_applied_to": self.floored,
            "flags": self.flags,
            "reasons": self.reasons,
        }


@dataclass
class EvidenceRankingReport:
    tpp: str = ""
    n_input: int = 0
    molecules: list[RankedMolecule] = field(default_factory=list)
    objectives_used: list[str] = field(default_factory=list)
    tier_c_excluded: list[str] = field(default_factory=list)
    draws: int = 0
    seeds: list[int] = field(default_factory=list)
    stability_max_delta: float | None = None
    messages: list[str] = field(default_factory=list)

    @property
    def ranked(self) -> list[RankedMolecule]:
        return [m for m in self.molecules if m.status == "ranked"]

    @property
    def abstained(self) -> list[RankedMolecule]:
        return [m for m in self.molecules if m.status == "abstained"]

    @property
    def gated_out(self) -> list[RankedMolecule]:
        return [m for m in self.molecules if m.status == "gated_out"]

    @property
    def abstention_rate(self) -> float | None:
        if not self.n_input:
            return None
        return round(len(self.abstained) / self.n_input, 4)

    def as_dict(self) -> dict[str, Any]:
        return {
            "procedure": "evidence_tiered",
            "tpp": self.tpp,
            "n_input": self.n_input,
            "n_ranked": len(self.ranked),
            "n_abstained": len(self.abstained),
            "n_gated_out": len(self.gated_out),
            "abstention_rate": self.abstention_rate,
            "ranking_objectives": self.objectives_used,
            "tier_c_excluded_from_ranking": self.tier_c_excluded,
            "monte_carlo_draws": self.draws,
            "monte_carlo_seeds": self.seeds,
            "stability_max_probability_delta_between_seeds":
                self.stability_max_delta,
            "molecules": [m.as_dict() for m in self.molecules],
            "messages": self.messages,
        }


# ---------------------------------------------------------------------------
def assign_tiers(tpp, identifier: str,
                 values: dict[str, float | None],
                 in_domain: dict[str, bool | None],
                 intervals: dict[str, tuple[float, float] | None] | None = None,
                 category: str | None = None
                 ) -> dict[str, TierAssignment]:
    """Decide each objective's EFFECTIVE tier for one molecule.

    Before any tier is considered, an objective whose thresholds were derived for
    another modality (``applies_to``) is NOT APPLICABLE ("NA") to this molecule.
    That is neither a score of 0 nor a demotion, and the molecule is not scored
    on a borrowed threshold.

    The two demotion rules, both per molecule:
      * a Tier B objective whose query is out of the model's domain becomes C;
      * a Tier B objective with no quantified uncertainty becomes C, because
        "with quantified uncertainty" is half of what Tier B means.
    """
    intervals = intervals or {}
    out: dict[str, TierAssignment] = {}
    for obj in tpp.objectives:
        declared = obj.tier
        if obj.applies_to and category is not None and category not in obj.applies_to:
            out[obj.name] = TierAssignment(
                obj.name, declared, "NA",
                f"thresholds derived for {', '.join(obj.applies_to)}; this "
                f"molecule is {category}")
            continue
        if declared == "A":
            out[obj.name] = TierAssignment(obj.name, "A", "A",
                                           "deterministic or published error")
            continue
        if declared == "C":
            out[obj.name] = TierAssignment(
                obj.name, "C", "C",
                "declared Tier C: out-of-domain, unvalidated or non-reproducible")
            continue
        # Tier B: earn it per molecule.
        dom = in_domain.get(obj.name)
        if dom is not True:
            out[obj.name] = TierAssignment(
                obj.name, "B", "C",
                "out of the model's applicability domain"
                if dom is False else "applicability domain not established")
            continue
        if intervals.get(obj.name) is None:
            out[obj.name] = TierAssignment(
                obj.name, "B", "C",
                "no quantified uncertainty supplied; Tier B requires one")
            continue
        out[obj.name] = TierAssignment(obj.name, "B", "B",
                                       "in domain, with a quantified interval")
    return out


def desirability_scores(tpp, values: dict[str, float | None],
                        tiers: dict[str, TierAssignment]
                        ) -> dict[str, float | None]:
    """Map each ranking-eligible value to d in [0, 1]."""
    out: dict[str, float | None] = {}
    for obj in tpp.objectives:
        if obj.desirability is None:
            continue
        t = tiers.get(obj.name)
        if t is None or t.effective_tier not in ("A", "B"):
            continue
        out[obj.name] = obj.desirability(values.get(obj.name))
    return out


def geometric_mean(ds: Sequence[float]) -> float:
    """Geometric mean. Any zero makes the whole thing zero, by design."""
    arr = np.asarray(list(ds), dtype=float)
    if arr.size == 0:
        return 0.0
    if (arr <= 0).any():
        return 0.0
    return float(np.exp(np.log(arr).mean()))


def weighted_geometric_mean(ds: dict[str, float], weights: dict[str, float],
                            floors: dict[str, float] | None = None) -> float:
    """Derringer-Suich with per-objective weights as exponents.

    Weights still appear -- a desirability aggregation is not weight-free -- but
    they act on values already normalised to [0, 1] against declared, cited
    thresholds, and a zero still eliminates. That is a much weaker dependence
    than a linear composite over raw, differently-scaled predictions, and the
    Pareto ranking beside it needs no weights at all.

    ``floors`` maps a SOFT objective to the lowest desirability it may
    contribute. A soft term then lowers the score without ending it; a hard
    objective (absent from ``floors``) still eliminates on a zero.
    """
    names = [n for n in ds if n in weights and weights[n] > 0]
    if not names:
        return 0.0
    floors = floors or {}
    vals = np.asarray([max(ds[n], floors.get(n, 0.0)) for n in names], dtype=float)
    w = np.asarray([weights[n] for n in names], dtype=float)
    if (vals <= 0).any():
        return 0.0
    return float(np.exp((w * np.log(vals)).sum() / w.sum()))


def soft_floors(tpp) -> dict[str, float]:
    """Floor per soft ranking objective; empty when the profile has none."""
    floor = tpp.soft_floor
    if floor is None:
        return {}
    return {o.name: floor for o in tpp.rank_objectives if not o.hard}


def pareto_fronts(points: np.ndarray) -> np.ndarray:
    """Non-dominated sorting. Rows are molecules, columns maximised objectives.

    Returns a front index per row, 1 = non-dominated. O(n^2) in molecules, which
    is nothing at shortlist scale and keeps the implementation obviously correct.
    """
    n = len(points)
    fronts = np.zeros(n, dtype=int)
    remaining = set(range(n))
    front = 1
    while remaining:
        idx = sorted(remaining)
        current = []
        for i in idx:
            dominated = False
            for j in idx:
                if i == j:
                    continue
                # j dominates i if it is >= everywhere and > somewhere.
                if np.all(points[j] >= points[i]) and np.any(points[j] > points[i]):
                    dominated = True
                    break
            if not dominated:
                current.append(i)
        if not current:            # numerically identical rows; close the loop
            current = idx
        for i in current:
            fronts[i] = front
            remaining.discard(i)
        front += 1
    return fronts


def rank_stability(base_d: dict[str, dict[str, float]],
                   uncertain: dict[str, dict[str, tuple[float, float]]],
                   tpp,
                   ks: Sequence[int] = (5, 10, 25),
                   draws: int = 2000,
                   seed: int = 20261205) -> tuple[dict[str, dict[int, float]],
                                                  dict[str, tuple[int, int]]]:
    """Monte-Carlo the ranking over Tier B uncertainty.

    ``base_d`` maps molecule -> objective -> desirability (the fixed Tier A
    part). ``uncertain`` maps molecule -> objective -> (lo, hi) desirability
    bounds for Tier B terms, which are drawn uniformly from their interval. A
    uniform draw is the honest default: it assumes only the bounds, not a shape
    the interval's provenance does not justify.
    """
    rng = np.random.default_rng(seed)
    names = sorted(base_d)
    weights = {o.name: o.weight for o in tpp.rank_objectives}
    floors = soft_floors(tpp)
    counts = {m: {int(k): 0 for k in ks} for m in names}
    ranks: dict[str, list[int]] = {m: [] for m in names}

    for _ in range(draws):
        scores = []
        for m in names:
            ds = dict(base_d[m])
            for obj, (lo, hi) in uncertain.get(m, {}).items():
                ds[obj] = float(rng.uniform(lo, hi))
            scores.append(weighted_geometric_mean(ds, weights, floors))
        order = np.argsort(-np.asarray(scores), kind="stable")
        for pos, i in enumerate(order, 1):
            m = names[i]
            ranks[m].append(pos)
            for k in ks:
                if pos <= k:
                    counts[m][int(k)] += 1

    p_top = {m: {k: counts[m][k] / draws for k in counts[m]} for m in names}
    interval = {m: (int(np.percentile(r, 5)), int(np.percentile(r, 95)))
                for m, r in ranks.items() if r}
    return p_top, interval


# ---------------------------------------------------------------------------
def run(tpp,
        evidence: list[MoleculeEvidence],
        ks: Sequence[int] = (5, 10, 25),
        draws: int | None = None,
        seeds: Sequence[int] | None = None) -> EvidenceRankingReport:
    """Rank a set under the evidence tiers.

    Molecules are ranked only on objectives whose EFFECTIVE tier is A or B. A
    molecule with no such objective ABSTAINS -- it is not ranked last, and it is
    not scored on its Tier C numbers instead.
    """
    cfg = (tpp.raw.get("ranking") or {})
    stab = cfg.get("stability") or {}
    draws = int(draws if draws is not None else stab.get("draws", 2000))
    seeds = list(seeds if seeds is not None else stab.get("seeds", [20261205]))
    ks = tuple(int(k) for k in (stab.get("k_values") or ks))

    rep = EvidenceRankingReport(tpp=tpp.name, n_input=len(evidence),
                                draws=draws, seeds=seeds)
    rep.objectives_used = [o.name for o in tpp.rank_objectives]
    rep.tier_c_excluded = [o.name for o in tpp.tier_c_objectives]
    weights = {o.name: o.weight for o in tpp.rank_objectives}
    floors = soft_floors(tpp)

    # -- per-molecule classification ---------------------------------------
    rankable: list[MoleculeEvidence] = []
    for ev in evidence:
        m = RankedMolecule(identifier=ev.identifier, flags=dict(ev.flags))
        m.demoted = [f"{t.objective}: B->C ({t.reason})" for t in ev.demotions()]
        m.not_applicable = [f"{t.objective}: {t.reason}"
                            for t in ev.not_applicable()]
        if ev.gated_out:
            m.status = "gated_out"
            m.reasons.append("hard gate: " + ", ".join(ev.gate_failures))
            rep.molecules.append(m)
            continue
        usable = [n for n in ev.rankable_objectives() if weights.get(n, 0) > 0]
        if not usable:
            m.status = "abstained"
            m.reasons.append(
                "no objective reaches Tier A or B with a usable value, so there "
                "is nothing this molecule can be ranked on")
            m.reasons.extend(m.demoted)
            if m.not_applicable:
                m.reasons.append(
                    "NOT APPLICABLE is not a score of 0: the ranking terms were "
                    "derived for another class of molecule, and none were "
                    "borrowed for this one")
                m.reasons.extend(m.not_applicable)
            rep.molecules.append(m)
            continue
        m.n_objectives_used = len(usable)
        rankable.append(ev)
        rep.molecules.append(m)

    by_id = {m.identifier: m for m in rep.molecules}

    if not rankable:
        rep.messages.append(
            "NOTHING COULD BE RANKED. Every molecule either failed a hard gate or "
            "had no objective reaching Tier A or B. That is a result about the "
            "evidence, not a failure of the procedure -- and the legacy composite "
            "ranked all of them anyway, which is the point of the comparison.")
        return rep

    # -- desirability -------------------------------------------------------
    base_d: dict[str, dict[str, float]] = {}
    uncertain: dict[str, dict[str, tuple[float, float]]] = {}
    for ev in rankable:
        ds: dict[str, float] = {}
        unc: dict[str, tuple[float, float]] = {}
        for name in ev.rankable_objectives():
            if weights.get(name, 0) <= 0:
                continue
            d = ev.desirabilities[name]
            ds[name] = float(d)
            iv = ev.intervals.get(name)
            obj = next((o for o in tpp.objectives if o.name == name), None)
            if iv is not None and obj is not None and obj.desirability is not None:
                lo_d = obj.desirability(iv[0])
                hi_d = obj.desirability(iv[1])
                if lo_d is not None and hi_d is not None:
                    unc[name] = (min(lo_d, hi_d), max(lo_d, hi_d))
        base_d[ev.identifier] = ds
        if unc:
            uncertain[ev.identifier] = unc
        m = by_id[ev.identifier]
        m.floored = sorted(n for n, d in ds.items()
                           if n in floors and d < floors[n])
        m.desirability = round(weighted_geometric_mean(ds, weights, floors), 6)

    ordered = sorted((m for m in rep.molecules if m.desirability is not None),
                     key=lambda m: (-m.desirability, m.identifier))
    previous = None
    for i, m in enumerate(ordered, 1):
        if previous is not None and m.desirability == previous.desirability:
            m.desirability_rank = previous.desirability_rank
        else:
            m.desirability_rank = i
        previous = m

    # Reorder the report itself, so `.ranked` is in RANKING order rather than
    # input order. Without this every consumer that reads `.ranked` as an
    # ordering silently gets the input order instead -- which inflates any
    # agreement statistic against a procedure whose input order it shares, and
    # makes an ablation look like it changed nothing.
    rest = [m for m in rep.molecules if m.desirability is None]
    rep.molecules = ordered + rest

    # Ties are not an ordering. Many molecules sharing one desirability means the
    # positions between them were decided by the identifier tie-break, not by
    # evidence, and a reader must not take rank 7 to be better than rank 12.
    from collections import Counter
    counts = Counter(round(m.desirability, 6) for m in ordered)
    tied = {d: n for d, n in counts.items() if n > 1}
    if tied:
        biggest = max(tied.items(), key=lambda kv: kv[1])
        rep.messages.append(
            f"TIES: {sum(tied.values())} of {len(ordered)} ranked molecules share "
            f"a desirability with at least one other, the largest group being "
            f"{biggest[1]} molecules at d={biggest[0]:.4f}. Tied molecules "
            f"share a rank and appear in identifier order.")

    # -- Pareto -------------------------------------------------------------
    if (cfg.get("pareto") or {}).get("enabled", True):
        ids = [ev.identifier for ev in rankable]
        obj_names = [n for n in rep.objectives_used
                     if all(n in base_d[i] for i in ids)]
        if obj_names:
            pts = np.array([[base_d[i][n] for n in obj_names] for i in ids],
                           dtype=float)
            for i, front in zip(ids, pareto_fronts(pts)):
                by_id[i].pareto_front = int(front)
        else:
            rep.messages.append(
                "no objective is present for every rankable molecule, so no "
                "Pareto front could be computed over a common objective set.")

    # -- stability ----------------------------------------------------------
    results = [rank_stability(base_d, uncertain, tpp, ks, draws, seed)
               for seed in seeds] if uncertain else []
    if results:
        p_top, interval = results[0]
        for m_id, probabilities in p_top.items():
            by_id[m_id].p_top = {k: round(v, 4) for k, v in probabilities.items()}
            by_id[m_id].rank_interval = interval.get(m_id)
    if len(results) > 1:
        deltas = [abs(results[0][0][m][k] - results[1][0][m][k])
                  for m in results[0][0] for k in results[0][0][m]]
        rep.stability_max_delta = round(max(deltas), 4) if deltas else 0.0
        tol = 0.01
        if rep.stability_max_delta is not None and rep.stability_max_delta > tol:
            rep.messages.append(
                f"Monte-Carlo probabilities move by up to "
                f"{rep.stability_max_delta:.3f} between seeds, above the "
                f"{tol:.2f} tolerance. Raise draws above {draws} before quoting "
                f"any P(top-k).")
        else:
            rep.messages.append(
                f"Monte-Carlo probabilities are stable to "
                f"{rep.stability_max_delta:.3f} across {len(seeds)} seeds at "
                f"{draws} draws (tolerance {tol:.2f}), so the P(top-k) values "
                f"below are reproducible rather than one draw's artifact.")
    if not uncertain:
        rep.messages.append(
            "No ranking objective supplied an interval, so there was no "
            "uncertainty to propagate. Top-k probabilities are omitted.")

    # -- disagreement between the two rankings ------------------------------
    disagree = [m for m in rep.ranked
                if m.desirability_rank is not None and m.pareto_front is not None
                and m.desirability_rank <= 10 and m.pareto_front >= 3]
    if disagree:
        rep.messages.append(
            "DESIRABILITY AND PARETO DISAGREE for "
            + ", ".join(f"{m.identifier} (desirability #{m.desirability_rank}, "
                        f"front {m.pareto_front})" for m in disagree[:5])
            + ". A molecule high by desirability but on a deep front owes its "
              "position to the weights, not to dominance. Treat it as a "
              "weighting artifact.")

    n_na = sum(1 for m in rep.molecules if m.not_applicable)
    if n_na:
        rep.messages.append(
            f"NOT APPLICABLE: {n_na} of {rep.n_input} molecules fall outside the "
            f"class some ranking objective's thresholds were derived for. They "
            f"are not scored 0 on it and not scored on a borrowed threshold.")
    n_floored = sum(1 for m in rep.ranked if m.floored)
    if n_floored:
        rep.messages.append(
            f"SOFT FLOOR: {n_floored} of {len(rep.ranked)} ranked molecules had a "
            f"soft objective lifted to the floor of {tpp.soft_floor} instead of "
            f"eliminating them. The floor is a declared judgement; check that the "
            f"order does not depend on it.")
    used = {m.n_objectives_used for m in rep.ranked}
    if len(used) > 1:
        rep.messages.append(
            "Ranked molecules were scored on different numbers of objectives "
            f"({sorted(used)}), so their desirabilities are not strictly "
            "comparable. Read the order across categories with that in mind.")

    n_demoted = sum(1 for m in rep.molecules if m.demoted)
    if n_demoted:
        rep.messages.append(
            f"{n_demoted} of {rep.n_input} molecules had a Tier B objective "
            f"demoted to Tier C. The commonest cause is the applicability "
            f"domain: a prediction from a model that has never seen anything "
            f"like the query is not an uncertain estimate, it is an "
            f"extrapolation, and it gets no ranking authority.")
    if rep.abstention_rate:
        rep.messages.append(
            f"ABSTENTION RATE {100 * rep.abstention_rate:.1f}% "
            f"({len(rep.abstained)} of {rep.n_input}). These molecules have no "
            f"score at all; they are not ranked low.")
    return rep
