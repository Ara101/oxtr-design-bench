"""Compare both ranking procedures on the same released score tables."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np
from scipy import stats

from .audit import applicability
from .ingest.shortlist import Shortlist
from .triage import evidence, legacy

# The propagated quadrature error of the two models a selectivity margin is a
# difference of, measured in the source project. A margin threshold set at the
# size of one model's error is not a margin.
SELECTIVITY_SIGMA = 1.03
NOMINAL_MARGIN_LOG10 = 1.0          # "10-fold selectivity"


def _show(d: dict[str, Any] | None) -> str:
    if not d or d.get("delta") is None:
        return "not available"
    sd = f" +/- {d['sd']:.3f}" if d.get("sd") is not None else ""
    return f"{d['delta']:+.3f}{sd} (n={d.get('n')}) -> {d.get('verdict')}"


@dataclass
class Comparison:
    legacy_order: list[str] = field(default_factory=list)
    new_order: list[str] = field(default_factory=list)
    spearman: float | None = None
    spearman_n: int = 0
    overlap: dict[int, int] = field(default_factory=dict)
    overlap_bounds: dict[int, tuple[int, int]] = field(default_factory=dict)
    stored_legacy_top10_overlap: int | None = None
    survivors_rankable: int = 0
    survivors_top10: int = 0
    legacy_abstention: float = 0.0
    new_abstention: float | None = None
    legacy_ablation: list[dict[str, Any]] = field(default_factory=list)
    new_ablation: list[dict[str, Any]] = field(default_factory=list)
    threshold: dict[str, Any] = field(default_factory=dict)
    ablation_k: int = 10
    replicates: dict[str, Any] = field(default_factory=dict)
    genotypes: dict[str, Any] = field(default_factory=dict)
    predictions: list[dict[str, Any]] = field(default_factory=list)
    messages: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "spearman_rho": self.spearman,
            "spearman_n": self.spearman_n,
            "top_k_overlap": {str(k): v for k, v in self.overlap.items()},
            "top_k_overlap_bounds": {str(k): v for k, v in self.overlap_bounds.items()},
            "stored_legacy_top10_overlap_id_order": self.stored_legacy_top10_overlap,
            "survivors_rankable": self.survivors_rankable,
            "survivors_in_new_top10": self.survivors_top10,
            "abstention_rate_legacy": self.legacy_abstention,
            "abstention_rate_redesigned": self.new_abstention,
            "ablation_k": self.ablation_k,
            "ablation_legacy": self.legacy_ablation,
            "ablation_redesigned": self.new_ablation,
            "threshold_arithmetic": self.threshold,
            "replicate_verdicts": self.replicates,
            "genotype_verdicts": self.genotypes,
            "predictions": self.predictions,
            "messages": self.messages,
        }


# ---------------------------------------------------------------------------
def build_evidence(tpp, sl: Shortlist,
                   domain: dict[str, bool | None],
                   affinity_sigma: float = 0.73) -> list[evidence.MoleculeEvidence]:
    """Assemble per-molecule evidence with each objective's value and interval.

    ``affinity_sigma`` is the OXTR model's own independent-test RMSE (0.73 log
    units), used as its 90% interval half-width via 1.645 sigma. A model's
    reported error is the only defensible interval here; inventing a narrower one
    would manufacture Tier B eligibility.
    """
    out: list[evidence.MoleculeEvidence] = []
    for c in sl.candidates:
        cid = c["candidate_id"]
        pred = sl.predicted.get(cid, {})
        values: dict[str, float | None] = {
            "qed": c["qed"],
            "synthetic_accessibility": c["sascore"],
            "aqueous_solubility": c["logs"],
            "oral_absorption_shape": c["tpsa"],
            "oxtr_affinity": pred.get("pred_affinity"),
            "pathway_bias": pred.get("bias_score"),
            "selectivity_margin_v1ar": pred.get("pred_selectivity_v1ar"),
        }
        intervals: dict[str, tuple[float, float] | None] = {}
        aff = values.get("oxtr_affinity")
        if aff is not None:
            half = 1.645 * affinity_sigma
            intervals["oxtr_affinity"] = (aff - half, aff + half)

        in_domain: dict[str, bool | None] = {"oxtr_affinity": domain.get(cid)}

        gate_failures: list[str] = []
        if not c["pains_pass"]:
            gate_failures.append("PAINS alert")

        # The released candidates are small molecules, so the oral small-molecule
        # thresholds apply to them. Declaring it is what lets a peptide be marked
        # not applicable instead of scored on thresholds it was never measured on.
        ev = evidence.MoleculeEvidence(
            identifier=cid, values=values, intervals=intervals,
            category="small_molecule",
            gate_failures=tuple(gate_failures),
            flags={"bias_score": pred.get("bias_score"),
                   "pred_selectivity_v1ar": pred.get("pred_selectivity_v1ar"),
                   "pred_affinity_tier_c_value": aff})
        ev.tiers = evidence.assign_tiers(tpp, cid, values, in_domain, intervals,
                                          category="small_molecule")
        ev.desirabilities = evidence.desirability_scores(tpp, values, ev.tiers)
        out.append(ev)
    return out


def measure_domain(sl: Shortlist) -> tuple[dict[str, bool | None], dict[str, Any]]:
    """Is each candidate inside the affinity model's applicability domain?

    Measured against the model's own training set with the self-calibrated
    floor: the 5th percentile of that set's own leave-one-out nearest-neighbour
    similarity. A query below it is less well supported than the training data
    itself.
    """
    from .modality import get as get_modality

    sm = get_modality("small_molecule")
    train = sm.represent_many([{"smiles": s} for s in sl.train_smiles])
    query = sm.represent_many([{"smiles": c["smiles"], "name": c["candidate_id"]}
                               for c in sl.candidates])
    rep = applicability.audit_applicability(sm, query, {"OXTR": train})
    flags = {r["identifier"]: bool(r["in_domain"]) for r in rep.per_query}
    return flags, rep.as_dict()


def legacy_inputs(sl: Shortlist) -> dict[str, dict[str, Any]]:
    merged: dict[str, dict[str, Any]] = {}
    for c in sl.candidates:
        cid = c["candidate_id"]
        pred = sl.predicted.get(cid, {})
        merged[cid] = {
            "qed": c["qed"], "sascore": c["sascore"],
            "pred_affinity": pred.get("pred_affinity"),
            "bias_score": pred.get("bias_score"),
            "pred_selectivity_min_counter": pred.get("pred_selectivity_min_counter"),
            "legacy_overall_rl_score": pred.get("legacy_overall_rl_score"),
        }
    return merged


def ablate_redesign(tpp, ev_list: list[evidence.MoleculeEvidence],
                    k: int = 50, draws: int = 200) -> list[dict[str, Any]]:
    """Leave-one-objective-out on the redesigned procedure.

    Dropping a Tier C objective must change nothing, because Tier C has no
    ranking authority. Dropping a Tier A one must change something, or the
    redesign is insensitive to its own inputs rather than robust.
    """
    import copy

    base = evidence.run(tpp, ev_list, draws=draws, seeds=[20261205])
    base_order = [(m.identifier, m.desirability_rank) for m in base.ranked]
    base_top = [m.identifier for m in base.ranked][:k]
    base_set = set(base_top)

    rows = []
    for obj in tpp.objectives:
        if obj.role == "gate":
            continue
        alt_tpp = copy.deepcopy(tpp)
        kept = tuple(o for o in alt_tpp.objectives if o.name != obj.name)
        # Renormalise the remaining ranking weights so the comparison is between
        # two valid profiles rather than between a profile and a broken one.
        total = sum(o.weight for o in kept if o.role == "rank")
        if total > 0:
            kept = tuple(
                type(o)(**{**o.__dict__, "weight": o.weight / total})
                if o.role == "rank" else o for o in kept)
        object.__setattr__(alt_tpp, "objectives", kept)

        alt_ev = []
        for ev in ev_list:
            e2 = copy.deepcopy(ev)
            e2.tiers.pop(obj.name, None)
            e2.desirabilities.pop(obj.name, None)
            alt_ev.append(e2)
        alt = evidence.run(alt_tpp, alt_ev, draws=draws, seeds=[20261205])
        alt_set = set(m.identifier for m in alt.ranked[:k])
        rows.append({
            "objective_dropped": obj.name,
            "tier": obj.tier,
            "role": obj.role,
            "top_k": k,
            "members_replaced": len(base_set - alt_set),
            "order_changed": base_order != [
                (m.identifier, m.desirability_rank) for m in alt.ranked],
        })
    rows.sort(key=lambda r: (-r["members_replaced"], r["objective_dropped"]))
    return rows


def threshold_arithmetic(sl: Shortlist) -> dict[str, Any]:
    """How many clear a 2-sigma selectivity margin, rather than the nominal cut."""
    vals = [(c["candidate_id"],
             (sl.predicted.get(c["candidate_id"]) or {}).get(
                 "pred_selectivity_min_counter"))
            for c in sl.candidates]
    present = [(cid, float(v)) for cid, v in vals if v is not None]
    n = len(present)
    two_sigma = 2.0 * SELECTIVITY_SIGMA
    nominal_pass = [cid for cid, v in present if v >= NOMINAL_MARGIN_LOG10]
    two_sigma_pass = [cid for cid, v in present if v >= two_sigma]
    return {
        "n_with_a_margin": n,
        "sigma_log_units": SELECTIVITY_SIGMA,
        "nominal_threshold_log_units": NOMINAL_MARGIN_LOG10,
        "nominal_threshold_in_sigma": round(
            NOMINAL_MARGIN_LOG10 / SELECTIVITY_SIGMA, 3),
        "n_passing_nominal": len(nominal_pass),
        "two_sigma_threshold_log_units": round(two_sigma, 3),
        "n_passing_two_sigma": len(two_sigma_pass),
        "note": (
            "These counts apply two cutoffs to inherited scores. The 2-sigma "
            "cut uses an assumed error scale, without calibration for the "
            "minimum across counter-targets. Candidate selectivity requires "
            "traceable predictions and independent validation."),
    }


def replicate_verdicts(sl: Shortlist) -> dict[str, Any]:
    """Dual-state resolvability per candidate, for predictions P5 and P6.

    Delta is ACTIVE minus INACTIVE, so negative means the ligand prefers the
    active state. The pair order is explicit because reversing it inverts every
    conclusion while still producing plausible numbers.
    """
    from .audit import replicates as rep_mod
    from .ingest.shortlist import to_replicate_scores

    scores = to_replicate_scores(sl.replicates)
    rep = rep_mod.audit_replicates(scores, requested=5,
                                   conditions=("active", "inactive"))
    out = {d.name: {"delta": d.mean, "sd": d.sd, "n": d.n, "verdict": d.verdict}
           for d in rep.deltas}
    return {"per_candidate": out, "noise_floor": rep.noise_floor,
            "n_resolved": sum(1 for d in rep.deltas if d.verdict == "resolved"),
            "n_total": len(rep.deltas)}


def genotype_verdicts(sl: Shortlist, conformer_floor: float | None) -> dict[str, Any]:
    """Genotype effects against the same-sequence null, for prediction P8."""
    from .audit import null_models
    from .ingest.shortlist import to_null_inputs

    reference, groups, notes = to_null_inputs(sl.genotypes)
    rep = null_models.audit_null(reference, groups,
                                 conformer_floor=conformer_floor)
    return {"verdict": rep.verdict,
            "null": rep.null.as_dict() if rep.null else None,
            "effects": [e.as_dict() for e in rep.effects],
            "notes": notes}


def top_k_overlap_bounds(reference: Sequence[str],
                         ranked: Sequence[evidence.RankedMolecule],
                         k: int) -> tuple[int, int]:
    """Possible overlaps as the redesigned tie at position k is resolved."""
    reference_top = set(reference[:k])
    if len(ranked) <= k:
        count = sum(m.identifier in reference_top for m in ranked)
        return count, count
    cutoff = ranked[k - 1].desirability
    fixed = [m.identifier for m in ranked if m.desirability > cutoff]
    tied = [m.identifier for m in ranked if m.desirability == cutoff]
    fixed_hits = len(reference_top.intersection(fixed))
    tied_hits = len(reference_top.intersection(tied))
    slots = k - len(fixed)
    return (fixed_hits + max(0, slots - (len(tied) - tied_hits)),
            fixed_hits + min(slots, tied_hits))


def run(tpp, sl: Shortlist, draws: int = 2000,
        seeds: Sequence[int] | None = None) -> tuple[Comparison,
                                                     evidence.EvidenceRankingReport,
                                                     legacy.LegacyRanking,
                                                     dict[str, Any]]:
    cmp = Comparison()

    domain, domain_report = measure_domain(sl)
    ev_list = build_evidence(tpp, sl, domain)
    new = evidence.run(tpp, ev_list, draws=draws, seeds=seeds)
    old = legacy.rank(legacy_inputs(sl))

    cmp.legacy_order = old.order
    cmp.new_order = [m.identifier for m in new.ranked]
    cmp.legacy_abstention = 0.0
    cmp.new_abstention = new.abstention_rate

    # 1. Spearman over molecules both procedures rank
    scores = {m.identifier: m.desirability for m in new.ranked}
    shared = [i for i in old.order if i in scores]
    cmp.spearman_n = len(shared)
    if len(shared) >= 3 and len({scores[i] for i in shared}) > 1:
        rho = stats.spearmanr([old.scores[i] for i in shared],
                             [scores[i] for i in shared]).statistic
        if np.isfinite(rho):
            cmp.spearman = round(float(rho), 4)

    # 2. top-k overlap
    for k in (5, 10, 25):
        cmp.overlap[k] = len(set(old.top(k)) & set(cmp.new_order[:k]))
        cmp.overlap_bounds[k] = top_k_overlap_bounds(old.order, new.ranked, k)

    source_ranks = [c.get("legacy_final_rank") for c in sl.candidates]
    if all(r is not None and np.isfinite(r) for r in source_ranks):
        source_order = sorted(sl.candidates, key=lambda c: c["legacy_final_rank"])
        cmp.stored_legacy_top10_overlap = len(
            {c["candidate_id"] for c in source_order[:10]} & set(cmp.new_order[:10]))

    # 3. survivors
    cmp.survivors_rankable = len(shared)
    cmp.survivors_top10 = len(set(old.top(50)) & set(cmp.new_order[:10]))

    # 5. ablation, both
    # k must be a PROPER subset of the set, or membership cannot change and
    # the ablation is structurally incapable of showing anything.
    abl_k = max(5, min(10, len(sl.ids) // 3))
    cmp.ablation_k = abl_k
    cmp.legacy_ablation = legacy.ablate(legacy_inputs(sl), k=abl_k)
    cmp.new_ablation = ablate_redesign(tpp, ev_list, k=abl_k, draws=200)

    # 6. threshold arithmetic
    cmp.threshold = threshold_arithmetic(sl)

    # -- replicate and genotype verdicts, for P5, P6 and P8 ---------------
    rv = replicate_verdicts(sl)
    gv = genotype_verdicts(sl, rv.get("noise_floor"))
    rank08 = rv["per_candidate"].get("rank08")
    rank16 = rv["per_candidate"].get("rank16")
    active_resolved = [name for name, d in rv["per_candidate"].items()
                       if d["verdict"] == "resolved" and d["delta"] < 0]
    cmp.replicates = rv
    cmp.genotypes = gv

    # -- the pre-registered predictions -----------------------------------
    tier_c = {o.name for o in tpp.tier_c_objectives}
    c_rows = [r for r in cmp.new_ablation if r["objective_dropped"] in tier_c]
    a_rows = [r for r in cmp.new_ablation if r["tier"] == "A" and r["role"] == "rank"]
    c_changed = sum(r["order_changed"] for r in c_rows)
    a_changed = sum(r["order_changed"] for r in a_rows)

    n_demoted = sum(1 for m in new.molecules if m.demoted)
    cmp.predictions = [
        {"id": "P1", "claim": "dropping a Tier C objective leaves shared ranks unchanged",
         "observed": f"{c_changed} of {len(c_rows)} ablations changed the order",
         "holds": c_changed == 0 if c_rows else None,
         "kind": "implementation correctness"},
        {"id": "P2", "claim": "at least one Tier A ablation changes shared ranks",
         "observed": f"{a_changed} of {len(a_rows)} ablations changed the order",
         "holds": a_changed > 0 if a_rows else None,
         "kind": "implementation correctness"},
        {"id": "P3", "claim": "most or all of the shortlist cannot be ranked on "
                              "Tier B evidence",
         "observed": f"{n_demoted} of {len(sl.ids)} molecules had a Tier B "
                     f"objective demoted to Tier C; "
                     f"{domain_report.get('joint_in_domain')} of "
                     f"{domain_report.get('n_queries')} are in domain",
         "holds": n_demoted >= 0.9 * len(sl.ids),
         "kind": "finding"},
        {"id": "P4", "claim": "top-k overlap is low at k = 5 and 10",
         "observed": ", ".join(
             f"{low}–{high} of {k}" for k, (low, high) in cmp.overlap_bounds.items()
             if k in (5, 10)),
         "holds": (cmp.overlap_bounds[5][1] <= 2 and cmp.overlap_bounds[10][1] <= 5),
         "kind": "finding"},
        {"id": "P5", "claim": "rank08 fails on replication (unresolved)",
         "observed": (f"rank08 delta "
                      f"{_show(rv['per_candidate'].get('rank08'))}"),
         "holds": (None if not rank08 or rank08["n"] < 2
                   else rank08["verdict"] == "unresolved"),
         "kind": "finding"},
        {"id": "P6", "claim": "only rank16 passes the active-state heuristic",
         "observed": (f"rank16 delta "
                      f"{_show(rv['per_candidate'].get('rank16'))}"),
         "holds": (None if not rank16 or rank16["n"] < 2
                   else active_resolved == ["rank16"]),
         "kind": "finding"},
        {"id": "P8", "claim": "genotype effects are CONFOUNDED or within prediction noise",
         "observed": (
             f"{sum(1 for e in gv['effects'] if e['verdict'] in ('CONFOUNDED', 'within prediction noise'))}"
             f" of {len(gv['effects'])} effects within the same-sequence null "
             f"(max |delta| with no cause: "
             f"{(gv.get('null') or {}).get('max_abs_delta')})"),
         "holds": all(e["verdict"] in ("CONFOUNDED", "within prediction noise",
                                       "within conformer noise")
                      for e in gv["effects"]) if gv["effects"] else None,
         "kind": "finding"},
        {"id": "P7", "claim": "near zero candidates clear a 2-sigma selectivity margin",
         "observed": f"{cmp.threshold['n_passing_two_sigma']} of "
                     f"{cmp.threshold['n_with_a_margin']} at 2 sigma "
                     f"({cmp.threshold['two_sigma_threshold_log_units']} log units), "
                     f"against {cmp.threshold['n_passing_nominal']} at the nominal cut",
         "holds": (cmp.threshold["n_passing_two_sigma"] <= 2
                   if cmp.threshold["n_with_a_margin"] else None),
         "kind": "finding"},
    ]
    return cmp, new, old, domain_report
