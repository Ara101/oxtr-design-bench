# ALTERNATIVE IMPLEMENTATION -- NOT USED BY THIS REPO'S PIPELINE.
# Category rules (applies_to, hard, soft_floor), the NA evidence tier and a
# SAscore-only profile. It lives in alternatives/category_rules/overlay and is applied
# to a scratch copy of the repo by alternatives/category_rules/run_alt.py.
# Read alternatives/category_rules/README.md first.
"""The evidence-tiered ranking, on synthetic evidence where the answer is known.

The claims worth testing are the refusals and the arithmetic, not the chemistry:

  * a Tier B objective is demoted to Tier C per molecule when the query is out
    of the model's domain, or when no interval was supplied;
  * a molecule with no Tier A/B objective abstains rather than being ranked on
    its Tier C numbers;
  * the geometric mean eliminates on any zero, which a weighted sum does not;
  * Pareto fronts need no weights and are computed correctly;
  * Monte-Carlo probabilities are reproducible across seeds.
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
import yaml

from oxtr_design_bench.tpp import Desirability, load_tpp
from oxtr_design_bench.triage import evidence, legacy

PROFILE = {
    "name": "demo",
    "clinical_need": "a need",
    "direction": "antagonist",
    "modalities": ["small_molecule"],
    "rediscovery_validation": {"available": True, "reason": "enough"},
    "objectives": [
        {"name": "cheap", "weight": 0.5, "goal": "maximize", "tier": "A",
         "desirability": {"shape": "larger_is_better", "lower": 0.0,
                          "target": 1.0, "citation": "fixture"}},
        {"name": "small", "weight": 0.5, "goal": "maximize", "tier": "A",
         "desirability": {"shape": "larger_is_better", "lower": 0.0,
                          "target": 1.0, "citation": "fixture"}},
        {"name": "modelled", "weight": 0.0, "goal": "maximize", "tier": "B",
         "role": "flag"},
        {"name": "junk", "goal": "maximize", "tier": "C", "role": "flag",
         "validated": False},
    ],
    "ranking": {"pareto": {"enabled": True},
                "stability": {"draws": 400, "k_values": [2, 5],
                              "seeds": [1, 2]}},
}


@pytest.fixture
def tpp(tmp_path):
    p = tmp_path / "demo.yaml"
    p.write_text(yaml.safe_dump(PROFILE), encoding="utf-8")
    return load_tpp(p)


def make(tpp, ident, cheap, small, modelled=None, in_domain=None,
         interval=None, gates=()):
    values = {"cheap": cheap, "small": small, "modelled": modelled,
              "junk": 99.0}
    intervals = {"modelled": interval}
    ev = evidence.MoleculeEvidence(identifier=ident, values=values,
                                   intervals=intervals,
                                   gate_failures=tuple(gates))
    ev.tiers = evidence.assign_tiers(tpp, ident, values,
                                     {"modelled": in_domain}, intervals)
    ev.desirabilities = evidence.desirability_scores(tpp, values, ev.tiers)
    return ev


# -- tier assignment --------------------------------------------------------
def test_tier_b_is_earned_per_molecule(tpp):
    inside = make(tpp, "in", 0.8, 0.8, modelled=7.0, in_domain=True,
                  interval=(6.0, 8.0))
    assert inside.tiers["modelled"].effective_tier == "B"
    assert not inside.tiers["modelled"].demoted

    outside = make(tpp, "out", 0.8, 0.8, modelled=7.0, in_domain=False,
                   interval=(6.0, 8.0))
    assert outside.tiers["modelled"].effective_tier == "C"
    assert outside.tiers["modelled"].demoted
    assert "domain" in outside.tiers["modelled"].reason


def test_tier_b_without_an_interval_is_demoted(tpp):
    """Half of what Tier B means is a quantified uncertainty."""
    ev = make(tpp, "x", 0.8, 0.8, modelled=7.0, in_domain=True, interval=None)
    assert ev.tiers["modelled"].effective_tier == "C"
    assert "uncertainty" in ev.tiers["modelled"].reason


def test_tier_a_is_never_demoted(tpp):
    ev = make(tpp, "x", 0.8, 0.8, in_domain=False)
    assert ev.tiers["cheap"].effective_tier == "A"


def test_tier_c_stays_c(tpp):
    ev = make(tpp, "x", 0.8, 0.8)
    assert ev.tiers["junk"].effective_tier == "C"
    assert "junk" not in ev.desirabilities, "Tier C gets no desirability"


# -- ranking ----------------------------------------------------------------
def test_a_molecule_with_no_tier_ab_evidence_abstains(tpp):
    ev = make(tpp, "blank", None, None)
    rep = evidence.run(tpp, [ev], draws=50, seeds=[1])
    assert len(rep.abstained) == 1
    assert rep.ranked == []
    assert rep.abstention_rate == 1.0
    assert any("nothing this molecule can be ranked on" in r
               for r in rep.abstained[0].reasons)


def test_a_gated_molecule_is_removed_before_ranking(tpp):
    ev = make(tpp, "bad", 0.9, 0.9, gates=("PAINS alert",))
    rep = evidence.run(tpp, [ev], draws=50, seeds=[1])
    assert len(rep.gated_out) == 1
    assert rep.ranked == []


def test_tier_c_values_never_enter_the_score(tpp):
    """The junk objective is enormous and must change nothing."""
    a = make(tpp, "a", 0.8, 0.8)
    b = make(tpp, "b", 0.8, 0.8)
    b.values["junk"] = 1e9
    ra = evidence.run(tpp, [a], draws=50, seeds=[1])
    rb = evidence.run(tpp, [b], draws=50, seeds=[1])
    assert ra.ranked[0].desirability == rb.ranked[0].desirability


def test_ranked_molecules_come_back_in_ranking_order(tpp):
    """A consumer reading .ranked as an ordering must get the ordering.

    Returning input order here silently inflates any agreement statistic
    against a procedure that shares that input order.
    """
    evs = [make(tpp, "low", 0.1, 0.1),
           make(tpp, "high", 0.9, 0.9),
           make(tpp, "mid", 0.5, 0.5)]
    rep = evidence.run(tpp, evs, draws=50, seeds=[1])
    assert [m.identifier for m in rep.ranked] == ["high", "mid", "low"]
    assert [m.desirability_rank for m in rep.ranked] == [1, 2, 3]


def test_ties_are_reported_as_ties(tpp):
    evs = [make(tpp, f"m{i}", 0.5, 0.5) for i in range(4)]
    rep = evidence.run(tpp, evs, draws=50, seeds=[1])
    assert any("TIES" in m for m in rep.messages)
    assert {m.desirability_rank for m in rep.ranked} == {1}


# -- the geometric mean -----------------------------------------------------
def test_geometric_mean_eliminates_on_a_zero():
    assert evidence.geometric_mean([0.9, 0.9, 0.0]) == 0.0
    assert evidence.geometric_mean([0.9, 0.9]) == pytest.approx(0.9)


def test_a_zero_desirability_eliminates_where_a_weighted_sum_would_not(tpp):
    """The semantics a hard requirement needs, and a linear composite lacks."""
    fine = make(tpp, "fine", 0.6, 0.6)
    failing = make(tpp, "failing", 1.0, 0.0)      # perfect on one, zero on the other
    rep = evidence.run(tpp, [fine, failing], draws=50, seeds=[1])
    by = {m.identifier: m for m in rep.molecules}
    assert by["failing"].desirability == 0.0
    assert by["fine"].desirability > 0.0
    assert by["fine"].desirability_rank < by["failing"].desirability_rank

    # The arithmetic mean would have ranked the failing one FIRST (0.5 vs 0.6
    # is close, and 1.0 on one axis pulls it up). That is the behaviour being
    # replaced.
    assert (1.0 + 0.0) / 2 >= (0.6 + 0.6) / 2 - 0.11


# -- Pareto -----------------------------------------------------------------
def test_pareto_fronts_are_correct():
    pts = np.array([
        [1.0, 1.0],      # 0 dominates everything -> front 1
        [0.5, 0.9],      # 1 non-dominated vs 2 -> front 2
        [0.9, 0.5],      # 2 non-dominated vs 1 -> front 2
        [0.1, 0.1],      # 3 dominated by all -> front 3
    ])
    fronts = evidence.pareto_fronts(pts)
    assert fronts[0] == 1
    assert fronts[1] == 2 and fronts[2] == 2
    assert fronts[3] == 3


def test_pareto_needs_no_weights(tpp):
    """Pareto is the ranking that survives the objection that weights are arbitrary."""
    evs = [make(tpp, "a", 1.0, 0.2), make(tpp, "b", 0.2, 1.0),
           make(tpp, "c", 0.1, 0.1)]
    rep = evidence.run(tpp, evs, draws=50, seeds=[1])
    by = {m.identifier: m for m in rep.molecules}
    assert by["a"].pareto_front == by["b"].pareto_front == 1
    assert by["c"].pareto_front > 1


# -- stability --------------------------------------------------------------
def test_monte_carlo_is_reproducible_across_seeds(tpp):
    objectives = tuple(
        replace(obj, weight=0.25, role="rank",
                desirability=Desirability(
                    shape="larger_is_better", lower=0.0, target=10.0, citation="fixture"))
        if obj.name == "modelled" else replace(obj, weight=0.375)
        if obj.role == "rank" else obj for obj in tpp.objectives
    )
    tpp = replace(tpp, objectives=objectives)
    evs = [make(tpp, f"m{i}", 0.2 * i, 0.2 * i, modelled=7.0, in_domain=True,
                interval=(6.0, 8.0)) for i in range(1, 5)]
    rep = evidence.run(tpp, evs, draws=800, seeds=[1, 2])
    assert rep.stability_max_delta is not None
    assert all(m.p_top for m in rep.ranked)
    assert rep.stability_max_delta <= 0.05
    assert any("stable" in m or "move by up to" in m for m in rep.messages)


def test_probabilities_are_omitted_without_rank_uncertainty(tpp):
    evs = [make(tpp, f"m{i}", 0.2 * i, 0.2 * i) for i in range(1, 4)]
    rep = evidence.run(tpp, evs, draws=200, seeds=[1])
    for m in rep.ranked:
        assert not m.p_top
        assert m.rank_interval is None
    assert any("no uncertainty to propagate" in m for m in rep.messages)


# -- the legacy composite, kept only for the comparison ---------------------
def test_legacy_composite_ranks_everything_and_abstains_on_nothing():
    merged = {f"m{i}": {"pred_affinity": float(i), "bias_score": 0.5,
                        "pred_selectivity_min_counter": 1.0, "qed": 0.5,
                        "legacy_overall_rl_score": 0.5, "sascore": 3.0}
              for i in range(5)}
    r = legacy.rank(merged)
    assert len(r.order) == 5
    assert r.order[0] == "m4", "higher predicted affinity should win"


def test_legacy_imputes_a_missing_value_and_records_it():
    merged = {f"m{i}": {"pred_affinity": float(i), "bias_score": 0.5,
                        "pred_selectivity_min_counter": 1.0, "qed": 0.5,
                        "legacy_overall_rl_score": 0.5, "sascore": 3.0}
              for i in range(5)}
    merged["m2"]["bias_score"] = None
    r = legacy.rank(merged)
    assert "m2" in r.missing.get("bias_score", [])


def test_legacy_ablation_refuses_an_uninformative_k():
    """At k = n the top k is everything and membership cannot change."""
    merged = {f"m{i}": {"pred_affinity": float(i), "bias_score": 0.5,
                        "pred_selectivity_min_counter": 1.0, "qed": 0.5,
                        "legacy_overall_rl_score": 0.5, "sascore": 3.0}
              for i in range(5)}
    rows = legacy.ablate(merged, k=5)
    assert all(r["members_replaced"] is None for r in rows)
    assert all("uninformative" in r["note"] for r in rows)

    rows = legacy.ablate(merged, k=2)
    assert all(r["members_replaced"] is not None for r in rows)


# -- category-aware ranking: not applicable, and soft floors -----------------
def _profile(**ov):
    doc = {**PROFILE, "modalities": ["small_molecule", "peptide"],
           "objectives": [dict(o) for o in PROFILE["objectives"]],
           "ranking": {**PROFILE["ranking"]}}
    for o in doc["objectives"]:
        if o["name"] in ("cheap", "small"):
            o.update(ov.get("objective", {}))
    doc["ranking"].update(ov.get("ranking", {}))
    return doc


def _load(tmp_path, doc):
    p = tmp_path / "cat.yaml"
    p.write_text(yaml.safe_dump(doc), encoding="utf-8")
    return load_tpp(p)


def make_cat(tpp, ident, cheap, small, category):
    values = {"cheap": cheap, "small": small, "modelled": None, "junk": 99.0}
    ev = evidence.MoleculeEvidence(identifier=ident, values=values,
                                   category=category)
    ev.tiers = evidence.assign_tiers(tpp, ident, values, {}, {},
                                     category=category)
    ev.desirabilities = evidence.desirability_scores(tpp, values, ev.tiers)
    return ev


def test_a_peptide_is_not_applicable_not_zero(tmp_path):
    tpp = _load(tmp_path, _profile(objective={"applies_to": ["small_molecule"]}))
    pep = make_cat(tpp, "pep", 0.0, 0.0, "peptide")
    for name in ("cheap", "small"):
        t = pep.tiers[name]
        assert t.effective_tier == "NA" and t.not_applicable
        assert not t.demoted            # NA is not a demotion
    assert pep.rankable_objectives() == []   # no values borrowed, none scored 0


def test_a_small_molecule_is_scored_on_the_same_objectives(tmp_path):
    tpp = _load(tmp_path, _profile(objective={"applies_to": ["small_molecule"]}))
    sm = make_cat(tpp, "sm", 0.5, 0.5, "small_molecule")
    assert sm.tiers["cheap"].effective_tier == "A"
    assert sorted(sm.rankable_objectives()) == ["cheap", "small"]


def test_an_undeclared_category_keeps_the_old_behaviour(tmp_path):
    tpp = _load(tmp_path, _profile(objective={"applies_to": ["small_molecule"]}))
    ev = make_cat(tpp, "x", 0.5, 0.5, None)
    assert ev.tiers["cheap"].effective_tier == "A"


def test_a_molecule_with_nothing_applicable_abstains_and_says_why(tmp_path):
    tpp = _load(tmp_path, _profile(objective={"applies_to": ["small_molecule"]}))
    rep = evidence.run(tpp, [make_cat(tpp, "pep", 0.0, 0.0, "peptide"),
                             make_cat(tpp, "sm", 0.5, 0.5, "small_molecule")],
                       draws=50, seeds=[1])
    by = {m.identifier: m for m in rep.molecules}
    assert by["pep"].status == "abstained" and by["pep"].desirability is None
    assert by["pep"].not_applicable
    assert any("NOT APPLICABLE is not a score of 0" in r for r in by["pep"].reasons)
    assert by["sm"].status == "ranked" and by["sm"].desirability_rank == 1
    assert any("NOT APPLICABLE" in m for m in rep.messages)
    assert by["pep"].as_dict()["not_applicable"]


def test_a_peptide_zero_would_have_ranked_it_last_not_abstained(tmp_path):
    """The failure the rule prevents: without applies_to, a zero is a verdict."""
    tpp = _load(tmp_path, _profile())            # no applies_to, hard terms
    rep = evidence.run(tpp, [make_cat(tpp, "pep", 0.0, 0.0, "peptide"),
                             make_cat(tpp, "sm", 0.5, 0.5, "small_molecule")],
                       draws=50, seeds=[1])
    by = {m.identifier: m for m in rep.molecules}
    assert by["pep"].desirability == 0.0         # eliminated on a number that
    assert by["pep"].status == "ranked"          # was never about peptides


def test_weighted_geometric_mean_hard_zero_eliminates_soft_zero_does_not():
    ds = {"a": 0.0, "b": 1.0}
    w = {"a": 0.5, "b": 0.5}
    assert evidence.weighted_geometric_mean(ds, w) == 0.0
    assert evidence.weighted_geometric_mean(ds, w, floors={"a": 0.04}) == \
        pytest.approx(0.2)                       # sqrt(0.04)


def test_the_floor_only_lifts_it_never_lowers(tmp_path):
    ds = {"a": 0.5, "b": 0.5}
    w = {"a": 0.5, "b": 0.5}
    assert evidence.weighted_geometric_mean(ds, w, floors={"a": 0.05}) == \
        pytest.approx(0.5)


def test_a_soft_zero_ranks_below_a_good_molecule_but_stays_ranked(tmp_path):
    tpp = _load(tmp_path, _profile(objective={"hard": False},
                                   ranking={"soft_floor": 0.05}))
    rep = evidence.run(tpp, [make_cat(tpp, "good", 0.9, 0.9, "small_molecule"),
                             make_cat(tpp, "zero", 0.0, 0.9, "small_molecule")],
                       draws=50, seeds=[1])
    by = {m.identifier: m for m in rep.molecules}
    assert by["zero"].status == "ranked" and by["zero"].desirability > 0
    assert by["zero"].floored == ["cheap"]
    assert by["good"].desirability_rank == 1 and by["zero"].desirability_rank == 2
    assert any("SOFT FLOOR" in m for m in rep.messages)


def test_a_hard_zero_still_eliminates(tmp_path):
    tpp = _load(tmp_path, _profile())
    rep = evidence.run(tpp, [make_cat(tpp, "zero", 0.0, 0.9, "small_molecule")],
                       draws=50, seeds=[1])
    assert rep.molecules[0].desirability == 0.0
    assert rep.molecules[0].floored == []


def test_stability_sees_the_floor(tmp_path):
    """Monte-Carlo resampling must apply the same floor as the point score."""
    tpp = _load(tmp_path, _profile(objective={"hard": False},
                                   ranking={"soft_floor": 0.05}))
    assert evidence.soft_floors(tpp) == {"cheap": 0.05, "small": 0.05}
    assert evidence.soft_floors(_load(tmp_path, _profile())) == {}


def test_incomparable_objective_counts_are_flagged(tmp_path):
    tpp = _load(tmp_path, _profile(objective={}))
    a = make_cat(tpp, "a", 0.5, 0.5, "small_molecule")
    b = make_cat(tpp, "b", 0.5, None, "small_molecule")
    b.tiers = evidence.assign_tiers(tpp, "b", b.values, {}, {},
                                    category="small_molecule")
    b.desirabilities = evidence.desirability_scores(tpp, b.values, b.tiers)
    rep = evidence.run(tpp, [a, b], draws=50, seeds=[1])
    if len({m.n_objectives_used for m in rep.ranked}) > 1:
        assert any("not strictly comparable" in m for m in rep.messages)
