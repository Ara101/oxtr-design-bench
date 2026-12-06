# ALTERNATIVE IMPLEMENTATION -- NOT USED BY THIS REPO'S PIPELINE.
# Category rules (applies_to, hard, soft_floor), the NA evidence tier and a
# SAscore-only profile. It lives in alternatives/category_rules/overlay and is applied
# to a scratch copy of the repo by alternatives/category_rules/run_alt.py.
# Read alternatives/category_rules/README.md first.
"""The category-aware rules on the real named controls, and the floor's reach.

The category rule on the real named controls, and the floor's reach. These are
statements about how the rules behave, not about which ordering is right.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from oxtr_design_bench.tpp import load_tpp
from oxtr_design_bench.triage import control_check

TPP_DIR = Path(__file__).resolve().parents[1] / "tpps"
PEPTIDES = {"oxytocin", "carbetocin", "atosiban", "barusiban", "vasopressin"}


@pytest.fixture(scope="module")
def tpp():
    return load_tpp(TPP_DIR / "labor_induction.yaml")


def _by(rep):
    return {m.identifier: m for m in rep.molecules}


def test_every_peptide_control_abstains_and_none_is_scored_zero(tpp):
    by = _by(control_check.rank_controls(tpp))
    assert PEPTIDES <= set(by)
    for name in PEPTIDES:
        assert by[name].status == "abstained", name
        assert by[name].desirability is None, name
        assert by[name].not_applicable, name


def test_every_small_molecule_control_is_ranked(tpp):
    by = _by(control_check.rank_controls(tpp))
    ranked = {n for n, m in by.items() if m.status == "ranked"}
    assert ranked and ranked.isdisjoint(PEPTIDES)
    assert all(by[n].desirability > 0 for n in ranked)


@pytest.mark.parametrize("floor", [0.01, 0.05, 0.10, 0.20])
def test_the_peptide_result_does_not_depend_on_the_floor(tpp, floor):
    by = _by(control_check.rank_controls(tpp, soft_floor=floor))
    assert all(by[n].status == "abstained" for n in PEPTIDES)


def test_the_floor_does_not_fire_on_the_small_molecule_controls(tpp):
    """With SAscore as the only ranking term no control reaches a zero, so the
    floor is inert here; the order is identical at every floor tested."""
    orders = {}
    for floor in (0.01, 0.05, 0.10, 0.20):
        rep = control_check.rank_controls(tpp, soft_floor=floor)
        assert all(not m.floored for m in rep.molecules)
        orders[floor] = [(m.identifier, m.desirability) for m in rep.ranked]
    assert len({tuple(o) for o in orders.values()}) == 1


def test_without_applies_to_peptides_get_a_number_that_means_nothing(tmp_path):
    """What the category rule prevents, reproduced by stripping it.

    SAscore was fitted on drug-like small-molecule fragments. Left unrestricted
    it scores every peptide control (about 5.7-6.0, i.e. "fairly easy to make"),
    and each gets a plausible-looking desirability. With ``applies_to`` they
    abstain instead. Peptide properties are computed in both runs, so the only
    difference is the profile fields.
    """
    import yaml
    doc = yaml.safe_load((TPP_DIR / "labor_induction.yaml").read_text())
    for o in doc["objectives"]:
        o.pop("applies_to", None)
        o.pop("hard", None)
    doc["ranking"].pop("soft_floor")
    p = tmp_path / "no_category_rule.yaml"
    p.write_text(yaml.safe_dump(doc), encoding="utf-8")
    by = _by(control_check.rank_controls(load_tpp(p)))
    for name in PEPTIDES:
        assert by[name].status == "ranked", name
        assert by[name].desirability and by[name].desirability > 0, name
