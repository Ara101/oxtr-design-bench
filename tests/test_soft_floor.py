"""The category-aware rules on the real named controls, and the floor's reach.

The profiles say the soft floor was checked between 0.01 and 0.20. This is that
check, kept as a test so the claim cannot go stale. It is a statement about how
far a judgement moves an ordering, not about which ordering is right.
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


def test_the_floor_moves_the_small_molecule_order_only_a_little(tpp):
    """Top of the order is stable from 0.01 to 0.20; low ranks may swap."""
    orders = {}
    for floor in (0.01, 0.05, 0.10, 0.20):
        rep = control_check.rank_controls(tpp, soft_floor=floor)
        orders[floor] = [m.identifier for m in rep.ranked]
    base = orders[0.05]
    for floor, order in orders.items():
        assert set(order) == set(base)
        assert order[:6] == base[:6], floor     # the top six never move
        displaced = sum(a != b for a, b in zip(order, base))
        assert displaced <= 3, (floor, displaced)   # at most a swap or two


def test_without_the_new_rules_every_peptide_scores_zero(tmp_path):
    """The behaviour on main, reproduced by stripping the new profile fields.

    Peptide properties are computed in both runs, so the only difference between
    them is ``applies_to`` and ``hard``. This is the claim the README makes.
    """
    import yaml
    doc = yaml.safe_load((TPP_DIR / "labor_induction.yaml").read_text())
    for o in doc["objectives"]:
        o.pop("applies_to", None)
        o.pop("hard", None)
    doc["ranking"].pop("soft_floor")
    p = tmp_path / "old_rules.yaml"
    p.write_text(yaml.safe_dump(doc), encoding="utf-8")
    by = _by(control_check.rank_controls(load_tpp(p)))
    for name in PEPTIDES:
        assert by[name].status == "ranked" and by[name].desirability == 0.0, name
