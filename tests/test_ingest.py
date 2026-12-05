"""The ingest adapters, with the sign convention pinned.

THE BUG THIS FILE EXISTS FOR. `audit_replicates` takes a `conditions` pair and
`paired_delta` computes FIRST MINUS SECOND. Passing ("inactive", "active")
therefore yields inactive-minus-active and inverts every dual-state conclusion
in the report -- while still producing entirely plausible numbers, which is why
it survived review until it was checked against a known value.

The convention is: delta = ACTIVE minus INACTIVE, so NEGATIVE means the ligand
prefers the active state. The anchor below is a real measured control:
carbetocin, a Gq-preferring agonist, at -0.760 +/- 0.092, preferring ACTIVE.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from oxtr_design_bench.audit import replicates
from oxtr_design_bench.ingest import shortlist as ing

DATA = Path(__file__).resolve().parents[1] / "data" / "shortlist"
pytestmark = pytest.mark.skipif(
    not (DATA / "controls.csv").is_file(),
    reason="released shortlist not present in this checkout")


@pytest.fixture(scope="module")
def sl():
    return ing.load(DATA)


# -- the sign convention ----------------------------------------------------
def test_delta_is_active_minus_inactive(sl):
    """Carbetocin is the anchor: -0.76, prefers ACTIVE.

    If this comes out +0.76, the conditions pair has been reversed somewhere and
    every dual-state verdict in the report is inverted.
    """
    scores = ing.to_control_scores(sl.controls)
    rep = replicates.audit_replicates(scores, requested=3,
                                      conditions=("active", "inactive"))
    by = {d.name: d for d in rep.deltas}
    assert by["carbetocin"].mean == pytest.approx(-0.760, abs=0.01)
    assert by["carbetocin"].mean < 0, "an agonist must prefer the ACTIVE state"


def test_reversing_the_conditions_pair_inverts_the_delta(sl):
    """Demonstrates the failure mode, so the ordering is never 'tidied up'."""
    scores = ing.to_control_scores(sl.controls)
    right = {d.name: d.mean for d in replicates.audit_replicates(
        scores, requested=3, conditions=("active", "inactive")).deltas}
    wrong = {d.name: d.mean for d in replicates.audit_replicates(
        scores, requested=3, conditions=("inactive", "active")).deltas}
    assert right["carbetocin"] == pytest.approx(-wrong["carbetocin"], abs=1e-6)


def test_the_antagonist_control_prefers_the_inactive_state(sl):
    """Atosiban is an OXTR antagonist; a positive delta is correct pharmacology."""
    scores = ing.to_control_scores(sl.controls)
    by = {d.name: d for d in replicates.audit_replicates(
        scores, requested=3, conditions=("active", "inactive")).deltas}
    assert by["atosiban"].mean > 0


# -- shapes -----------------------------------------------------------------
def test_replicates_are_never_pre_averaged(sl):
    """The scatter is the measurement; a mean with it discarded cannot be tested."""
    scores = ing.to_replicate_scores(sl.replicates)
    assert scores, "no replicate scores loaded"
    for cid, states in scores.items():
        for state, vals in states.items():
            assert len(vals) > 1, (
                f"{cid}/{state} has {len(vals)} value(s); a single conformer "
                f"carries no measurable uncertainty")


def test_replicate_scores_have_both_states(sl):
    scores = ing.to_replicate_scores(sl.replicates)
    for cid, states in scores.items():
        assert set(states) == {"active", "inactive"}, cid


def test_conformers_are_paired_in_order(sl):
    """Pairing per conformer is what removes the conformer as a variance source."""
    rows = [r for r in sl.replicates if r["candidate_id"] == sl.docked_ids[0]]
    scores = ing.to_replicate_scores(rows)
    cid = sl.docked_ids[0]
    for state in ("active", "inactive"):
        expected = [r["affinity"] for r in
                    sorted((r for r in rows if r["state"] == state),
                           key=lambda r: r["conformer"])]
        assert scores[cid][state] == expected


def test_missing_conformer_preserves_pair_alignment():
    rows = [
        {"candidate_id": "synthetic", "state": state,
         "conformer": conformer, "affinity": affinity}
        for state, conformer, affinity in (
            ("active", 1, -8.), ("active", 3, -9.),
            ("inactive", 2, -5.), ("inactive", 3, -7.),
        )
    ]
    scores = ing.to_replicate_scores(rows)["synthetic"]
    delta = replicates.paired_delta("synthetic", scores["active"], scores["inactive"])
    assert delta.n == 1
    assert delta.mean == -2.0


# -- the same-sequence null -------------------------------------------------
def test_wildtype_samples_build_the_null_and_variants_do_not(sl):
    reference, groups, notes = ing.to_null_inputs(sl.genotypes)
    assert len(reference) >= 2, "the null needs at least two same-sequence models"
    assert groups, "there must be variant groups to test against the null"
    assert all("WT" in s or "E339K" in s for s in reference), (
        "only wild-type samples may build the null")
    assert "E339K" not in groups, (
        "E339K lies outside the docked construct (35-338), so it carries no "
        "substitution and must be a wild-type sample, not a variant group")
    assert any("same-sequence null" in n for n in notes)


def test_e339k_is_flagged_as_a_wildtype_sample(sl):
    rows = [g for g in sl.genotypes if g["genotype"] == "E339K"]
    assert rows
    assert all(g["is_wildtype_sample"] for g in rows)


# -- the size-confound inputs ----------------------------------------------
def test_size_confound_inputs_are_aligned_and_complete(sl):
    a, b, size, ids = ing.to_size_confound_inputs(sl)
    assert len(a) == len(b) == len(size) == len(ids)
    assert len(ids) == len(sl.docked_ids), (
        "only candidates with both a prediction and replicate docking qualify")
    assert all(v is not None for v in a + b + size)


# -- the data's own limits --------------------------------------------------
def test_the_coverage_gap_is_reported(sl):
    """Not every ranked candidate was docked, and the loader must say so."""
    if len(sl.docked_ids) < len(sl.ids):
        assert any("replicate docking" in n for n in sl.notes)


def test_candidate_and_prediction_tables_agree(sl):
    assert set(sl.ids) == set(sl.predicted), (
        "every candidate needs a prediction row and vice versa")
