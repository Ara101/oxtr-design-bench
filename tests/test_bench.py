"""The benchmark: refusals, per-fold reporting, and circular folds.

The hardest thing to test about this bench is that it declines to produce
numbers. So most of these tests assert an absence: no headline average, no
number for a design-only profile, no pooled circular fold.
"""
from __future__ import annotations

import numpy as np
import pytest
import yaml

pytest.importorskip("rdkit")

from oxtr_design_bench.bench import calibration, rediscovery, splits  # noqa: E402
from oxtr_design_bench.modality import get  # noqa: E402
from oxtr_design_bench.tpp import load_tpp  # noqa: E402

# Four small congeneric families of public-style aromatics, hand-written. Each
# family shares a Murcko scaffold, so a scaffold split must separate them.
BENZAMIDES = [f"CC(=O)Nc1ccc({x})cc1" for x in
              ("O", "C", "OC", "Cl", "F", "Br", "C#N", "CC", "OCC", "N",
               "C(F)(F)F", "S")]
PYRIDINES = [f"c1ccncc1{x}" for x in
             ("C", "CC", "CCC", "O", "OC", "Cl", "F", "Br", "N", "C#N", "CO")]
NAPHTHALENES = [f"c1ccc2cc({x})ccc2c1" for x in
                ("C", "CC", "O", "OC", "Cl", "F", "Br", "N", "C#N", "CO", "CCC")]
QUINOLINES = [f"c1ccc2ncccc2c1{x}" for x in
              ("C", "CC", "O", "OC", "Cl", "F", "Br", "N", "C#N", "CO", "CCO")]
# Twelve distinct ring systems, one compound each: real singleton scaffolds.
# Not acyclic molecules -- those have no Murcko scaffold at all and are grouped
# under their own sentinel, which is a different case (tested separately).
SINGLETONS = ["C1CCCCC1", "C1CCNCC1", "C1CCOC1", "c1ccsc1", "c1cc[nH]c1",
              "c1ccoc1", "C1CCCC1", "C1CCCCCC1", "c1cnc2[nH]ccc2c1",
              "C1CN1", "c1ccc2[nH]ncc2c1", "C1COCCN1"]
ACYCLIC = ["CCO", "CCCCO", "CC(=O)O", "CCCCCCCC", "CC(C)(C)O", "CCCCCCCCCC",
           "CCCCCCCCCCCC", "CC(C)CC(C)C", "OCCO", "CCCCCCO", "CCN", "CCCCN"]

ALL = BENZAMIDES + PYRIDINES + NAPHTHALENES + QUINOLINES + SINGLETONS


@pytest.fixture
def sm():
    return get("small_molecule")


@pytest.fixture
def entities(sm):
    return sm.represent_many([{"smiles": s} for s in ALL])


@pytest.fixture
def activity(entities):
    """Potency rising with ring count: a learnable, size-linked signal."""
    rng = np.random.default_rng(0)
    return [5.0 + 1.2 * e.properties["rings"] + float(rng.normal(0, 0.3))
            for e in entities]


# -- splits -----------------------------------------------------------------
def test_scaffold_split_separates_the_families(sm, entities):
    rep = splits.scaffold_split([e.structure for e in entities], min_fold_size=10)
    assert rep.n_compounds == len(ALL)
    assert rep.n_scaffolds > 4
    assert len(rep.folds) >= 4
    for fold in rep.folds:
        assert not (set(fold.test_idx) & set(fold.train_idx)), (
            f"{fold.name} leaks between train and test")
        assert fold.n_test >= 10 or fold.kind == "singleton_pool"


def test_singletons_are_pooled_and_announced(sm, entities):
    rep = splits.scaffold_split([e.structure for e in entities], min_fold_size=10)
    names = [f.name for f in rep.folds]
    assert "singleton_pool" in names
    assert any("hardest fold" in m for m in rep.messages)


def test_a_fold_containing_a_cocrystal_analog_is_marked_circular(sm, entities):
    """The DKP problem, in miniature: mark the series the pocket was solved with."""
    rep = splits.scaffold_split(
        [e.structure for e in entities], min_fold_size=10,
        circular_reference={"refligand": BENZAMIDES[0]})
    circ = rep.circular_folds
    assert circ, "the benzamide fold should be flagged"
    assert any("co-crystal" in f.circular_reason for f in circ)
    assert all(f.name not in [u.name for u in rep.usable_folds] for f in circ)
    assert any("CIRCULAR" in m for m in rep.messages)


def test_no_scaffold_large_enough_is_reported_not_silently_empty(sm):
    rep = splits.scaffold_split(["CCO", "CCCO", "CCCCO"], min_fold_size=10)
    assert rep.folds == []
    assert any("cannot support a series-held-out benchmark" in m
               for m in rep.messages)


def test_mostly_singleton_data_triggers_the_per_fold_warning(sm):
    """The real shape of the public OXTR set: most scaffolds appear once."""
    rep = splits.scaffold_split(BENZAMIDES + SINGLETONS, min_fold_size=10)
    assert rep.n_singletons >= 10
    assert rep.n_singletons / rep.n_scaffolds > 0.5
    assert any("never averaged into one number" in m for m in rep.messages)


def test_acyclic_compounds_are_grouped_not_dropped(sm):
    """An acyclic molecule has no Murcko scaffold; it is not a bad record.

    Dropping them would silently shrink the dataset from both train and test.
    """
    rep = splits.scaffold_split(BENZAMIDES + ACYCLIC, min_fold_size=10)
    covered = set()
    for fold in rep.folds:
        covered |= set(fold.test_idx) | set(fold.train_idx)
    assert len(covered) == len(BENZAMIDES) + len(ACYCLIC), (
        "every parseable compound must appear in some fold")
    assert any("no ring system" in m for m in rep.messages)
    assert any("heterogeneous" in m for m in rep.messages), (
        "an 'anything acyclic' fold is not a series and must say so")


def test_leave_one_analog_out_groups_by_parent():
    ids = [f"a{i}" for i in range(6)]
    parents = ["p1"] * 3 + ["p2"] * 3
    rep = splits.leave_one_analog_out(ids, parents)
    assert len(rep.folds) == 2
    assert all(f.n_test == 3 for f in rep.folds)
    assert any("held out together" in m for m in rep.messages)


def test_random_split_labels_itself_a_baseline():
    rep = splits.random_split(50, n_folds=5)
    assert len(rep.folds) == 5
    assert any("BASELINE, not a result" in m for m in rep.messages)


# -- the benchmark ----------------------------------------------------------
def _scorer(modality):
    """A scorer that answers using the training mean per ring count.

    Deliberately simple and deliberately in-domain-blind, so the tests exercise
    the bench rather than a model.
    """
    def scorer(train, train_activity, test):
        by_rings: dict[int, list[float]] = {}
        for e, a in zip(train, train_activity):
            by_rings.setdefault(e.properties["rings"], []).append(a)
        fallback = float(np.mean(train_activity))
        out = []
        for e in test:
            vals = by_rings.get(e.properties["rings"])
            out.append(float(np.mean(vals)) if vals else fallback)
        return out, {"sigma": 0.4}
    return scorer


def test_a_design_only_profile_produces_no_number(sm, entities, activity, tmp_path):
    tpp = load_tpp("tpps/labor_induction.yaml")
    rep = rediscovery.run(tpp, sm, entities, activity, _scorer(sm))
    d = rep.as_dict()
    assert rep.verdict == "UNAVAILABLE"
    assert d["rediscovery_validation_available"] is False
    assert d["folds"] == []
    assert d["unavailable_reason"]
    assert any("No rediscovery number is produced" in m for m in rep.messages)
    assert any("To change that" in m for m in rep.messages), (
        "a refusal must say what would lift it")


def test_a_benchmarkable_profile_reports_per_fold(sm, entities, activity):
    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(tpp, sm, entities, activity, _scorer(sm),
                          min_fold_size=10)
    assert rep.available
    assert rep.folds
    for f in rep.folds:
        assert f.n_test > 0
        assert f.n_train > 0
        assert f.recovery_at_k or f.n_actives == 0
    head = rep.headline()
    assert "n_usable_folds" in head
    assert "note" in head


def test_the_headline_is_not_a_single_averaged_number(sm, entities, activity):
    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(tpp, sm, entities, activity, _scorer(sm),
                          min_fold_size=10)
    head = rep.headline()
    per_fold = [k for k in head if k.endswith("_per_fold")]
    assert per_fold, "the headline must carry the per-fold distribution"
    assert not any(k.endswith("_mean") for k in head), (
        "a mean across folds of very different n would imply a precision this "
        "data does not have")
    assert "imply a precision" in head["note"]


def test_circular_folds_are_reported_separately(sm, entities, activity):
    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(
        tpp, sm, entities, activity, _scorer(sm), min_fold_size=10,
        circular_reference={"refligand": BENZAMIDES[0]})
    assert rep.circular_folds
    usable = {f.fold for f in rep.folds}
    circular = {f.fold for f in rep.circular_folds}
    assert not (usable & circular)
    head = rep.headline()
    assert head["n_usable_folds"] == len(rep.folds)
    assert any("excluded from the headline" in m for m in rep.messages)


def test_the_similarity_baseline_is_reported_for_every_fold(sm, entities, activity):
    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(tpp, sm, entities, activity, _scorer(sm),
                          min_fold_size=10)
    for f in rep.folds:
        if f.n_actives:
            assert f.baseline_similarity_at_k, f"{f.fold} has no baseline"
            assert f.baseline_random_at_k


def test_abstentions_rank_last_and_are_counted(sm, entities, activity):
    def abstaining_scorer(train, train_activity, test):
        # Abstain on everything with more than one ring.
        return ([None if e.properties["rings"] > 1 else 5.0 for e in test],
                {"sigma": 0.4})

    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(tpp, sm, entities, activity, abstaining_scorer,
                          min_fold_size=10)
    rates = [f.abstention_rate for f in rep.folds if f.abstention_rate is not None]
    assert rates
    assert max(rates) > 0.0
    full = [f for f in rep.folds if f.abstention_rate == 1.0]
    for f in full:
        assert any("abstained on every member" in m for m in f.messages)


def test_a_fold_with_no_actives_is_skipped_not_scored_zero(sm, entities):
    flat = [5.0] * len(entities)        # nothing clears a top-tertile threshold
    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(tpp, sm, entities, flat, _scorer(sm), min_fold_size=10,
                          active_threshold=9.0)
    for f in rep.folds:
        assert f.n_actives == 0
        assert f.recovery_at_k == {}
        assert any("reported with n and skipped" in m for m in f.messages)


def test_the_active_threshold_is_always_reported(sm, entities, activity):
    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(tpp, sm, entities, activity, _scorer(sm))
    ds = rep.as_dict()["dataset"]
    assert ds["active_threshold"] is not None
    assert ds["active_threshold_basis"]


def test_scorer_returning_the_wrong_length_is_an_error(sm, entities, activity):
    tpp = load_tpp("tpps/tocolytic.yaml")
    with pytest.raises(ValueError, match="scores for"):
        rediscovery.run(tpp, sm, entities, activity,
                        lambda tr, ta, te: ([1.0], {}), min_fold_size=10)


def test_binder_not_agonist_caveat_is_attached(sm, entities, activity):
    tpp = load_tpp("tpps/tocolytic.yaml")
    rep = rediscovery.run(tpp, sm, entities, activity, _scorer(sm))
    assert any("rediscovery of OXTR BINDERS" in m for m in rep.messages), (
        "the tocolytic profile sets direction_label_required false, so the "
        "binder-not-agonist caveat must be stated")


# -- calibration ------------------------------------------------------------
def test_well_calibrated_intervals_are_recognised():
    rng = np.random.default_rng(1)
    truth = rng.normal(7, 1, 500)
    pred = truth + rng.normal(0, 0.4, 500)
    rep = calibration.assess(truth, list(pred), sigma=0.4)
    assert rep.verdict == "CALIBRATED", rep.summary()
    # Judged against sampling error, as the module does: with n=500 the standard
    # error on a 50% coverage estimate is 2.2 percentage points, so a fixed
    # tolerance in percentage points would be arbitrary at this sample size.
    for c in rep.coverage:
        assert abs(c.z) <= calibration.Z_TOLERANCE, (
            f"nominal {c.nominal}: empirical {c.empirical}, z={c.z}")


def test_overconfident_intervals_are_called_miscalibrated():
    rng = np.random.default_rng(2)
    truth = rng.normal(7, 1, 500)
    pred = truth + rng.normal(0, 1.2, 500)
    rep = calibration.assess(truth, list(pred), sigma=0.2)   # claims 0.2, is 1.2
    assert rep.verdict == "MISCALIBRATED"
    assert any("must not be quoted as uncertainties" in m for m in rep.messages)


def test_abstentions_are_not_counted_as_errors():
    truth = [7.0, 8.0, 9.0, 10.0]
    pred = [7.1, None, None, 10.2]
    rep = calibration.assess(truth, pred, sigma=0.3)
    assert rep.n_answered == 2
    assert rep.n_total == 4
    assert rep.abstention_rate == 0.5
    assert rep.mae < 0.3, "the two answered points are accurate"
    assert any("abstention rate" in m for m in rep.messages)


def test_all_abstained_is_a_reportable_result():
    rep = calibration.assess([7.0, 8.0], [None, None])
    assert rep.verdict == "ABSTAINED"
    assert any("declined to answer" in m for m in rep.messages)


def test_a_point_prediction_without_intervals_is_unquantified():
    rep = calibration.assess([7.0, 8.0, 9.0], [7.1, 8.2, 8.8])
    assert rep.verdict == "UNQUANTIFIED"
    assert any("cannot be trusted to a stated degree" in m for m in rep.messages)


def test_wilson_interval_widens_with_fewer_trials():
    wide = calibration.binomial_interval(1, 3)
    narrow = calibration.binomial_interval(100, 300)
    assert wide is not None and narrow is not None
    assert (wide[1] - wide[0]) > (narrow[1] - narrow[0])
    assert calibration.binomial_interval(0, 0) is None
