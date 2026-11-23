"""The size confound, on synthetic data where the truth is known by construction.

Three scenarios, and the module must tell them apart:

  A. Two methods that read ONLY size. The raw correlation between them is
     strong and entirely spurious. The partialled and within-bin estimates must
     both collapse, and a consensus claim must be refused.
  B. Two methods that share real signal beyond size. All three estimates
     survive, and a consensus claim is permitted.
  C. Two methods that read only size, plus a nonlinear size dependence. Linear
     partialling leaks; the within-bin estimate does not. This is why the
     within-bin number is the one that decides.
"""
from __future__ import annotations

import numpy as np
import pytest

from oxtr_design_bench.audit import size_confound


def test_two_methods_reading_only_size_are_refused_a_consensus_claim():
    rng = np.random.default_rng(0)
    n = 300
    size = rng.normal(400, 80, n)
    a = -0.02 * size + rng.normal(0, 0.5, n)      # both are size, plus noise
    b = +0.03 * size + rng.normal(0, 0.5, n)

    rep = size_confound.report(a, b, size, ("qspr", "docking", "mw"))

    assert abs(rep.raw.r) > 0.5, "the spurious agreement should be strong"
    assert abs(rep.partialled.r) < 0.2
    assert abs(rep.within_bin.r) < 0.2
    assert rep.consensus_claim_permitted is False
    assert rep.verdict == "FAIL"
    assert any("NOT independent evidence" in m for m in rep.messages)


def test_real_shared_signal_survives_both_corrections():
    rng = np.random.default_rng(1)
    n = 300
    size = rng.normal(400, 80, n)
    shared = rng.normal(0, 1, n)                   # a real common factor
    a = -0.02 * size + 1.2 * shared + rng.normal(0, 0.3, n)
    b = +0.03 * size + 1.2 * shared + rng.normal(0, 0.3, n)

    rep = size_confound.report(a, b, size, ("qspr", "docking", "mw"))

    assert rep.partialled.r > 0.3
    assert rep.within_bin.r > 0.3
    assert rep.consensus_claim_permitted is True
    assert rep.verdict == "PASS"


def test_within_bin_catches_a_nonlinear_size_effect_that_partialling_misses():
    """The reason the within-bin estimate is the one that decides.

    Both methods here are pure cubic functions of size, so the truth is that
    they share nothing beyond it. Global linear partialling cannot remove a cubic
    dependence and reports near-perfect agreement anyway; the within-bin estimate
    locally linearises it and gets the right answer.
    """
    rng = np.random.default_rng(2)
    n = 600
    size = rng.uniform(200, 700, n)
    f = (size / 400.0) ** 3                        # nonlinear in size
    a = f + rng.normal(0, 0.05, n)
    b = f + rng.normal(0, 0.05, n)

    rep = size_confound.report(a, b, size, ("qspr", "docking", "mw"), n_bins=6)

    assert abs(rep.partialled.r) > 0.8, (
        "global linear partialling should leak badly here -- that is the point")
    assert abs(rep.within_bin.r) < 0.2, (
        "the within-bin estimate must recover the truth that they share nothing "
        "beyond size")
    assert rep.as_dict()["decides_the_verdict"] == "within_mw_bins"


def test_all_three_statistics_are_returned_together():
    """There is no API that hands back the raw correlation alone."""
    rng = np.random.default_rng(3)
    n = 120
    size = rng.normal(400, 70, n)
    rep = size_confound.report(rng.normal(size=n), rng.normal(size=n), size)
    d = rep.as_dict()
    assert d["raw"] is not None
    assert d["partialling_mw"] is not None
    assert d["within_mw_bins"] is not None
    assert "consensus_claim_permitted" in d


def test_a_strong_size_correlation_is_flagged_in_the_messages():
    rng = np.random.default_rng(4)
    n = 200
    size = rng.normal(400, 80, n)
    a = -0.05 * size + rng.normal(0, 0.2, n)
    b = rng.normal(0, 1, n)
    rep = size_confound.report(a, b, size, ("qspr", "docking", "mw"))
    assert any("reading size" in m for m in rep.messages)


def test_too_few_points_is_reported_not_guessed():
    rep = size_confound.report([1.0, 2.0], [1.0, 2.0], [1.0, 2.0])
    assert rep.verdict == "NOT_RUN"
    assert rep.raw is None


# -- the stratified sampler -------------------------------------------------
def test_balanced_sampler_decorrelates_size_from_the_property():
    """A moderately collinear pool, which is the realistic case."""
    rng = np.random.default_rng(5)
    n = 4000
    size = rng.normal(400, 90, n)
    prop = 0.004 * size + rng.normal(0, 1.0, n)
    pooled_r = float(np.corrcoef(size, prop)[0, 1])
    assert abs(pooled_r) > 0.25, "the pool must start collinear to mean anything"

    out = size_confound.stratified_sample(
        {"mw": size, "affinity": prop}, "mw", "affinity",
        n_size_bins=5, n_property_bins=4, per_cell=8, seed=5)

    assert out["balanced"] is True
    assert out["n_selected"] >= 100
    assert not out["dropped_property_levels"]
    assert abs(out["residual_r"]) < abs(pooled_r) / 2
    assert abs(out["residual_r"]) < 0.15
    assert "decorrelated" in out["message"]


def test_balanced_sampler_fills_every_cell_equally():
    """The decorrelation is arithmetic, not luck: equal counts in every cell."""
    rng = np.random.default_rng(7)
    n = 3000
    size = rng.normal(400, 90, n)
    prop = rng.normal(7, 1, n)
    out = size_confound.stratified_sample(
        {"mw": size, "affinity": prop}, "mw", "affinity",
        n_size_bins=4, n_property_bins=4, per_cell=5, seed=7)
    counts = out["counts"]
    # Every size stratum contributes the same number at each property level.
    for level in range(4):
        column = {row[level] for row in counts}
        assert len(column) == 1, f"property level {level} is unbalanced: {column}"


def test_a_strongly_collinear_pool_cannot_be_decorrelated_and_says_so():
    """Subsampling cannot fix supports that barely overlap. Say that, don't fake it."""
    rng = np.random.default_rng(6)
    n = 2000
    size = rng.normal(400, 90, n)
    prop = 0.01 * size + rng.normal(0, 0.2, n)      # r > 0.9
    assert abs(float(np.corrcoef(size, prop)[0, 1])) > 0.9

    out = size_confound.stratified_sample(
        {"mw": size, "affinity": prop}, "mw", "affinity",
        n_size_bins=5, n_property_bins=4, per_cell=8, seed=6)

    assert out["dropped_property_levels"] or out["n_selected"] == 0
    assert ("too" in out["message"] or "dropped" in out["message"]), out["message"]


def test_unbalanced_mode_keeps_n_but_promises_less():
    rng = np.random.default_rng(8)
    n = 2000
    size = rng.normal(400, 90, n)
    prop = 0.01 * size + rng.normal(0, 0.2, n)
    balanced = size_confound.stratified_sample(
        {"mw": size, "affinity": prop}, "mw", "affinity", per_cell=8, seed=8,
        balanced=True)
    loose = size_confound.stratified_sample(
        {"mw": size, "affinity": prop}, "mw", "affinity", per_cell=8, seed=8,
        balanced=False)
    assert loose["n_selected"] > balanced["n_selected"], (
        "the unbalanced mode trades the guarantee for sample size")
    assert loose["balanced"] is False


def test_stratified_sampler_is_deterministic_for_one_seed():
    rng = np.random.default_rng(6)
    n = 500
    vals = {"mw": rng.normal(400, 80, n), "affinity": rng.normal(7, 1, n)}
    a = size_confound.stratified_sample(vals, "mw", "affinity", seed=11)
    b = size_confound.stratified_sample(vals, "mw", "affinity", seed=11)
    assert a["indices"] == b["indices"]


def test_perfect_collinearity_selects_nothing_rather_than_something_misleading():
    n = 40
    size = np.linspace(200, 600, n)
    prop = size.copy()            # perfectly collinear; no grid can fix it
    out = size_confound.stratified_sample(
        {"mw": size, "affinity": prop}, "mw", "affinity",
        n_size_bins=4, n_property_bins=2, per_cell=2, seed=1)
    assert out["n_selected"] == 0
    assert "cannot answer the question" in out["message"]


def test_sampler_refuses_an_impossible_grid():
    out = size_confound.stratified_sample(
        {"mw": [1.0, 2.0, 3.0], "affinity": [1.0, 2.0, 3.0]}, "mw", "affinity",
        n_size_bins=5, n_property_bins=4)
    assert out["indices"] == []
    assert "nothing sampled" in out["message"]
