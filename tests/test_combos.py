"""The ranking combos, on synthetic cases where the answer is known and on the
committed score tables. Offline: ADMET-AI predictions are read from the committed
CSV, so neither torch nor a network is needed."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest

from oxtr_design_bench.tpp import load_tpp
from oxtr_design_bench.triage import combos

ROOT = Path(__file__).resolve().parents[1]
SHORTLIST = ROOT / "data" / "shortlist"
ADMET = SHORTLIST / "admet_ai_v2.csv"
ERRORS = ROOT / "data" / "admet_ai_endpoint_error.csv"
TPP = ROOT / "tpps" / "tocolytic.yaml"


@pytest.fixture(scope="module")
def table():
    if not ADMET.exists():
        pytest.skip("data/shortlist/admet_ai_v2.csv is not committed (it carries "
                    "shortlist identifiers and is not on the release allow-list). "
                    "Regenerate with tools/admet_predictions.py.")
    return combos.load_table(SHORTLIST, ADMET)


@pytest.fixture(scope="module")
def results(table):
    return {r.key: r for r in combos.run_all(table, load_tpp(TPP))}


# -- SMAA, on synthetic data ------------------------------------------------
def test_a_dominant_molecule_is_always_first():
    dm = np.array([[0.9, 0.9, 0.9], [0.5, 0.5, 0.5], [0.2, 0.2, 0.2]])
    r = combos.smaa(dm, draws=400, seed=1)
    assert r["acceptability"][0, 0] == 1.0
    assert list(np.round(r["expected_rank"], 6)) == [1.0, 2.0, 3.0]


def test_acceptability_rows_and_columns_sum_to_one():
    rng = np.random.default_rng(0)
    r = combos.smaa(rng.uniform(0.1, 1, size=(8, 4)), draws=600, seed=2)
    b = r["acceptability"]
    assert np.allclose(b.sum(axis=1), 1.0)
    assert b.shape == (8, 8)


def test_identical_molecules_get_identical_expected_rank():
    dm = np.array([[0.7, 0.4], [0.7, 0.4], [0.2, 0.2]])
    r = combos.smaa(dm, draws=300, seed=3)
    assert r["expected_rank"][0] == r["expected_rank"][1] == 1.5


def test_smaa_is_reproducible_and_seed_sensitive():
    rng = np.random.default_rng(5)
    dm = rng.uniform(0.1, 1, size=(6, 3))
    a = combos.smaa(dm, draws=300, seed=7)["expected_rank"]
    assert np.array_equal(a, combos.smaa(dm, draws=300, seed=7)["expected_rank"])
    assert not np.array_equal(a, combos.smaa(dm, draws=300, seed=8)["expected_rank"])


def test_weights_that_matter_move_a_molecule_a_tradeoff_case():
    """One molecule wins on term 0, the other on term 1: with unknown weights
    neither is always first, and the acceptability says so."""
    dm = np.array([[0.9, 0.2], [0.2, 0.9]])
    p = combos.smaa(dm, draws=2000, seed=1)["acceptability"][:, 0]
    assert 0.35 < p[0] < 0.65 and abs(p.sum() - 1.0) < 1e-9


# -- aggregation ------------------------------------------------------------
def test_group_weights_sum_to_one_and_split_within_groups():
    w = combos.group_weights([["a"], ["b", "c"]])
    assert w == {"a": 0.5, "b": 0.25, "c": 0.25}


def test_geometric_floor_keeps_a_zero_term_alive():
    assert combos.geometric({"a": 0.0, "b": 1.0}, {"a": 0.5, "b": 0.5}) > 0.0


def test_maximin_is_the_worst_term():
    assert combos.maximin({"a": 0.9, "b": 0.3}, {"a": 0.5, "b": 0.5}) == 0.3


def test_equal_scores_share_the_best_rank():
    r = combos._rank_by_score({"a": 1.0, "b": 1.0, "c": 0.5})
    assert r == {"a": 1, "b": 1, "c": 3}


# -- the committed tables ---------------------------------------------------
def test_every_candidate_has_an_admet_row_and_a_domain_flag(table):
    assert len(table.ids) == 50
    assert set(table.admet) == set(table.ids) == set(table.in_domain)
    assert sum(table.in_domain.values()) == 48     # two sit outside the DrugBank domain


def test_safety_desirabilities_are_probabilities_turned_around(table):
    d = combos.desirabilities(table, load_tpp(TPP))
    for cid in table.ids:
        for n in combos.SAFETY_TERMS:
            assert 0.0 <= d[cid][n] <= 1.0
            assert d[cid][n] == pytest.approx(1.0 - table.admet[cid][n])


def test_there_are_at_least_ten_distinct_combos(results):
    assert len(results) >= 10
    assert len({r.label for r in results.values()}) == len(results)
    assert len({r.parts for r in results.values()}) == len(results)


def test_the_baselines_reproduce_main_and_the_legacy_order(results):
    assert results["C01"].n_distinct == 50                  # legacy: no ties
    c2 = results["C02"]
    assert (c2.n_tied_top, c2.n_distinct) == (33, 17)       # main's headline result
    assert c2.spearman_vs_legacy == pytest.approx(-0.035, abs=5e-4)


def test_sascore_alone_ties_39_at_the_top(results):
    assert results["C03"].n_tied_top == 39


def test_domain_gate_abstains_exactly_the_out_of_domain_molecules(table, results):
    out = sorted(i for i in table.ids if not table.in_domain[i])
    for key in ("C06", "C10", "C14"):
        r = results[key]
        assert sorted(r.abstained) == out
        assert all(r.rank[i] is None for i in out)
        assert r.n_ranked == 50 - len(out)


def test_no_combo_ranks_on_the_oxtr_affinity_model(results):
    allowed = {"sa", "sascore", "qed", "aqueous_solubility", "oral_absorption_shape",
               *combos.SAFETY_TERMS, combos.CTRL_TERM, "pred_affinity",
               "bias_score", "pred_selectivity_min_counter",
               "legacy_overall_rl_score"}
    for key, r in results.items():
        assert set(r.terms) <= allowed
        if key != "C01":                       # the legacy composite is the exception
            assert "pred_affinity" not in r.terms


def test_only_the_labelled_inference_combo_uses_clearance(results):
    users = [r for r in results.values() if combos.CTRL_TERM in r.terms]
    assert [r.key for r in users] == ["C12"] and "inference" in users[0].label


def test_pareto_ranks_are_front_numbers(results):
    r = results["C07"]
    assert min(v for v in r.rank.values() if v is not None) == 1
    assert max(v for v in r.rank.values() if v is not None) <= 10


def test_smaa_combos_carry_their_acceptability(results):
    for key in ("C08", "C09", "C10"):
        e = results[key].extra
        assert e["draws"] == combos.SMAA_DRAWS and e["p_top10"]


def test_the_output_writer_round_trips(tmp_path, table, results):
    combos.write(list(results.values()), tmp_path, table)
    rows = list(csv.DictReader(open(tmp_path / "combos.csv")))
    assert len(rows) == 50 and "C14" in rows[0]


# -- reported error travels with the predictions ----------------------------
def test_reported_error_exists_for_every_endpoint_that_ranks():
    with open(ERRORS, newline="", encoding="utf-8") as fh:
        meta = {r["id"]: r for r in csv.DictReader(fh)}
    for n in combos.SAFETY_TERMS:
        assert float(meta[n]["AUROC"]) > 0.8, n


def test_endpoints_with_negative_reported_r2_are_never_rankers():
    with open(ERRORS, newline="", encoding="utf-8") as fh:
        meta = {r["id"]: r for r in csv.DictReader(fh)}
    for n in ("VDss_Lombardo", "Half_Life_Obach"):
        assert float(meta[n]["R^2"]) < 0
    assert "VDss_Lombardo" not in combos.SAFETY_TERMS
    assert "Half_Life_Obach" not in combos.SAFETY_TERMS
