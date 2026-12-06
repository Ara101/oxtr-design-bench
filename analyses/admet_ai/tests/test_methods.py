"""Inherited analytical and published-fixture numerical method checks."""
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pytest
from mcda import METHODS,run_methods,evaluate,consensus,tied_ranks,top_k_membership,pareto_layers
from analysis import dominance_reversals
@pytest.fixture
def policy():
    return json.loads((Path(__file__).resolve().parents[1]/'policy.json').read_text())

def test_analytical_balanced_three_candidate_example():
    r = run_methods([[1, 0], [0, 1], [.6, .6]], [.5, .5], q=0, p=1)
    assert np.allclose(r["scores"]["weighted_sum"], [.5, .5, .6])
    assert np.allclose(r["scores"]["topsis"], [.5, .5, .6])
    assert np.allclose(r["scores"]["vikor"], [1, 1, 0])
    # For linear preferences on [0,1], net flow has this analytical identity.
    assert np.allclose(r["scores"]["promethee_ii"], [-.05, -.05, .10])

def test_vikor_matches_independent_documentation_fixture():
    # Official pymcdm VIKOR worked example, checked 2026-12-05:
    # https://pymcdm.readthedocs.io/en/master/pymcdm.methods.html#pymcdm.methods.VIKOR
    x = np.array([[78, 56, 34, 6], [4, 45, 3, 97], [18, 2, 50, 63],
                  [9, 14, 11, 92], [85, 9, 100, 29]], dtype=float)
    u = (x - x.min(axis=0)) / np.ptp(x, axis=0)
    actual = run_methods(u, [.25] * 4)["scores"]["vikor"]
    assert np.allclose(actual, [.5679, .7667, 1., .7493, 0.], atol=.00006)

def test_promethee_matches_independent_usual_preference_fixture():
    # Official pymcdm example: sufficiently small p gives the same pairwise
    # preference as 'usual' on these finite, distinct criterion differences.
    x = np.array([[4, 3, 2], [3, 2, 4], [5, 1, 3]], dtype=float)
    u = (x - x.min(axis=0)) / np.ptp(x, axis=0)
    result = run_methods(u, [.5, .3, .2], q=0, p=1e-6)
    assert np.allclose(result["scores"]["promethee_ii"], [.1, -.3, .2])

def test_promethee_indifference_threshold_does_not_invent_precision():
    r = run_methods([[.5], [.51]], [1], q=.05, p=.2)
    assert r["scores"]["promethee_ii"] == [0, 0]
    assert r["ranks"]["promethee_ii"] == [1.5, 1.5]

def test_degenerate_vikor_components_and_constant_columns():
    r = run_methods([[1, 0], [0, 1], [.5, .5]], [.5, .5])
    assert np.isfinite(r["scores"]["vikor"]).all()
    assert r["scores"]["vikor"][-1] == 0
    r = run_methods([[.4, .4]] * 3, [.5, .5])
    for ranks in r["ranks"].values():
        assert ranks == [2, 2, 2]

@pytest.mark.parametrize("n", [0, 1])
def test_empty_and_singleton_cohorts(n, policy):
    result = evaluate(np.ones((n, 2)) * .5, [.5, .5], policy["method_consensus_weights"])
    assert result["consensus"]["rank"] == ([1] if n else [])

def test_ties_get_equal_borda_and_fractional_cutoff_membership(policy):
    method = {m: [1.5, 1.5, 3] for m in METHODS}
    c = consensus(method, policy["method_consensus_weights"])
    assert c["rank"] == [1, 1, 3]
    assert c["score"][0] == c["score"][1]
    assert top_k_membership(c["midrank"], 1).tolist() == [.5, .5, 0]
    assert np.isclose(top_k_membership([1, 2.5, 2.5, 4], 2).sum(), 2)

def test_method_family_weights_do_not_double_the_additive_group(policy):
    w = policy["method_consensus_weights"]
    assert np.isclose(w["weighted_sum"] + w["topsis"], w["vikor"])
    assert np.isclose(w["vikor"], w["promethee_ii"])

def test_dominance_preserved_by_all_methods_and_consensus(policy):
    rng = np.random.default_rng(12)
    for _ in range(12):
        u = rng.uniform(.1, .9, (9, 4))
        u[1] = u[0] * .5
        r = evaluate(u, [.25] * 4, policy["method_consensus_weights"])
        for m in METHODS:
            assert r["ranks"][m][0] <= r["ranks"][m][1]
            assert dominance_reversals(u, r["ranks"][m]) == 0
        assert r["consensus"]["rank"][0] <= r["consensus"]["rank"][1]
        assert dominance_reversals(u, r["consensus"]["rank"]) == 0

def test_input_row_permutation_invariance(policy):
    u = np.array([[.1, .3], [.3, .8], [.2, .2], [.7, .2]])
    perm = np.array([2, 0, 3, 1])
    a = evaluate(u, [.4, .6], policy["method_consensus_weights"])
    b = evaluate(u[perm], [.4, .6], policy["method_consensus_weights"])
    for method in METHODS:
        assert np.allclose(np.array(a["scores"][method])[perm], b["scores"][method])
    assert np.array_equal(np.array(a["consensus"]["rank"])[perm], b["consensus"]["rank"])

@pytest.mark.parametrize("bad", [np.nan, np.inf, -.1, 1.1])
def test_invalid_utilities_rejected(bad):
    with pytest.raises(ValueError):
        run_methods([[.1, bad], [.3, .2]], [.5, .5])
