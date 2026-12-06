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


def _admet_tool():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "admet_predictions", ROOT / "tools" / "admet_predictions.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_admet_tables_carry_nothing_main_already_holds():
    """Main's candidate and control tables already carry these descriptors under other
    names (mw, clogp, hba, hbd, qed, tpsa, pains_pass); the ADMET tables must not
    repeat them, and must keep only the one percentile column the ranking reads."""
    tool = _admet_tool()
    from oxtr_design_bench.triage import combos as cb
    assert tool.KEEP_PERCENTILE == (cb.CTRL_TERM + tool.PERCENTILE_SUFFIX,)
    files = sorted((ROOT / "data" / "control").glob("admet_ai_v2_*_random50.csv"))
    assert len(files) == 3
    for f in files:
        with open(f, newline="", encoding="utf-8") as fh:
            header = next(csv.reader(ln for ln in fh if not ln.startswith("#")))
        assert not set(header) & set(tool.MAIN_HAS), f.name
        assert [c for c in header if c.endswith(tool.PERCENTILE_SUFFIX)] == list(
            tool.KEEP_PERCENTILE), f.name
        assert tool.slim_columns(header) == header, f.name       # already slim
        for need in (*cb.SAFETY_TERMS, "drugbank_in_domain", "candidate_id"):
            assert need in header, (f.name, need)


def test_endpoint_error_table_has_no_row_for_a_dropped_column():
    tool = _admet_tool()
    with open(ERRORS, newline="", encoding="utf-8") as fh:
        ids = {r["id"] for r in csv.DictReader(fh)}
    assert not ids & set(tool.MAIN_HAS)
    assert "drugbank_knn3_distance" in ids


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


# -- the three control draws (data/control/) --------------------------------
# These use only committed files, so unlike the released-50 tests above they run
# on a clean clone.
CONTROL = ROOT / "data" / "control"
POOL_KEYS = ("generated", "pool", "selective229")


@pytest.fixture(scope="module")
def pool_tables():
    out = {}
    for k in POOL_KEYS:
        name = combos.POOLS[k]["csv"]
        out[k] = combos.load_pool(CONTROL / name,
                                  CONTROL / f"admet_ai_v2_{name}", k)
    return out


@pytest.fixture(scope="module")
def pool_results(pool_tables):
    tpp = load_tpp(TPP)
    return {k: {r.key: r for r in combos.run_all(t, tpp)}
            for k, t in pool_tables.items()}


def test_every_control_draw_has_50_molecules_with_an_admet_row(pool_tables):
    for k, t in pool_tables.items():
        assert len(t.ids) == 50 == len(set(t.ids)), k
        assert set(t.admet) == set(t.ids) == set(t.in_domain), k
    assert [sum(t.in_domain.values()) for t in pool_tables.values()] == [49, 49, 48]


def test_control_draws_do_not_overlap_the_released_50(pool_tables):
    with open(SHORTLIST / "candidates.csv", newline="", encoding="utf-8") as fh:
        released = {r["smiles"] for r in csv.DictReader(fh)}
    for k, name in ((k, combos.POOLS[k]["csv"]) for k in POOL_KEYS):
        drawn = {r["smiles"] for r in combos._read_commented(CONTROL / name)}
        assert not (drawn & released), k


def test_control_admet_tables_carry_no_structures_and_no_shortlist_ids():
    for k in POOL_KEYS:
        path = CONTROL / f"admet_ai_v2_{combos.POOLS[k]['csv']}"
        text = path.read_text(encoding="utf-8")
        header = text.splitlines()[0].lower().split(",")
        assert "smiles" not in header, path.name
        import re
        # the patterns are assembled from pieces so this file does not itself
        # contain a shortlist identifier literal (tools/leak_check.py)
        forbidden = ["rank" + r"\d\d", "top50" + "_candidates",
                     "ranked" + "_candidates_"]
        assert not re.search("|".join(forbidden), text)


def test_the_main_baseline_reproduces_the_published_control_counts(pool_results):
    """control_verdict.md: tied at d = 1.0000 in 16/50, 21/50 and 36/50."""
    got = [pool_results[k]["C02"].extra["n_desirability_1_0000"] for k in POOL_KEYS]
    assert got == [16, 21, 36]
    assert [pool_results[k]["C02"].n_tied_top for k in POOL_KEYS] == [16, 21, 36]


def test_the_main_baseline_keeps_a_zero_as_a_zero():
    """C02 is main's aggregator: no soft floor. The other combos floor at 0.05."""
    d, w = {"a": 0.0, "b": 1.0}, {"a": 0.5, "b": 0.5}
    assert combos.geometric(d, w, floor=None) == 0.0
    assert combos.geometric(d, w) > 0.0


def test_no_legacy_composite_is_invented_for_the_generated_draw(pool_tables,
                                                                pool_results):
    t, r = pool_tables["generated"], pool_results["generated"]
    assert t.legacy_scores is None and not t.legacy_inputs
    c1 = r["C01"]
    assert all(v is None for v in c1.rank.values()) and c1.n_ranked == 0
    assert "unavailable" in c1.extra
    assert all(x.spearman_vs_legacy is None for x in r.values())


def _recorded(pool, which):
    """(id -> recorded final rank, id -> recorded composite) for a control draw."""
    rows = combos._read_commented(CONTROL / combos.POOLS[pool]["csv"])
    full = [c for c in rows[0] if all(r[c] != "" for r in rows)]   # populated columns
    rk = next(c for c in full if c == "legacy_final_rank"
              or c.startswith("alt_final_rank_"))
    sc = next(c for c in full if c == "legacy_composite_score"
              or c.startswith("alt_composite_"))
    return ({r["candidate_id"]: float(r[rk]) for r in rows},
            {r["candidate_id"]: float(r[sc]) for r in rows})


def test_c01_follows_the_recorded_final_rank_by_default(pool_tables, pool_results):
    for k in ("selective229", "pool"):
        rank, _ = _recorded(k, "rank")
        c1 = pool_results[k]["C01"]
        assert c1.n_ranked == 50 and c1.n_distinct == 50
        assert sorted(c1.rank, key=c1.rank.get) == sorted(rank, key=rank.get), k
    assert "different run" in pool_tables["pool"].legacy_source
    assert "selected the released 50" in pool_tables["selective229"].legacy_source
    assert "final rank" in pool_tables["pool"].legacy_source


def test_c01_can_follow_the_recorded_composite_instead():
    for k in ("selective229", "pool"):
        name = combos.POOLS[k]["csv"]
        t = combos.load_pool(CONTROL / name, CONTROL / f"admet_ai_v2_{name}", k,
                             legacy_basis="composite")
        _, comp = _recorded(k, "composite")
        r = combos.run_all(t, load_tpp(TPP), [combos.COMBOS[0]])[0]
        assert sorted(r.rank, key=r.rank.get) == sorted(comp, key=comp.get,
                                                        reverse=True), k
        assert "composite score" in t.legacy_source


def test_known_discrepancy_final_rank_is_not_composite_order_in_the_draws():
    """In both control draws the recorded final rank and the recorded composite
    score do not order the molecules the same way, although they do for the
    released 50. This pins that fact so a regenerated control file is noticed; it is
    why the default basis is declared and why --legacy-basis exists."""
    from scipy import stats
    for k in ("selective229", "pool"):
        rank, comp = _recorded(k, "rank")
        ids = list(rank)
        rho = stats.spearmanr([rank[i] for i in ids], [comp[i] for i in ids]).statistic
        assert -0.95 < rho < -0.3, (k, rho)           # related, but not monotone
    with open(SHORTLIST / "candidates.csv", newline="", encoding="utf-8") as fh:
        rel = list(csv.DictReader(fh))
    rho = stats.spearmanr([float(r["legacy_final_rank"]) for r in rel],
                          [float(r["legacy_composite_score"]) for r in rel]).statistic
    assert rho == pytest.approx(-1.0)


def test_oxtr_domain_is_not_claimed_for_the_control_draws(pool_tables):
    assert all(t.oxtr_in_domain is None for t in pool_tables.values())


def test_when_every_molecule_has_sa_desirability_one_sascore_alone_ranks_nothing(
        pool_results):
    r = pool_results["pool"]
    assert r["C03"].n_tied_top == 50 and r["C03"].n_distinct == 1
    assert r["C03"].spearman_vs_legacy is None            # undefined, not zero
    # a constant term cannot reorder anything, so SAscore + safety orders like safety
    assert r["C05"].rank == r["C04"].rank


def test_the_writer_records_which_population_the_50_came_from(tmp_path, pool_tables,
                                                              pool_results):
    import json
    for k, t in pool_tables.items():
        combos.write(list(pool_results[k].values()), tmp_path / k, t)
        doc = json.loads((tmp_path / k / "combos.json").read_text())
        assert doc["pool"] == k and doc["title"] == t.title
        assert doc["oxtr_affinity_in_domain"] is None
    assert "25,000" in pool_tables["generated"].title
    assert "7,498" in pool_tables["pool"].title
    assert "229" in pool_tables["selective229"].title


def test_each_figure_title_names_its_population(tmp_path, pool_tables, pool_results):
    import subprocess, sys
    import xml.dom.minidom
    want = {"generated": "25,000 generated", "pool": "7,498-molecule filtered pool",
            "selective229": "229-molecule ranking input"}
    for k, t in pool_tables.items():
        combos.write(list(pool_results[k].values()), tmp_path / k, t)
        svg = tmp_path / f"{k}.svg"
        subprocess.run([sys.executable, str(ROOT / "tools" / "make_combos_figure.py"),
                        str(tmp_path / k / "combos.json"), str(svg)], check=True,
                       capture_output=True)
        xml.dom.minidom.parse(str(svg))                    # well-formed
        text = svg.read_text(encoding="utf-8")
        assert want[k] in text.split("</title>")[0], k
        assert "ranked 14 ways" in text


def test_agreement_block_matches_an_independent_calculation(pool_results):
    import itertools
    from scipy import stats
    for k, r in pool_results.items():
        a = combos.agreement(list(r.values()))
        free = a["tie_free_combos"]
        assert free == ["C04", "C05", "C06", "C08", "C09", "C10", "C11", "C12", "C13"]
        vals = []
        for p, q in itertools.combinations(free, 2):
            sh = [i for i in r[p].rank if r[p].rank[i] is not None
                  and r[q].rank[i] is not None]
            vals.append(stats.spearmanr([r[p].rank[i] for i in sh],
                                        [r[q].rank[i] for i in sh]).statistic)
        assert a["pairwise_spearman_min"] == pytest.approx(min(vals))
        assert a["pairwise_spearman_max"] == pytest.approx(max(vals))
        assert (a["top10_overlap_with_legacy_min_max"] is None) == (k == "generated")


def test_committed_control_figures_match_what_the_code_produces(tmp_path, pool_tables,
                                                                pool_results):
    """A figure that has drifted from the data is a stale claim."""
    import subprocess, sys
    names = {"generated": "ranking-combos-control-generated.svg",
             "pool": "ranking-combos-control-pool.svg",
             "selective229": "ranking-combos-control-selective229.svg"}
    for k, t in pool_tables.items():
        combos.write(list(pool_results[k].values()), tmp_path / k, t)
        svg = tmp_path / names[k]
        subprocess.run([sys.executable, str(ROOT / "tools" / "make_combos_figure.py"),
                        str(tmp_path / k / "combos.json"), str(svg)], check=True,
                       capture_output=True)
        committed = ROOT / "docs" / "figures" / names[k]
        assert svg.read_text(encoding="utf-8") == committed.read_text(
            encoding="utf-8"), f"{names[k]} is stale: rerun tools/make_combos_figure.py"


def test_committed_three_way_figure_matches_what_the_code_produces(tmp_path, table,
                                                                   results):
    """The README's three-procedure figure must come from the combos run."""
    import subprocess, sys
    combos.write(list(results.values()), tmp_path / "rel", table)
    svg = tmp_path / "three.svg"
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_three_way_figure.py"),
                    str(tmp_path / "rel" / "combos.json"), str(svg)], check=True,
                   capture_output=True)
    committed = ROOT / "docs" / "figures" / "ranking-comparison-three-way.svg"
    assert svg.read_text(encoding="utf-8") == committed.read_text(encoding="utf-8")
    text = committed.read_text(encoding="utf-8")
    assert "33 tied" in text and "39 tied" in text      # the README table's numbers
