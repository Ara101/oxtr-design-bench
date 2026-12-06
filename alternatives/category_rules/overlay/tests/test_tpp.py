# ALTERNATIVE IMPLEMENTATION -- NOT USED BY THIS REPO'S PIPELINE.
# Category rules (applies_to, hard, soft_floor), the NA evidence tier and a
# SAscore-only profile. It lives in alternatives/category_rules/overlay and is applied
# to a scratch copy of the repo by alternatives/category_rules/run_alt.py.
# Read alternatives/category_rules/README.md first.
"""TPP schema: the refusals matter more than the acceptances.

The schema's job is to make a dishonest profile unloadable. Each test below
names a way a TPP could claim more than its data supports, and asserts that
loading it fails rather than succeeding quietly.
"""
from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from oxtr_design_bench.tpp import TPPError, fingerprint, load_tpp

TPP_DIR = Path(__file__).resolve().parents[1] / "tpps"

# A ranking objective now needs an evidence tier and a desirability block with
# a citation. Both are deliberate: a bare weight is the procedure the redesign
# replaces, and an uncited breakpoint is a scientific judgement with no owner.
DESIRABILITY = {
    "shape": "larger_is_better",
    "lower": 0.0,
    "target": 1.0,
    "citation": "synthetic fixture, not a real threshold",
}

MINIMAL = {
    "name": "demo",
    "clinical_need": "a need",
    "direction": "antagonist",
    "modalities": ["small_molecule"],
    "rediscovery_validation": {"available": True, "reason": "enough data"},
    "objectives": [{"name": "affinity", "weight": 1.0, "goal": "maximize",
                    "tier": "A", "desirability": dict(DESIRABILITY)}],
}


def write(tmp_path: Path, doc: dict, name: str = "t.yaml") -> Path:
    p = tmp_path / name
    p.write_text(yaml.safe_dump(doc), encoding="utf-8")
    return p


# -- the shipped profiles ---------------------------------------------------
def test_every_shipped_tpp_loads():
    found = sorted(TPP_DIR.glob("*.yaml"))
    assert found, "no TPPs shipped"
    for path in found:
        tpp = load_tpp(path)
        assert tpp.name == path.stem


def test_exactly_one_shipped_profile_is_benchmarkable():
    """The data supports antagonist rediscovery and nothing else.

    If a second profile ever claims to be benchmarkable, either the data
    situation changed and this test should be updated deliberately, or someone
    has overclaimed.
    """
    tpps = [load_tpp(p) for p in sorted(TPP_DIR.glob("*.yaml"))]
    benchmarkable = [t.name for t in tpps if t.rediscovery_validation.available]
    assert benchmarkable == ["tocolytic"], (
        f"expected only 'tocolytic' to be benchmarkable, got {benchmarkable}. "
        f"Public OXTR data is dominated by antagonists and carries no direction "
        f"label, so an agonist profile cannot be validated by rediscovery.")


def test_design_only_profiles_explain_themselves():
    for path in sorted(TPP_DIR.glob("*.yaml")):
        tpp = load_tpp(path)
        if tpp.rediscovery_validation.available:
            continue
        assert tpp.status == "design_only"
        assert len(tpp.rediscovery_validation.reason) > 40
        assert tpp.rediscovery_validation.notes, (
            f"{tpp.name} says it cannot be validated but not what would change "
            f"that; a dead end needs an exit")


def test_labor_induction_is_kept_as_a_first_class_profile():
    """The clinically motivating profile is not dropped for being unvalidatable."""
    tpp = load_tpp(TPP_DIR / "labor_induction.yaml")
    assert tpp.direction == "agonist"
    assert not tpp.rediscovery_validation.available
    assert tpp.rank_objectives, "it must still rank; design-only is not disabled"
    assert tpp.gates_for("small_molecule"), "it must still gate"
    assert tpp.gate_controls("small_molecule"), "it must still have controls"


def test_peptide_gates_carry_no_lipinski_rules():
    """Lipinski and ADMET rules are meaningless for a 1,000 Da cyclic peptide."""
    forbidden = {"mw_max", "clogp_max", "qed_min", "pains", "brenk", "tpsa_max",
                 "hbd_max", "hba_max", "rotatable_bonds_max"}
    for path in sorted(TPP_DIR.glob("*.yaml")):
        tpp = load_tpp(path)
        leaked = forbidden & set(tpp.gates_for("peptide"))
        assert not leaked, f"{tpp.name} applies {leaked} to peptides"


def test_bias_is_never_a_ranker():
    for path in sorted(TPP_DIR.glob("*.yaml")):
        tpp = load_tpp(path)
        for obj in tpp.objectives:
            if obj.name == "pathway_bias":
                assert obj.role == "flag"
                assert obj.weight == 0.0
                assert obj.validated is False


def test_gate_controls_are_the_independent_ones_only():
    tpp = load_tpp(TPP_DIR / "tocolytic.yaml")
    gate = tpp.gate_controls("small_molecule")
    assert "retosiban" not in gate, "the inactive co-crystal ligand cannot gate"
    assert "epelsiban" not in gate, "a co-crystal scaffold analog cannot gate"
    assert gate, "something independent must remain to rest a verdict on"


# -- refusals ---------------------------------------------------------------
def test_missing_rediscovery_validation_is_refused(tmp_path):
    doc = dict(MINIMAL)
    del doc["rediscovery_validation"]
    with pytest.raises(TPPError, match="rediscovery_validation"):
        load_tpp(write(tmp_path, doc))


def test_benchmarkable_without_validation_is_refused(tmp_path):
    doc = dict(MINIMAL, status="benchmarkable")
    doc["rediscovery_validation"] = {"available": False, "reason": "no data"}
    with pytest.raises(TPPError, match="benchmarkable"):
        load_tpp(write(tmp_path, doc))


def test_a_flag_with_a_weight_is_refused(tmp_path):
    doc = dict(MINIMAL)
    doc["objectives"] = [
        {"name": "affinity", "weight": 1.0, "goal": "maximize", "tier": "A",
         "desirability": dict(DESIRABILITY)},
        {"name": "bias", "weight": 0.5, "goal": "maximize", "role": "flag",
         "tier": "A"},
    ]
    with pytest.raises(TPPError, match="gate or a flag must not also be a ranker"):
        load_tpp(write(tmp_path, doc))


def test_weights_must_sum_to_one(tmp_path):
    doc = dict(MINIMAL)
    doc["objectives"] = [
        {"name": "a", "weight": 0.5, "goal": "maximize", "tier": "A",
         "desirability": dict(DESIRABILITY)},
        {"name": "b", "weight": 0.2, "goal": "maximize", "tier": "A",
         "desirability": dict(DESIRABILITY)},
    ]
    with pytest.raises(TPPError, match="sum to"):
        load_tpp(write(tmp_path, doc))


def test_controls_must_be_grouped_by_structure_conflict(tmp_path):
    doc = dict(MINIMAL)
    doc["controls"] = {"small_molecule": {"positive": ["something"]}}
    with pytest.raises(TPPError, match="structure_conflict"):
        load_tpp(write(tmp_path, doc))


def test_a_docking_block_must_name_a_backend(tmp_path):
    doc = dict(MINIMAL)
    doc["docking"] = {"small_molecule": {"exhaustiveness": 8}}
    with pytest.raises(TPPError, match="backend"):
        load_tpp(write(tmp_path, doc))


def test_unknown_direction_is_refused(tmp_path):
    with pytest.raises(TPPError, match="direction"):
        load_tpp(write(tmp_path, dict(MINIMAL, direction="inhibitor")))


def test_fingerprint_is_stable_and_content_sensitive(tmp_path):
    a = load_tpp(write(tmp_path, MINIMAL, "a.yaml"))
    b = load_tpp(write(tmp_path, MINIMAL, "b.yaml"))
    assert fingerprint(a) == fingerprint(b), "same content, same hash"
    c = load_tpp(write(tmp_path, dict(MINIMAL, clinical_need="other"), "c.yaml"))
    assert fingerprint(a) != fingerprint(c)


# ---------------------------------------------------------------------------
# Evidence tiers. The rule the schema exists to enforce is that unreliable
# predictions get no ranking authority, so these are refusals.
# ---------------------------------------------------------------------------
def test_an_objective_without_a_tier_is_refused(tmp_path):
    doc = dict(MINIMAL)
    doc["objectives"] = [{"name": "affinity", "weight": 1.0, "goal": "maximize",
                          "desirability": dict(DESIRABILITY)}]
    with pytest.raises(TPPError, match="evidence tier"):
        load_tpp(write(tmp_path, doc))


def test_a_tier_c_objective_with_a_weight_is_refused(tmp_path):
    """The central rule: Tier C evidence may not rank."""
    doc = dict(MINIMAL)
    doc["objectives"] = [
        {"name": "affinity", "weight": 1.0, "goal": "maximize", "tier": "A",
         "desirability": dict(DESIRABILITY)},
        {"name": "bias", "weight": 0.0, "goal": "maximize", "role": "flag",
         "tier": "C"},
    ]
    ok = load_tpp(write(tmp_path, doc))          # flag with no weight is fine
    assert [o.name for o in ok.tier_c_objectives] == ["bias"]

    doc["objectives"][1]["weight"] = 0.5
    doc["objectives"][1]["role"] = "rank"
    with pytest.raises(TPPError, match="Tier C"):
        load_tpp(write(tmp_path, doc))


def test_a_tier_c_objective_cannot_have_role_rank(tmp_path):
    doc = dict(MINIMAL)
    doc["objectives"] = [
        {"name": "affinity", "weight": 1.0, "goal": "maximize", "tier": "C",
         "role": "rank", "desirability": dict(DESIRABILITY)}]
    with pytest.raises(TPPError, match="Tier C"):
        load_tpp(write(tmp_path, doc))


def test_an_unknown_tier_is_refused(tmp_path):
    doc = dict(MINIMAL)
    doc["objectives"] = [{"name": "affinity", "weight": 1.0, "goal": "maximize",
                          "tier": "Z", "desirability": dict(DESIRABILITY)}]
    with pytest.raises(TPPError, match="tier"):
        load_tpp(write(tmp_path, doc))


def test_a_ranking_objective_needs_a_desirability_block(tmp_path):
    doc = dict(MINIMAL)
    doc["objectives"] = [{"name": "affinity", "weight": 1.0, "goal": "maximize",
                          "tier": "A"}]
    with pytest.raises(TPPError, match="desirability"):
        load_tpp(write(tmp_path, doc))


def test_a_desirability_block_needs_a_citation(tmp_path):
    """A breakpoint is a scientific judgement; it must say where it came from."""
    doc = dict(MINIMAL)
    d = {k: v for k, v in DESIRABILITY.items() if k != "citation"}
    doc["objectives"] = [{"name": "affinity", "weight": 1.0, "goal": "maximize",
                          "tier": "A", "desirability": d}]
    with pytest.raises(TPPError, match="citation"):
        load_tpp(write(tmp_path, doc))


def test_shipped_profiles_never_weight_tier_c():
    for path in sorted(TPP_DIR.glob("*.yaml")):
        tpp = load_tpp(path)
        for o in tpp.tier_c_objectives:
            assert o.weight == 0.0, f"{tpp.name}: {o.name} is Tier C with a weight"
            assert o.role in ("gate", "flag")


def test_the_defective_models_are_all_tier_c():
    """bias, selectivity and predicted toxicity are the known-defective terms."""
    tpp = load_tpp(TPP_DIR / "tocolytic.yaml")
    names = {o.name for o in tpp.tier_c_objectives}
    assert {"pathway_bias", "selectivity_margin_v1ar"} <= names


# ---------------------------------------------------------------------------
# Desirability transforms, on values where the answer is arithmetic.
# ---------------------------------------------------------------------------
def test_larger_is_better_desirability():
    from oxtr_design_bench.tpp import Desirability
    d = Desirability("larger_is_better", lower=0.1, target=0.7, citation="x")
    assert d(0.05) == 0.0
    assert d(0.7) == 1.0
    assert d(0.9) == 1.0
    assert d(0.4) == pytest.approx(0.5)
    assert d(None) is None, "a missing value is not an undesirable value"


def test_smaller_is_better_desirability():
    from oxtr_design_bench.tpp import Desirability
    d = Desirability("smaller_is_better", lower=7.0, target=3.0, citation="x")
    assert d(8.0) == 0.0
    assert d(3.0) == 1.0
    assert d(1.0) == 1.0
    assert d(5.0) == pytest.approx(0.5)


def test_hump_desirability_is_two_sided():
    from oxtr_design_bench.tpp import Desirability
    d = Desirability("hump", lower=20.0, target=40.0, target_upper=90.0,
                     upper=140.0, citation="x")
    assert d(10.0) == 0.0
    assert d(40.0) == 1.0
    assert d(65.0) == 1.0
    assert d(90.0) == 1.0
    assert d(150.0) == 0.0
    assert d(30.0) == pytest.approx(0.5)
    assert d(115.0) == pytest.approx(0.5)


# -- applicability and soft objectives -------------------------------------
def _with_objective(**extra):
    doc = dict(MINIMAL, modalities=["small_molecule", "peptide"])
    obj = dict(doc["objectives"][0], **extra)
    doc["objectives"] = [obj]
    return doc


def test_applies_to_and_hard_default_to_unrestricted_and_hard(tmp_path):
    t = load_tpp(write(tmp_path, _with_objective()))
    o = t.objectives[0]
    assert o.applies_to == () and o.hard is True
    assert t.applicable("affinity", "peptide")        # no restriction
    assert t.soft_floor is None


def test_applicable_respects_applies_to_and_unknown_modality(tmp_path):
    t = load_tpp(write(tmp_path, _with_objective(applies_to=["small_molecule"])))
    assert t.applicable("affinity", "small_molecule")
    assert not t.applicable("affinity", "peptide")
    assert t.applicable("affinity", None)   # undeclared modality: old behaviour


def test_applies_to_with_unknown_modality_is_refused(tmp_path):
    with pytest.raises(TPPError, match="unknown modality"):
        load_tpp(write(tmp_path, _with_objective(applies_to=["antibody"])))


def test_applies_to_outside_the_profile_modalities_is_refused(tmp_path):
    doc = _with_objective(applies_to=["peptide"])
    doc["modalities"] = ["small_molecule"]
    with pytest.raises(TPPError, match="not one of this profile's modalities"):
        load_tpp(write(tmp_path, doc))


def test_a_soft_objective_needs_a_declared_floor(tmp_path):
    with pytest.raises(TPPError, match="soft_floor is not declared"):
        load_tpp(write(tmp_path, _with_objective(hard=False)))


@pytest.mark.parametrize("floor", [0.0, 1.0, -0.1, 1.5])
def test_the_floor_must_lie_strictly_between_zero_and_one(tmp_path, floor):
    doc = _with_objective(hard=False)
    doc["ranking"] = {"soft_floor": floor}
    with pytest.raises(TPPError, match="strictly between"):
        load_tpp(write(tmp_path, doc))


def test_a_declared_floor_loads(tmp_path):
    doc = _with_objective(hard=False)
    doc["ranking"] = {"soft_floor": 0.05}
    t = load_tpp(write(tmp_path, doc))
    assert t.soft_floor == 0.05 and t.objectives[0].hard is False


def test_only_ranking_objectives_can_be_soft(tmp_path):
    doc = _with_objective(hard=False, role="flag", weight=0.0)
    doc["ranking"] = {"soft_floor": 0.05}
    with pytest.raises(TPPError, match="only ranking objectives can be soft"):
        load_tpp(write(tmp_path, doc))


def test_only_synthetic_accessibility_ranks_and_the_oral_terms_are_flags():
    """The project is not focused on oral drugs, so the three terms derived from
    oral small-molecule data are reported, never ranked."""
    oral = {"qed", "aqueous_solubility", "oral_absorption_shape"}
    for p in sorted(TPP_DIR.glob("*.yaml")):
        t = load_tpp(p)
        ranked = {o.name: o for o in t.rank_objectives}
        assert set(ranked) == {"synthetic_accessibility"}, p.name
        sa = ranked["synthetic_accessibility"]
        assert sa.weight == 1.0 and sa.hard is False, p.name
        assert sa.applies_to == ("small_molecule",), p.name
        assert t.soft_floor is not None, p.name
        flags = {o.name: o for o in t.flag_objectives}
        for name in oral:
            assert flags[name].weight == 0.0, (p.name, name)
