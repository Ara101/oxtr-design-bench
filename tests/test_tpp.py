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

MINIMAL = {
    "name": "demo",
    "clinical_need": "a need",
    "direction": "antagonist",
    "modalities": ["small_molecule"],
    "rediscovery_validation": {"available": True, "reason": "enough data"},
    "objectives": [{"name": "affinity", "weight": 1.0, "goal": "maximize"}],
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
        {"name": "affinity", "weight": 1.0, "goal": "maximize"},
        {"name": "bias", "weight": 0.5, "goal": "maximize", "role": "flag"},
    ]
    with pytest.raises(TPPError, match="gate or a flag must not also be a ranker"):
        load_tpp(write(tmp_path, doc))


def test_weights_must_sum_to_one(tmp_path):
    doc = dict(MINIMAL)
    doc["objectives"] = [
        {"name": "a", "weight": 0.5, "goal": "maximize"},
        {"name": "b", "weight": 0.2, "goal": "maximize"},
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
