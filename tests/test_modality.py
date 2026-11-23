"""Both modalities through one protocol, and the places they must differ.

The point of the protocol is that audit, bench and triage never branch on
modality. The point of these tests is that the two implementations really do
satisfy it, and that the peptide path does NOT inherit small-molecule rules.
"""
from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("rdkit")

from oxtr_design_bench.modality import Modality, Entity, get, registry  # noqa: E402
from oxtr_design_bench.modality.peptide import (OXYTOCIN_SEQ, PeptideSpec)  # noqa: E402

# Public drug SMILES, written by hand. Nothing generated.
IBUPROFEN = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"
# A deliberately awful molecule: a catechol-quinone PAINS motif.
PAINS_LIKE = "O=C1C=CC(=O)C=C1"


@pytest.fixture
def sm():
    return get("small_molecule")


@pytest.fixture
def pep():
    return get("peptide")


def test_both_modalities_satisfy_the_protocol(sm, pep):
    for m in (sm, pep):
        assert isinstance(m, Modality), f"{m.name} does not satisfy the protocol"
        for op in ("represent", "featurize", "propose", "gates", "dock",
                   "domain_distance", "cost_proxy"):
            assert callable(getattr(m, op)), f"{m.name} lacks {op}()"


def test_registry_names_both(sm, pep):
    assert set(registry()) == {"small_molecule", "peptide"}


def test_unknown_modality_lists_what_exists():
    with pytest.raises(KeyError, match="small_molecule"):
        get("protein")


# -- small molecule ---------------------------------------------------------
def test_represent_computes_properties_and_canonicalises(sm):
    ent = sm.represent({"smiles": "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "name": "ibuprofen"})
    assert ent is not None
    assert ent.structure == sm.represent({"smiles": IBUPROFEN}).structure
    assert 205 < ent.properties["mw"] < 207
    assert ent.properties["hbd"] == 1
    assert ent.properties["rotatable_bonds"] >= 3


def test_unparseable_input_is_dropped_and_counted(sm):
    ents = sm.represent_many([{"smiles": IBUPROFEN}, {"smiles": "not-a-molecule"},
                              {"smiles": PARACETAMOL}])
    assert len(ents) == 2
    assert sm.last_dropped == 1


def test_featurize_drops_rather_than_imputes(sm):
    """A zero fingerprint would read as 'out of domain', not 'unknown'."""
    good = sm.represent({"smiles": IBUPROFEN})
    bad = Entity(identifier="x", modality="small_molecule", structure="@@@bad@@@")
    X, kept = sm.featurize([good, bad, good])
    assert X.shape == (2, sm.fp_nbits)
    assert kept == [0, 2]
    assert X.sum() > 0


def test_gates_reject_on_a_numeric_limit(sm):
    ent = sm.represent({"smiles": IBUPROFEN})
    res = sm.gates(ent, {"mw_max": 150.0})
    assert not res.passed
    assert any("mw=" in f for f in res.failures)
    assert sm.gates(ent, {"mw_max": 400.0}).passed


def test_pains_and_brenk_gates_fire(sm):
    ent = sm.represent({"smiles": PAINS_LIKE})
    res = sm.gates(ent, {"pains": "reject", "brenk": "reject"})
    assert not res.passed, "a quinone should trip PAINS or Brenk"


def test_domain_gates_are_deferred_to_triage_not_ignored(sm):
    ent = sm.represent({"smiles": IBUPROFEN})
    res = sm.gates(ent, {"require_in_domain": True})
    assert any("require_in_domain" in n for n in res.not_evaluated), (
        "a gate the modality cannot enforce must appear as not-evaluated, so the "
        "TPP's intent is visible rather than silently dropped")


def test_small_molecule_propose_refuses_rather_than_improvising(sm):
    ent = sm.represent({"smiles": IBUPROFEN})
    with pytest.raises(NotImplementedError, match="external generator"):
        sm.propose(ent, 10)


def test_domain_distance_is_measured_against_a_self_calibrated_floor(sm):
    train = sm.represent_many([{"smiles": s} for s in
                               [PARACETAMOL, "CC(=O)Nc1ccccc1",
                                "CC(=O)Nc1ccc(OC)cc1", "CC(=O)Nc1ccc(C)cc1",
                                "CC(=O)Nc1ccc(Cl)cc1"]])
    near = sm.represent({"smiles": "CC(=O)Nc1ccc(F)cc1"})
    far = sm.represent({"smiles": "CCCCCCCCCCCCCCCC(=O)O"})
    r_near = sm.domain_distance(near, train)
    r_far = sm.domain_distance(far, train)
    assert r_near.in_domain is True
    assert r_near.abstain is False
    assert r_far.in_domain is False
    assert r_far.abstain is True
    assert r_near.distance > r_far.distance
    assert "self-calibrated floor" in r_near.detail


# -- peptide ----------------------------------------------------------------
def test_oxytocin_parses_and_measures(pep):
    ent = pep.represent({"sequence": OXYTOCIN_SEQ, "name": "oxytocin",
                         "bridge": "disulfide"})
    assert ent is not None
    p = ent.properties
    assert p["length"] == 9
    assert p["cyclic"] is True
    assert p["bridge"] == "disulfide"
    assert p["free_cysteine"] == 0, "both cysteines are in the bridge"
    assert 950 < p["mw_estimate"] < 1060, p["mw_estimate"]


def test_the_carba_bridge_scores_more_stable_than_the_disulfide(pep):
    """Carbetocin's carba bridge is the ambient-stability precedent."""
    disulfide = pep.represent({"sequence": OXYTOCIN_SEQ, "bridge": "disulfide"})
    carba = pep.represent({"sequence": OXYTOCIN_SEQ, "bridge": "carba"})
    assert (carba.properties["ambient_stability_proxy"]
            > disulfide.properties["ambient_stability_proxy"])
    assert (carba.properties["spps_cost_units"]
            > disulfide.properties["spps_cost_units"]), "stability costs money"


def test_a_linear_peptide_fails_the_cyclic_gate(pep):
    ent = pep.represent({"sequence": OXYTOCIN_SEQ, "bridge": "none"})
    res = pep.gates(ent, {"require_cyclic": True})
    assert not res.passed
    assert any("not cyclic" in f for f in res.failures)


def test_non_natural_residues_parse_and_cost_more(pep):
    plain = pep.represent({"sequence": "CYIQNCPLG"})
    modified = pep.represent({"sequence": "CY[Tyr(OMe)]QNCPLG"})
    assert modified is not None
    assert modified.properties["n_non_natural"] == 1
    assert (modified.properties["spps_cost_units"]
            > plain.properties["spps_cost_units"])


def test_an_unknown_residue_token_is_refused(pep):
    assert pep.represent({"sequence": "CY[Zzz]QNCPLG"}) is None


def test_lipinski_rules_are_reported_as_inapplicable_not_applied(pep):
    """A peptide gate block containing a small-molecule rule is an error."""
    ent = pep.represent({"sequence": OXYTOCIN_SEQ})
    res = pep.gates(ent, {"mw_max": 500.0, "length_max": 14})
    assert res.passed, "a 1,000 Da peptide must not fail a 500 Da Lipinski cut"
    assert any("does not apply to peptides" in n for n in res.not_evaluated)


def test_propose_enumerates_deterministically(pep):
    seed = pep.represent({"sequence": OXYTOCIN_SEQ, "name": "OT"})
    a = pep.propose(seed, 20, positions=[1, 2], substitutions=["A", "V", "L"])
    b = pep.propose(seed, 20, positions=[1, 2], substitutions=["A", "V", "L"])
    assert [e.identifier for e in a] == [e.identifier for e in b]
    assert len(a) == 6
    assert all(e.provenance == "enumerated" for e in a)
    assert all(e.properties["parent"] == "OT" for e in a)


def test_propose_can_swap_the_bridge(pep):
    seed = pep.represent({"sequence": OXYTOCIN_SEQ, "name": "OT"})
    out = pep.propose(seed, 10, positions=[1], substitutions=["A"],
                      bridges=["carba"])
    assert out
    assert all(e.properties["bridge"] == "carba" for e in out)
    assert "/carba" in out[0].identifier


def test_propose_needs_a_sequence_not_a_smiles(pep):
    ent = pep.represent({"smiles": "CCN", "name": "x"})
    assert ent is not None
    assert ent.properties["representation"] == "smiles_only"
    with pytest.raises(ValueError, match="cannot be enumerated"):
        pep.propose(ent, 5)


def test_featurize_is_fixed_width_across_analogs(pep):
    seed = pep.represent({"sequence": OXYTOCIN_SEQ})
    analogs = pep.propose(seed, 8, positions=[2, 3], substitutions=["A", "V"])
    X, kept = pep.featurize([seed, *analogs])
    assert X.shape[0] == len(analogs) + 1
    assert len(set([X.shape[1]])) == 1
    assert kept == list(range(len(analogs) + 1))


def test_domain_distance_uses_sequence_identity(pep):
    known = [pep.represent({"sequence": OXYTOCIN_SEQ})]
    close = pep.represent({"sequence": "CYIQNCPLA"})       # one substitution
    far = pep.represent({"sequence": "AAAAAAAAA"})
    assert pep.domain_distance(close, known).in_domain is True
    assert pep.domain_distance(far, known).in_domain is False


def test_protease_sites_are_counted_as_a_proxy(pep):
    clean = pep.represent({"sequence": "CGGGGGCPG"})
    dirty = pep.represent({"sequence": "CKRKRKCPG"})
    assert (dirty.properties["protease_sites"]
            > clean.properties["protease_sites"])
    assert dirty.properties["protease_detail"], "the sites must be named, not just counted"


def test_free_cysteine_is_detected(pep):
    ent = pep.represent({"sequence": "CYIQNCPLC", "bridge": "disulfide"})
    assert ent.properties["free_cysteine"] == 1
    res = pep.gates(ent, {"forbid_free_cysteine": True})
    assert not res.passed
    assert any("free cysteine" in f for f in res.failures)


def test_peptide_spec_round_trips(pep):
    spec = PeptideSpec.parse("CY[Tyr(OEt)]QNCPLG", bridge="carba")
    assert spec is not None
    assert spec.residues[2] == "Tyr(OEt)"
    assert "[Tyr(OEt)]" in spec.sequence()
    assert "bridge=carba" in spec.descriptor()


# -- redaction --------------------------------------------------------------
def test_redaction_removes_the_structure_and_keeps_the_properties(sm):
    ent = sm.represent({"smiles": IBUPROFEN, "name": "x"})
    red = ent.redact(salt="s1")
    assert red.structure is None
    assert red.redacted is True
    assert red.properties["mw"] == ent.properties["mw"]
    assert red.identifier != ent.identifier
    assert red.safe_label() == red.identifier


def test_the_salt_changes_the_hash(sm):
    ent = sm.represent({"smiles": IBUPROFEN})
    assert ent.hashed_id("a") != ent.hashed_id("b")
    assert ent.hashed_id("a") == ent.hashed_id("a")


# -- docking dispatch -------------------------------------------------------
def test_peptide_dock_reports_not_run_rather_than_a_number(pep):
    ent = pep.represent({"sequence": OXYTOCIN_SEQ})
    res = pep.dock(ent, {"backend": "none",
                         "reason": "GNINA is uncalibrated above ~1,000 Da"})
    assert res.status == "not_run"
    assert res.score is None
    assert res.usable_for_ranking is False
    assert "uncalibrated" in res.detail


def test_gnina_refuses_a_ligand_beyond_its_calibrated_range(pep):
    ent = pep.represent({"sequence": OXYTOCIN_SEQ})
    res = pep.dock(ent, {"backend": "gnina"})
    assert res.status == "not_run"
    assert "beyond the" in res.detail
    assert "gnina_lowconf" in res.detail, (
        "the refusal must name the way to get a flagged score deliberately")


def test_an_unknown_backend_names_the_ones_that_exist(sm):
    ent = sm.represent({"smiles": IBUPROFEN})
    res = sm.dock(ent, {"backend": "autodock_vina_42"})
    assert res.status == "not_run"
    assert "gnina" in res.detail
