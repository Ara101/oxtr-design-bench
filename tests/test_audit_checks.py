"""Audit checks on synthetic structures where the right answer is constructed.

The alignment tests build two tiny PDB files and move one of them a known
distance, so "the box is 35 A from the receptor" is a fact of the fixture rather
than a judgement about real data.
"""
from __future__ import annotations

import numpy as np
import pytest

from oxtr_design_bench.audit import (alignment, applicability, null_models,
                                     receptor_checks, replicates)

CA_NAMES = ["ALA", "GLY", "LEU", "VAL", "SER", "THR", "PHE", "TYR"]


def make_pdb(path, chain="A", n=60, offset=(0.0, 0.0, 0.0), start=35,
             het=None, terminus_offset=None):
    """A minimal helix-ish chain of CA atoms, plus optional HETATM ligand."""
    lines = []
    serial = 0
    for i in range(n):
        resi = start + i
        t = i * 0.3
        x, y, z = 3.0 * np.cos(t), 3.0 * np.sin(t), 1.5 * i
        if terminus_offset is not None and resi <= start + 4:
            x, y, z = terminus_offset
        x, y, z = x + offset[0], y + offset[1], z + offset[2]
        serial += 1
        lines.append(
            f"ATOM  {serial:5d}  CA  {CA_NAMES[i % len(CA_NAMES)]:>3s} "
            f"{chain}{resi:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00"
            f"          C")
    for resname, coords in (het or {}).items():
        for (x, y, z) in coords:
            serial += 1
            lines.append(
                f"HETATM{serial:5d}  C1  {resname:>3s} "
                f"{chain}{900:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00"
                f"          C")
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8", newline="\n")
    return path


# -- box on pocket ----------------------------------------------------------
def test_box_derived_from_a_cocrystal_ligand(tmp_path):
    lig = [(0.0, 0.0, 40.0), (1.0, 0.5, 41.0), (-1.0, -0.5, 39.0),
           (0.5, 1.0, 40.5), (-0.5, -1.0, 40.2), (0.2, 0.3, 40.8),
           (1.2, -0.4, 40.1)]
    p = make_pdb(tmp_path / "inactive.pdb", het={"LIG": lig})
    box = alignment.box_from_cocrystal(alignment.read_pdb(p))
    assert box is not None
    assert "cocrystal_ligand:LIG" in box.source
    assert abs(box.center[2] - 40.2) < 1.0
    assert min(box.size) >= 22.0


def test_a_misplaced_active_receptor_fails_the_gate(tmp_path):
    """The fault this check exists for: one state 35 A from the box."""
    lig = [(0.0, 0.0, 40.0)] * 3 + [(1.0, 0.5, 41.0), (-1.0, -0.5, 39.0),
                                    (0.5, 1.0, 40.5), (0.2, 0.3, 40.8)]
    inactive = make_pdb(tmp_path / "inactive.pdb", chain="A", het={"NU2": lig})
    # Chain R displaced 60 A in x; chain G (a stand-in G protein) left near the box.
    active = make_pdb(tmp_path / "active.pdb", chain="R", offset=(60.0, 0.0, 0.0))
    gprot = make_pdb(tmp_path / "gprot.pdb", chain="G", offset=(0.0, 4.0, 25.0))
    (tmp_path / "active_complex.pdb").write_text(
        active.read_text() + gprot.read_text(), encoding="utf-8", newline="\n")

    rep = alignment.audit_alignment(
        tmp_path / "active_complex.pdb", inactive,
        active_chain="R", inactive_chain="A", threshold=5.0)

    assert rep.verdict == "FAIL"
    assert rep.nearest["active"] > 30
    assert rep.nearest["inactive"] < 15
    assert "G" in rep.nearest_non_receptor
    assert any("did not sample the pocket" in m for m in rep.messages)
    assert any("chain G" in m for m in rep.messages), (
        "the report must name what the scores were actually against")


def test_a_correct_superposition_passes(tmp_path):
    # Centred on the helix itself: at i=29 the trace sits near (-2.3, 1.9, 43.5),
    # so a ligand there is genuinely in contact with both receptors.
    lig = [(-2.3, 1.9, 43.5), (-1.8, 2.4, 44.0), (-2.8, 1.4, 43.0),
           (-2.1, 2.1, 43.8), (-2.5, 1.7, 43.2), (-2.2, 2.0, 43.6),
           (-2.4, 1.8, 43.4)]
    inactive = make_pdb(tmp_path / "inactive.pdb", chain="A", het={"NU2": lig})
    active = make_pdb(tmp_path / "active.pdb", chain="R", offset=(0.4, 0.2, 0.3))
    rep = alignment.audit_alignment(active, inactive, "R", "A", threshold=5.0)
    assert rep.verdict == "PASS", rep.messages
    assert rep.matched_residues > 50


def test_repair_superposes_trims_and_strips_both_ligands(tmp_path):
    lig = [(0.0, 0.0, 40.0), (1.0, 0.5, 41.0), (-1.0, -0.5, 39.0),
           (0.5, 1.0, 40.5), (0.2, 0.3, 40.8), (1.2, -0.4, 40.1)]
    inactive = make_pdb(tmp_path / "inactive.pdb", chain="A", n=80, start=35,
                        het={"NU2": lig})
    active = make_pdb(tmp_path / "active.pdb", chain="R", n=60, start=35,
                      offset=(40.0, 0.0, 0.0))

    info = alignment.repair_alignment(
        active, inactive, "R", "A",
        tmp_path / "act_fixed.pdb", tmp_path / "ina_fixed.pdb")

    assert info["matched_residues"] == 60
    assert info["trimmed_residue_range"] == [35, 94]
    assert "NU2" in info["stripped_hetero"]
    text = (tmp_path / "ina_fixed.pdb").read_text()
    assert "NU2" not in text, "the co-crystal ligand must be stripped"
    assert info["superposition_ca_rmsd_angstrom"] < 0.01, (
        "the two fixtures are the same shape, so the fit should be near-exact")


def test_refuses_to_superpose_on_too_few_matches(tmp_path):
    a = make_pdb(tmp_path / "a.pdb", chain="R", n=10, start=1)
    b = make_pdb(tmp_path / "b.pdb", chain="A", n=10, start=500)
    with pytest.raises(ValueError, match="matched CA pairs"):
        alignment.repair_alignment(a, b, "R", "A", tmp_path / "x.pdb",
                                   tmp_path / "y.pdb")


# -- receptor hygiene -------------------------------------------------------
def test_a_terminus_in_the_box_fails(tmp_path):
    box = alignment.Box(center=np.array([0.0, 0.0, 40.0]),
                        size=np.array([22.0, 22.0, 22.0]))
    # Residues 35-39 placed inside the box.
    model = make_pdb(tmp_path / "model.pdb", chain="A", n=60, start=35,
                     terminus_offset=(0.0, 0.0, 40.0))
    reference = make_pdb(tmp_path / "ref.pdb", chain="A", n=60, start=35)
    check = receptor_checks.terminus_in_box(model, box, chain="A",
                                           terminus_residues=40,
                                           reference_pdb=reference,
                                           reference_chain="A")
    assert check.verdict == "FAIL"
    assert check.values["n_terminal_atoms_in_box"] == 5
    assert check.values["reference_n_terminal_atoms_in_box"] == 0
    assert "blocks peptide ligands" in check.detail


def test_a_substitution_deleted_by_trimming_is_caught():
    check = receptor_checks.trim_range_covers([35, 338], ["L206V", "E339K"])
    assert check.verdict == "FAIL"
    assert check.values["outside"] == ["E339K"]
    assert "would delete them" in check.detail


def test_a_trim_range_that_covers_everything_passes():
    check = receptor_checks.trim_range_covers([35, 400], ["L206V", "E339K"])
    assert check.verdict == "PASS"


def test_a_mislabelled_model_is_caught(tmp_path):
    """Residue 38 of the fixture is VAL; claiming it is MET must fail."""
    model = make_pdb(tmp_path / "m.pdb", chain="A", n=60, start=35)
    ok = receptor_checks.substitution_present(model, ["V38M"], chain="A")
    assert ok[0].verdict == "FAIL"
    assert "still the wild-type" in ok[0].detail
    good = receptor_checks.substitution_present(model, ["M38V"], chain="A")
    assert good[0].verdict == "PASS"


def test_an_absent_residue_names_the_trim_as_the_cause(tmp_path):
    model = make_pdb(tmp_path / "m.pdb", chain="A", n=60, start=35)
    out = receptor_checks.substitution_present(model, ["E339K"], chain="A")
    assert out[0].verdict == "FAIL"
    assert "DELETED by the trim" in out[0].detail


# -- replicates -------------------------------------------------------------
def test_an_effect_below_the_noise_is_unresolved():
    """Independent noise in both conditions, as a real replicate run has."""
    rng = np.random.default_rng(0)
    a = list(-8.0 + rng.normal(0, 0.5, 5))
    b = list(-7.95 + rng.normal(0, 0.5, 5))    # a 0.05 effect under 0.5 noise
    d = replicates.paired_delta("lig", a, b)
    assert d.verdict == "unresolved"
    assert d.direction is None


def test_zero_scatter_is_confounded_not_infinitely_precise():
    """b = a + c has no scatter, so a nonzero difference would always 'resolve'.

    Zero spread across replicates means they are not independent -- the same
    conformer re-scored, or a cached result returned N times -- so the honest
    verdict is that no uncertainty was measured.
    """
    a = [-8.0, -8.4, -7.6, -8.1, -7.9]
    b = [x + 0.05 for x in a]
    d = replicates.paired_delta("lig", a, b)
    assert d.verdict == "CONFOUNDED"
    assert d.sd == 0.0
    assert "not independent" in d.detail


def test_a_large_effect_is_resolved():
    """Independent scatter in each condition, with a 2 kcal/mol separation."""
    rng = np.random.default_rng(7)
    a = list(-9.0 + rng.normal(0, 0.1, 5))
    b = list(-7.0 + rng.normal(0, 0.1, 5))
    d = replicates.paired_delta("lig", a, b)
    assert d.verdict == "resolved"
    assert d.direction is not None


def test_a_single_conformer_is_confounded_not_unresolved():
    d = replicates.paired_delta("lig", [-9.0], [-7.0])
    assert d.verdict == "CONFOUNDED"
    assert "scatter was never measured" in d.detail


def test_noise_floor_is_measured_from_the_run():
    rng = np.random.default_rng(1)
    scores = {f"lig{i}": {"active": list(rng.normal(-8, 0.4, 5)),
                          "inactive": list(rng.normal(-7.9, 0.4, 5))}
              for i in range(6)}
    rep = replicates.audit_replicates(scores, requested=5)
    assert rep.noise_floor is not None
    assert 0.1 < rep.noise_floor < 1.0
    assert rep.verdict in ("WARN", "PARTIAL", "WARN")
    assert any("noise floor" in m for m in rep.messages)


def test_short_replicate_counts_are_reported():
    rep = replicates.audit_replicates(
        {"a": {"active": [-8.0], "inactive": [-7.0]}}, requested=5)
    assert any("n=1" in m for m in rep.messages)


# -- null model -------------------------------------------------------------
def test_with_one_structure_every_effect_is_confounded():
    ref = {"m1": {"lig1": -8.0, "lig2": -7.5, "lig3": -9.0}}
    groups = {"A38V": {"m1": {"lig1": -8.4, "lig2": -7.9, "lig3": -9.4}}}
    rep = null_models.audit_null(ref, groups)
    assert rep.verdict == "CONFOUNDED"
    assert rep.effects[0].verdict == "CONFOUNDED"
    assert any("at least two independent structures" in m for m in rep.messages)


def test_an_effect_inside_the_same_sequence_null_is_not_an_effect():
    """A significant p-value does not rescue an unattributable difference."""
    rng = np.random.default_rng(2)
    ligs = [f"lig{i}" for i in range(20)]
    base = {l: float(v) for l, v in zip(ligs, rng.normal(-8, 1, 20))}
    # Two wild-type structures differing by 0.4 on every ligand: pure noise.
    ref = {"m1": base, "m2": {l: v + 0.4 for l, v in base.items()}}
    # A "variant" offset by 0.2, i.e. smaller than the same-sequence spread.
    groups = {"P108A": {"m1": {l: v + 0.2 for l, v in base.items()}}}
    rep = null_models.audit_null(ref, groups)
    eff = rep.effects[0]
    assert rep.null.available
    assert eff.verdict == "within prediction noise"
    if eff.p_value is not None and eff.p_value < 0.05:
        assert "significant and irrelevant" in eff.detail


def test_an_effect_above_the_null_resolves():
    rng = np.random.default_rng(3)
    ligs = [f"lig{i}" for i in range(20)]
    base = {l: float(v) for l, v in zip(ligs, rng.normal(-8, 1, 20))}
    ref = {"m1": base, "m2": {l: v + 0.05 for l, v in base.items()}}
    groups = {"L206V": {"m1": {l: v + 2.0 for l, v in base.items()}}}
    rep = null_models.audit_null(ref, groups, conformer_floor=0.5)
    assert rep.effects[0].verdict == "resolved"
    assert rep.verdict == "PASS"


# -- applicability domain ---------------------------------------------------
@pytest.fixture
def sm():
    pytest.importorskip("rdkit")
    from oxtr_design_bench.modality import get
    return get("small_molecule")


# Hand-written public drug SMILES. Nothing generated, nothing proprietary.
# A tight congeneric series: substituted acetanilides, as a real training set
# for one chemotype would be.
ACETANILIDES = [
    "CC(=O)Nc1ccc(O)cc1",                      # paracetamol
    "CC(=O)Nc1ccccc1",                         # acetanilide
    "CC(=O)Nc1ccc(OC)cc1",                     # methacetin
    "CC(=O)Nc1ccc(C)cc1",                      # 4-methylacetanilide
    "CC(=O)Nc1ccc(Cl)cc1",
    "CC(=O)Nc1ccc(Br)cc1",
    "CC(=O)Nc1ccc(CC)cc1",
    "CC(=O)Nc1ccc(OCC)cc1",                    # phenacetin
]
# A chemically unrelated, diverse set: no amide, no aromatic ring in either.
VERY_DIFFERENT = [
    "C(C(C(C(C(CO)O)O)O)O)O",                  # a sugar alcohol
    "CCCCCCCCCCCCCCCCCC(=O)O",                 # stearic acid
]
# A diverse training set, for contrast with the tight one above.
DIVERSE_DRUGS = ACETANILIDES[:2] + [
    "CC(C)Cc1ccc(C(C)C(=O)O)cc1",              # ibuprofen
    "COc1ccc2cc(ccc2c1)C(C)C(=O)O",            # naproxen
    "Cn1c(=O)c2c(ncn2C)n(C)c1=O",              # caffeine
    "CN1CCC[C@H]1c1cccnc1",                    # nicotine
    "C(C(C(C(C(CO)O)O)O)O)O",                  # a sugar alcohol
    "CCCCCCCCCCCCCCCC(=O)O",                   # palmitic acid
]


def test_queries_like_the_training_set_are_in_domain(sm):
    train = sm.represent_many([{"smiles": s} for s in ACETANILIDES])
    query = sm.represent_many([{"smiles": "CC(=O)Nc1ccc(F)cc1"}])
    rep = applicability.audit_applicability(sm, query, {"model": train})
    assert rep.per_target[0].n_train == len(ACETANILIDES)
    assert rep.joint_in_domain == 1
    assert rep.verdict == "PASS"


def test_queries_unlike_the_training_set_abstain(sm):
    train = sm.represent_many([{"smiles": s} for s in ACETANILIDES])
    query = sm.represent_many([{"smiles": s} for s in VERY_DIFFERENT])
    rep = applicability.audit_applicability(sm, query, {"model": train})
    assert rep.joint_in_domain == 0
    assert rep.verdict == "FAIL"
    assert rep.joint_abstention_rate == 1.0
    assert any("ZERO of" in m for m in rep.messages)


def test_a_sparse_training_set_sets_a_low_bar_and_that_is_the_point(sm):
    """The floor is a property of the training data, not a universal constant.

    A diverse training set is sparse in fingerprint space, so its own
    leave-one-out similarities are low and the floor it sets is low. That is
    correct behaviour and worth pinning down: a model fitted on scattered data
    genuinely has a wider -- and weaker -- domain than one fitted on a tight
    series. It is NOT a licence to trust the predictions more; it is why the
    per-target floor is reported next to every abstention rate.
    """
    tight = sm.represent_many([{"smiles": s} for s in ACETANILIDES])
    diverse = sm.represent_many([{"smiles": s} for s in DIVERSE_DRUGS])
    tight_fps, _ = sm.fingerprints(tight)
    diverse_fps, _ = sm.fingerprints(diverse)
    assert sm.domain_floor(diverse_fps) < sm.domain_floor(tight_fps)

    query = sm.represent_many([{"smiles": "CCCCCCCCCCCCCCCCCC(=O)O"}])
    assert applicability.audit_applicability(
        sm, query, {"tight": tight}).joint_in_domain == 0
    # Against the diverse set the same query clears the lower bar.
    loose = applicability.audit_applicability(sm, query, {"diverse": diverse})
    assert loose.per_target[0].floor < 0.2


def test_the_floor_is_self_calibrated_from_the_training_set(sm):
    train = sm.represent_many([{"smiles": s} for s in ACETANILIDES])
    fps, _ = sm.fingerprints(train)
    floor = sm.domain_floor(fps)
    self_nn = applicability.self_nearest_neighbour(fps)
    assert 0.0 <= floor <= 1.0
    assert abs(floor - float(np.percentile(self_nn, 5))) < 1e-9
    assert (self_nn < 1.0).all(), "self-similarity must be excluded, not kept"


def test_a_joint_domain_needs_every_model(sm):
    """Inside one model's domain and outside another's means abstain."""
    train_a = sm.represent_many([{"smiles": s} for s in ACETANILIDES])
    train_b = sm.represent_many(
        [{"smiles": s} for s in
         ["CCCCCCCCCCCCCCCC(=O)O", "CCCCCCCCCCCCCCCCCC(=O)O",
          "CCCCCCCCCCCCCC(=O)O", "CCCCCCCCCCCC(=O)O", "CCCCCCCCCCCCCCCCCCCC(=O)O"]])
    query = sm.represent_many([{"smiles": "CC(=O)Nc1ccc(F)cc1"}])
    rep = applicability.audit_applicability(sm, query,
                                            {"OXTR": train_a, "V1aR": train_b})
    assert rep.joint_in_domain == 0, (
        "a selectivity margin built from both models would be half extrapolation")


def test_margin_sigma_is_the_quadrature_sum():
    assert applicability.margin_sigma([0.3, 0.4]) == pytest.approx(0.5)
    assert applicability.margin_sigma([0.5]) == pytest.approx(0.5)


def test_threshold_confidence_increases_with_the_threshold():
    rows = applicability.threshold_confidence([1.0, 1.5, 2.0], sigma=0.5)
    confs = [r["one_sided_confidence"] for r in rows]
    assert confs == sorted(confs)
    assert all(0.5 <= c <= 1.0 for c in confs)
