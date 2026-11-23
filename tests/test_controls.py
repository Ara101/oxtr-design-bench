"""The control set: verify the structures, and verify the conflict labels.

Two kinds of test here.

1. STRUCTURE VERIFICATION. Every control's SMILES must still reproduce the
   InChIKey and formula recorded beside it. These were taken from PubChem by CID;
   if a SMILES is ever edited by hand, this catches it. The InChIKey check runs
   offline against the recorded value; a marked network test re-checks against
   PubChem itself.

2. CONFLICT LABELS. The structure_conflict field is the thing the PASS/FAIL gate
   depends on, so it is RE-MEASURED here rather than trusted. The rule is stated
   in the data file and applied again in the test: a control is a scaffold analog
   of a co-crystal ligand if it shares that ligand's Murcko scaffold or sits at
   Morgan(r=3) Tanimoto >= 0.50 to it.
"""
from __future__ import annotations

import json
import os
import urllib.request

import pytest

from oxtr_design_bench.audit.controls import CONFLICT_ORDER, load_controls

rdkit = pytest.importorskip("rdkit")
from rdkit import Chem, DataStructs, RDLogger  # noqa: E402
from rdkit.Chem import Descriptors, rdFingerprintGenerator, rdMolDescriptors  # noqa: E402
from rdkit.Chem.inchi import MolToInchiKey  # noqa: E402
from rdkit.Chem.Scaffolds import MurckoScaffold  # noqa: E402

RDLogger.DisableLog("rdApp.*")

TC_ANALOG = 0.50
COCRYSTAL = {"oxytocin": "cocrystal_active", "retosiban": "cocrystal_inactive"}


@pytest.fixture(scope="module")
def doc():
    return load_controls()


@pytest.fixture(scope="module")
def mols(doc):
    out = {}
    for c in doc["controls"]:
        mol = Chem.MolFromSmiles(c["smiles"])
        assert mol is not None, f"{c['name']}: SMILES will not parse"
        out[c["name"]] = mol
    return out


# -- structure verification -------------------------------------------------
def test_every_control_reproduces_its_inchikey(doc, mols):
    for c in doc["controls"]:
        got = MolToInchiKey(mols[c["name"]])
        assert got == c["inchikey"], (
            f"{c['name']}: SMILES gives InChIKey {got}, file records "
            f"{c['inchikey']}. The structure has been edited.")


def test_every_control_reproduces_its_formula_and_mass(doc, mols):
    for c in doc["controls"]:
        mol = mols[c["name"]]
        assert rdMolDescriptors.CalcMolFormula(mol) == c["formula"], c["name"]
        assert abs(Descriptors.MolWt(mol) - c["mw"]) < 0.5, c["name"]


def test_identifiers_are_present_and_distinct(doc):
    names = [c["name"] for c in doc["controls"]]
    assert len(names) == len(set(names))
    for c in doc["controls"]:
        assert c["pubchem_cid"], f"{c['name']} has no PubChem CID to re-verify from"
        assert c["citation"], f"{c['name']} has no citation"
        assert c["modality"] in ("small_molecule", "peptide")
        assert c["direction"] in ("agonist", "antagonist")


# -- the conflict labels, re-measured --------------------------------------
def test_structure_conflict_labels_are_measured_correctly(doc, mols):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
    fps = {n: gen.GetFingerprint(m) for n, m in mols.items()}
    scaf = {n: Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
            for n, m in mols.items()}

    for c in doc["controls"]:
        name = c["name"]
        if name in COCRYSTAL:
            assert c["structure_conflict"] == COCRYSTAL[name]
            continue
        analog = [ref for ref in COCRYSTAL
                  if DataStructs.TanimotoSimilarity(fps[name], fps[ref]) >= TC_ANALOG
                  or (scaf[ref] and scaf[name] == scaf[ref])]
        expected = "scaffold_analog_of_cocrystal" if analog else "none"
        assert c["structure_conflict"] == expected, (
            f"{name} is labelled {c['structure_conflict']!r} but measures as "
            f"{expected!r} (Tanimoto to co-crystal ligands: "
            f"{c['tanimoto_to_cocrystal']})")


def test_the_two_cocrystal_ligands_are_labelled_as_such(doc):
    by_name = {c["name"]: c for c in doc["controls"]}
    assert by_name["retosiban"]["structure_conflict"] == "cocrystal_inactive", (
        "6TPK is OXTR bound to retosiban; docking it back in is self-docking")
    assert by_name["oxytocin"]["structure_conflict"] == "cocrystal_active", (
        "7QVM is OXTR with oxytocin; same caveat on the active side")


def test_epelsiban_is_semi_circular(doc):
    """It shares retosiban's diketopiperazine chemistry."""
    by_name = {c["name"]: c for c in doc["controls"]}
    e = by_name["epelsiban"]
    assert e["structure_conflict"] == "scaffold_analog_of_cocrystal"
    assert e["tanimoto_to_cocrystal"]["retosiban"] >= TC_ANALOG


def test_clinical_peptides_are_not_treated_as_independent(doc):
    """Every clinical OXTR peptide is an oxytocin backbone analog.

    Atosiban is 1-deamino-2-D-Tyr(OEt)-4-Thr-8-Orn-oxytocin and measures at
    Tanimoto ~0.54 to the 7QVM co-crystal ligand, so it cannot test whether the
    active-state setup generalizes, however useful a pharmacological control it
    is. Asserting this keeps the peptide side from quietly acquiring an
    "independent" control it does not have.
    """
    by_name = {c["name"]: c for c in doc["controls"]}
    for name in ("atosiban", "carbetocin", "vasopressin"):
        assert by_name[name]["structure_conflict"] == "scaffold_analog_of_cocrystal", (
            f"{name} is an oxytocin backbone analog and must be labelled as one")


def test_every_conflict_value_is_known(doc):
    for c in doc["controls"]:
        assert c["structure_conflict"] in CONFLICT_ORDER
        assert c["structure_conflict_basis"], f"{c['name']} gives no basis"


def test_receptor_structures_are_described_precisely(doc):
    rs = doc["receptor_structures"]
    assert rs["inactive"]["pdb"] == "6TPK"
    assert "retosiban" in rs["inactive"]["description"]
    assert rs["active"]["pdb"] == "7QVM"
    # 7QVM is a mini-Go11/Gq chimera, not a plain Gq, and it carries the G
    # protein -- which is why a shared box can land on the G protein.
    assert "mGoqi" in rs["active"]["description"] or "chimera" in rs["active"]["description"]
    assert "Galpha" in rs["active"]["contents"]


def test_independent_controls_exist_for_small_molecules(doc):
    independent = [c for c in doc["controls"]
                   if c["modality"] == "small_molecule"
                   and c["structure_conflict"] == "none"]
    assert len(independent) >= 3, (
        "the small-molecule PASS/FAIL gate rests only on independent controls; "
        "fewer than three makes any verdict an anecdote")


def test_nonpeptide_agonists_record_their_off_target_activity(doc):
    """Two of the three known nonpeptide agonists also hit vasopressin receptors."""
    by_name = {c["name"]: c for c in doc["controls"]}
    for name in ("WAY-267464", "TC OT 39", "LIT-001"):
        assert by_name[name]["counter_target_activity"], (
            f"{name} must record its counter-target activity: these compounds are "
            f"the only independent agonist controls available and several are not "
            f"clean")


def test_control_mass_ranges_do_not_overlap_across_modalities(doc):
    """The size gap this bench exists to flag, asserted as a fact of the data.

    Peptide controls are ~830-1,084 Da and small-molecule controls ~338-601 Da.
    Docking score is dominated by size, so a peptide control cannot speak for a
    small-molecule setup -- which is why controls are drawn per modality.
    """
    pep = [c["mw"] for c in doc["controls"] if c["modality"] == "peptide"]
    sm = [c["mw"] for c in doc["controls"] if c["modality"] == "small_molecule"]
    assert min(pep) > max(sm), (
        "the two control sets overlap in mass; the modality-matching rationale "
        "should be re-examined")


# -- network ----------------------------------------------------------------
@pytest.mark.network
@pytest.mark.skipif(not os.environ.get("OXTR_BENCH_NETWORK_TESTS"),
                    reason="set OXTR_BENCH_NETWORK_TESTS=1 to re-verify vs PubChem")
def test_inchikeys_match_pubchem(doc):
    """Re-verify every control against PubChem by CID."""
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid"
    for c in doc["controls"]:
        url = f"{base}/{c['pubchem_cid']}/property/InChIKey/JSON"
        req = urllib.request.Request(
            url, headers={"User-Agent": "oxtr-design-bench/0.1"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            got = json.loads(resp.read())["PropertyTable"]["Properties"][0]["InChIKey"]
        assert got == c["inchikey"], (
            f"{c['name']} (CID {c['pubchem_cid']}): PubChem says {got}, file says "
            f"{c['inchikey']}")
