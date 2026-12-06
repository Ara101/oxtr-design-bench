"""Reference identity, endpoint QC and ESOL helpers; no ranking or I/O."""
import math
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.inchi import MolToInchiKey
from rdkit.Chem.Scaffolds import MurckoScaffold

def esol(smiles):
    """Delaney's published equation with the pinned RDKit descriptors."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumHeavyAtoms():
        raise ValueError("Invalid ESOL structure")
    ap = sum(a.GetIsAromatic() for a in mol.GetAtoms()) / mol.GetNumHeavyAtoms()
    return (.16 - .63 * Crippen.MolLogP(mol) - .0062 * Descriptors.MolWt(mol)
            + .066 * rdMolDescriptors.CalcNumRotatableBonds(mol) - .74 * ap)

def validate_references(doc, candidates):
    controls = doc["controls"]
    names = [c["name"] for c in controls]
    if len(names) != len(set(names)):
        raise ValueError("Duplicate control names")
    if not {"oxytocin", "carbetocin", "atosiban"} <= set(names):
        raise ValueError("Required named reference missing")
    canonical_candidates = {r["canonical_smiles"] for r in candidates}
    seen, checked = set(), []
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
    mols = {c["name"]: Chem.MolFromSmiles(c["smiles"]) for c in controls}
    if any(m is None for m in mols.values()):
        raise ValueError("Invalid reference SMILES")
    fp = {n: generator.GetFingerprint(m) for n, m in mols.items()}
    scaffolds = {n: Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)) for n, m in mols.items()}
    for c in controls:
        name, mol = c["name"], mols[c["name"]]
        canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
        if canonical in seen or canonical in canonical_candidates:
            raise ValueError("Control duplicate or overlap with designed candidate")
        seen.add(canonical)
        if MolToInchiKey(mol) != c["inchikey"] or rdMolDescriptors.CalcMolFormula(mol) != c["formula"]:
            raise ValueError("Reference identity differs from repository record: " + name)
        if abs(Descriptors.MolWt(mol) - c["mw"]) >= .5:
            raise ValueError("Reference molecular mass mismatch: " + name)
        if c["modality"] not in ("peptide", "small_molecule"):
            raise ValueError("Unknown reference modality")
        if name == "oxytocin":
            conflict = "cocrystal_active"
        elif name == "retosiban":
            conflict = "cocrystal_inactive"
        else:
            analog = any(DataStructs.TanimotoSimilarity(fp[name], fp[ref]) >= .5
                         or (scaffolds[ref] and scaffolds[name] == scaffolds[ref])
                         for ref in ("oxytocin", "retosiban"))
            conflict = "scaffold_analog_of_cocrystal" if analog else "none"
        if conflict != c["structure_conflict"]:
            raise ValueError("Reference structure-conflict label mismatch: " + name)
        checked.append({"name": name, "inchikey": c["inchikey"], "formula": c["formula"],
                        "canonical_smiles": canonical, "structure_conflict": conflict,
                        "identity_check": "matches repository identifiers", "candidate_overlap": False})
    return checked

def endpoint_valid(data, spec):
    try:
        members, mean = np.array(data["members"], dtype=float), float(data["mean"])
    except (KeyError, TypeError, ValueError):
        return False
    if members.shape != (5,) or not np.isfinite(members).all() or not math.isfinite(mean):
        return False
    if abs(float(members.mean()) - mean) > 1e-10:
        raise ValueError("Cached reference mean differs from its five members")
    if spec["task_type"] == "classification":
        return bool((members >= 0).all() and (members <= 1).all())
    if spec["id"] in ("Half_Life_Obach", "VDss_Lombardo", "Clearance_Hepatocyte_AZ", "Clearance_Microsome_AZ"):
        return bool(mean >= 0 and (members >= 0).all())
    if spec["id"] == "PPBR_AZ":
        return bool(0 <= mean <= 100 and (members >= 0).all() and (members <= 100).all())
    return True

def make_control_row(c, cached, dictionary, endpoint_metadata, docking):
    cid = "control:" + c["name"]
    if cached["candidate_id"] != cid:
        raise ValueError("Reference cache ID mismatch")
    if Chem.MolToSmiles(Chem.MolFromSmiles(cached["smiles"]), isomericSmiles=True) != Chem.MolToSmiles(Chem.MolFromSmiles(c["smiles"]), isomericSmiles=True):
        raise ValueError("Reference cache structure mismatch")
    values = dict.fromkeys(dictionary)
    valid = dict.fromkeys(dictionary, False)
    provenance = {}
    for key, value in cached["structure"].items():
        name = "structure." + key
        values[name], valid[name] = value, value is not None
        provenance[name] = "Locally computed RDKit/SA cache"
    for endpoint, data in cached["admet"].items():
        name = "admet." + endpoint
        values[name], valid[name] = data["mean"], endpoint_valid(data, endpoint_metadata[endpoint])
        provenance[name] = "Local ADMET-AI 1.4.0; same model hashes as candidates"
        for suffix in ("sd_disagreement", "min_member", "max_member"):
            values[name+"."+suffix], valid[name+"."+suffix] = data[suffix], math.isfinite(data[suffix])
    # Keep the baseline feature key for a shared criterion, with explicit
    # row-level provenance. The candidate values themselves are never replaced.
    values["repo.logs"], valid["repo.logs"] = round(esol(c["smiles"]), 3), True
    provenance["repo.logs"] = "Fresh Delaney ESOL, rounded to the inherited candidate precision; not a source control measurement"
    if docking:
        for key in ("paired_n", "delta_mean", "delta_sd", "delta_ci95_low", "delta_ci95_high", "active_sign_count"):
            name = "derived." + key
            values[name], valid[name] = docking.get(key), docking.get(key) is not None
            provenance[name] = "Inherited controls.csv paired by conformer ID; provenance unverified"
    flags = ["reference_only: not a new synthesis candidate", "ADMET applicability unknown",
             "No measured endpoint-matched ADMET safety labels supplied",
             "Pharmacology role is source metadata, not a ranking feature"]
    if c["modality"] == "peptide":
        flags.append("Peptide: small-molecule ADMET/ESOL/SA transferability unestablished; joint placement can reflect modality differences")
    if c["structure_conflict"] != "none":
        flags.append("Co-crystal ligand or related scaffold: not an independent docking validation")
    if cached["structure"].get("unassigned_stereocenters"):
        flags.append("unspecified potential stereochemistry: identity review")
    return {"candidate_id": cid, "row_type": "control", "smiles": c["smiles"],
            "canonical_smiles": cached["structure"]["canonical_smiles"], "values": values, "valid": valid,
            "admet_members": {e: x["members"] for e, x in cached["admet"].items()},
            "reference_metadata": c, "feature_provenance": provenance, "flags": flags,
            "structural_complete": False, "experimental_safety": "not assessed by this run",
            "rat_readiness": "not assessed for reference controls"}
