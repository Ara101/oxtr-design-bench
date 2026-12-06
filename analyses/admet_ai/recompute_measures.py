"""Compute new structure-derived measures and published ADMET-AI v1 predictions.

Candidate input is only candidate_id + smiles from the repository. No assays,
historical scores, DrugBank percentiles, web services, or manuscript numbers.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path

import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, QED, rdMolDescriptors


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def structures(path):
    with Path(path).open(newline="") as stream:
        rows = [{k: r[k] for k in ("candidate_id", "smiles")}
                for r in csv.DictReader(stream)]
    if not rows or len({r["candidate_id"] for r in rows}) != len(rows):
        raise ValueError("Candidate IDs must be unique and input nonempty")
    canonical = []
    for row in rows:
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None or mol.GetNumHeavyAtoms() == 0:
            raise ValueError(f"Invalid structure: {row['candidate_id']}")
        canonical.append(Chem.MolToSmiles(mol, isomericSmiles=True))
    if len(set(canonical)) != len(rows):
        raise ValueError("Duplicate canonical structures require explicit handling")
    return sorted(rows, key=lambda r: r["candidate_id"])


def deterministic(smiles):
    # Ertl/Schuffenhauer's released fragment scorer, distributed with RDKit.
    import importlib.util
    path = Path(RDConfig.RDContribDir) / "SA_Score" / "sascorer.py"
    spec = importlib.util.spec_from_file_location("sascorer", path)
    scorer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(scorer)
    mol = Chem.MolFromSmiles(smiles)
    logp, tpsa = float(Crippen.MolLogP(mol)), float(rdMolDescriptors.CalcTPSA(mol))
    alerts = {}
    for name in ("PAINS", "BRENK"):
        params = FilterCatalog.FilterCatalogParams()
        params.AddCatalog(getattr(params.FilterCatalogs, name))
        catalog = FilterCatalog.FilterCatalog(params)
        alerts[name.lower()] = [entry.GetDescription() for entry in catalog.GetMatches(mol)]
    return {
        "canonical_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
        "mw": float(Descriptors.MolWt(mol)), "clogp_rdkit": logp, "tpsa": tpsa,
        "hbd": rdMolDescriptors.CalcNumHBD(mol), "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "qed_context_only": float(QED.qed(mol)),
        "fraction_csp3_context_only": float(rdMolDescriptors.CalcFractionCSP3(mol)),
        "sascore": float(scorer.calculateScore(mol)),
        "lipophilic_low_polarity_3_75_flag": bool(logp > 3 and tpsa < 75),
        "unassigned_stereocenters": sum(label == "?" for _, label in
            Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)),
        "unassigned_stereocenters_legacy_algorithm": sum(label == "?" for _, label in
            Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=True)),
        "pains_alerts": alerts["pains"], "brenk_alerts": alerts["brenk"],
    }


def compute(input_path, output_path):
    import torch
    import admet_ai
    from admet_ai import ADMETModel
    from admet_ai.constants import DEFAULT_MODELS_DIR
    from chemfunc.molecular_fingerprints import compute_rdkit_fingerprint
    from chemprop.data import MoleculeDataLoader, MoleculeDatapoint, MoleculeDataset
    from chemprop.train import predict

    if version("admet-ai") != "1.4.0":
        raise ValueError("This adapter requires paper-associated ADMET-AI 1.4.0")
    input_path, output_path = Path(input_path).resolve(), Path(output_path).resolve()
    if input_path.parent == output_path.parent or input_path.parent in output_path.parents:
        raise ValueError("Write new results outside the source data directory")
    rows = structures(input_path)
    smiles = [r["smiles"] for r in rows]
    torch.set_num_threads(2)
    model = ADMETModel(drugbank_path=None, num_workers=0)
    # Mirror the official predict() path, retaining member outputs before averaging.
    fingerprints = [compute_rdkit_fingerprint(Chem.MolFromSmiles(s)) for s in smiles]
    data = MoleculeDataLoader(MoleculeDataset([
        MoleculeDatapoint(smiles=[s], features=f)
        for s, f in zip(smiles, fingerprints)]), num_workers=0, shuffle=False)
    task_members = {}
    with torch.inference_mode():
        for tasks, models, scalers in zip(model.task_lists, model.model_lists, model.scaler_lists):
            all_preds = []
            for member, scaler in zip(models, scalers):
                values = np.asarray(predict(model=member, data_loader=data), dtype=float)
                if scaler is not None:
                    values = scaler.inverse_transform(values).astype(float)
                if not np.isfinite(values).all():
                    raise ValueError("Non-finite model predictions")
                all_preds.append(values)
            values = np.stack(all_preds)
            for j, task in enumerate(tasks):
                task_members[task] = values[:, :, j]
    # Independent integration check: adapter mean must match the public API.
    reference = model.predict(smiles=smiles)
    discrepancy = max(float(np.max(np.abs(reference[t].to_numpy() - v.mean(axis=0))))
                      for t, v in task_members.items())
    if discrepancy > 1e-6 or len(reference) != len(rows):
        raise ValueError(f"Public API equivalence failed: {discrepancy}")
    for i, row in enumerate(rows):
        row["structure"] = deterministic(row["smiles"])
        row["admet"] = {t: {"mean": float(v[:, i].mean()),
                            "sd_disagreement": float(v[:, i].std(ddof=1)),
                            "min_member": float(v[:, i].min()),
                            "max_member": float(v[:, i].max()),
                            "members": v[:, i].tolist()}
                        for t, v in sorted(task_members.items())}
        row["experimental_safety"] = "unknown"
        row["model_applicability_domain"] = "not established for these candidates"
        row["rat_readiness"] = "not established"
    package_root = Path(admet_ai.__file__).parent
    hashes = {str(p.relative_to(package_root)): digest(p)
              for p in sorted(DEFAULT_MODELS_DIR.rglob("*.pt"))}
    metadata = package_root / "resources/data/admet.csv"
    doc = {
        "schema": "oxtr-admet-ai-measures-v1", "candidate_count": len(rows),
        "candidate_input_fields": ["candidate_id", "smiles"],
        "input_file_sha256": digest(input_path),
        "candidate_structures_sha256": hashlib.sha256(json.dumps(
            [{k: r[k] for k in ("candidate_id", "smiles")} for r in rows],
            sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
        "compute_code_sha256": digest(__file__), "python": platform.python_version(),
        "versions": {p: version(p) for p in ("admet-ai", "chemprop", "chemfunc", "descriptastorus",
                    "torch", "rdkit", "numpy", "pandas", "scipy", "scikit-learn")},
        "model_sha256": hashes, "model_metadata_sha256": digest(metadata),
        "training_structures_loaded": False, "drugbank_reference_used": False,
        "candidate_uploads": False, "public_api_max_absolute_difference": discrepancy,
        "uncertainty_note": "Five model members: spread measures model disagreement, not calibrated prediction intervals or safety probabilities.",
        "candidates": rows,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"candidates": len(rows), "ADMET_endpoints": len(task_members),
                      "API_max_difference": discrepancy, "output": str(output_path)}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    compute(args.input, args.out)
