"""Build the 66-row matrix from native repository tables and local predictions."""
import argparse
import csv
import json
from pathlib import Path
from rdkit import Chem
from assemble import assemble,paired_docking,sha256,finite
from reference_helpers import esol,validate_references,make_control_row
from provenance import write_manifest,verify_manifest
ROOT=Path(__file__).resolve().parent
REPO=ROOT.parents[1]
DATA=REPO/'data/admet_ai'

def source_rows(path):
    return list(csv.DictReader(line for line in Path(path).read_text().splitlines() if not line.startswith('#')))

def build_matrix(policy=None):
    policy = json.loads((ROOT/"policy.json").read_text()) if policy is None else policy
    repo = REPO
    # The source candidate table is exactly 50; controls are joined afterwards.
    source_policy = {**policy, "candidate_count": policy["designed_candidate_count"]}
    matrix = assemble(repo, DATA/"candidate_measures.json", DATA/"endpoint_metadata.json", source_policy)
    doc = json.loads((repo/"oxtr_design_bench/data/controls_oxtr.json").read_text())
    source_controls = source_rows(repo/"data/control/controls_reference.csv")
    by_name = {c["name"]: c for c in doc["controls"]}
    csv_by_name = {r["candidate_id"]:r for r in source_controls}
    if len(csv_by_name) != len(source_controls) or set(csv_by_name) != set(by_name):
        raise ValueError("Reference CSV/JSON control membership mismatch")
    for name, c in by_name.items():
        r = csv_by_name[name]
        if r["inchikey"] != c["inchikey"] or r["pubchem_cid"] != str(c["pubchem_cid"]):
            raise ValueError("Reference CSV/JSON identity mismatch")
        if Chem.MolToSmiles(Chem.MolFromSmiles(r["smiles"]),isomericSmiles=True) != Chem.MolToSmiles(Chem.MolFromSmiles(c["smiles"]),isomericSmiles=True):
            raise ValueError("Reference CSV/JSON structure mismatch")
    validate_references(doc, matrix["rows"])
    names = policy["reference_names"]
    if len(names) != len(set(names)) or len(names) != policy["reference_count"] or not set(names) <= set(by_name):
        raise ValueError("Invalid explicit reference selection")
    cache = json.loads((DATA/"reference_measures.json").read_text())
    if cache["compute_code_sha256"] != sha256(ROOT/"recompute_measures.py"):
        raise ValueError("Control prediction adapter hash mismatch")
    if cache["input_file_sha256"] != sha256(DATA/"inputs/reference16.csv"):
        raise ValueError("Control prediction input hash mismatch")
    if cache["public_api_max_absolute_difference"] > 1e-6:
        raise ValueError("Control member means do not match official prediction API")
    if cache["model_sha256"] != matrix["cached_model_provenance"]["model_sha256"] or cache["versions"] != matrix["cached_model_provenance"]["versions"]:
        raise ValueError("Candidate/control models or environments differ")
    cached = {r["candidate_id"]:r for r in cache["candidates"]}
    if len(cached) != len(cache["candidates"]) or set(cached) != {"control:"+n for n in by_name}:
        raise ValueError("Control prediction membership mismatch")
    endpoints = {k.split(".")[1] for k in matrix["feature_dictionary"] if k.startswith("admet.") and k.count(".") == 1}
    if any(set(r["admet"]) != endpoints for r in cached.values()):
        raise ValueError("Candidate/control endpoint coverage differs")
    metadata = {r["id"]:r for r in json.loads((DATA/"endpoint_metadata.json").read_text())["endpoint_metadata"]}
    docking = paired_docking(source_rows(repo/"data/shortlist/controls.csv"), set(by_name))
    esol_error = max(abs(esol(r["smiles"])-r["values"]["repo.logs"]) for r in matrix["rows"])
    if esol_error > policy["esol_candidate_match_tolerance"]:
        raise ValueError("Fresh ESOL does not reproduce inherited candidates at export precision")
    for row in matrix["rows"]:
        row.update({"row_type":"designed_candidate", "display_name":row["candidate_id"], "modality":"small_molecule", "reference_metadata":None})
    selected = []
    for name in names:
        c = by_name[name]
        row = make_control_row(c,cached["control:"+name],matrix["feature_dictionary"],metadata,docking.get(name))
        row.update({"display_name":name,"modality":c["modality"]})
        for key, raw in csv_by_name[name].items():
            f = "repo."+key
            if f in row["values"] and raw and key != "logs":
                value = finite(raw)
                if value is not None:
                    row["values"][f],row["valid"][f] = value,True
                    row["feature_provenance"][f] = "Latest repository controls_reference.csv (inherited descriptor)"
        selected.append(row)
    matrix["rows"] += selected
    for row in selected:
        matrix["qc_findings"] += [{"candidate_id":row["candidate_id"],"feature":f,"value":v,
                                   "issue":"invalid control endpoint for declared units; raw value retained"}
                                  for f,v in row["values"].items() if f.startswith("admet.") and f.count(".")==1 and v is not None and not row["valid"].get(f)]
    if len(matrix["rows"]) != policy["candidate_count"]:
        raise ValueError("Joint cohort size mismatch")
    if len({r["candidate_id"] for r in matrix["rows"]}) != len(matrix["rows"]):
        raise ValueError("Joint ID collision")
    matrix.update({"schema":"oxtr-admet-feature-matrix-v1","designed_candidate_count":50,"reference_count":len(selected),
                   "reference_controls":{"role":"Additional rows in the same joint cohort; same criteria and screen, no forced rank or safety override",
                                         "selected_names":names,"excluded_current_names":sorted(set(by_name)-set(names)),
                                         "current_available_count":len(by_name),"docking_records_supplied_for":sorted(docking)},
                   "reference_identity_checks":validate_references({"controls":[by_name[n] for n in names]}, matrix["rows"][:50]) if {"oxytocin","retosiban"} <= set(names) else [],
                   "control_prediction_provenance":{k:cache[k] for k in ("versions","model_sha256","compute_code_sha256","public_api_max_absolute_difference","input_file_sha256")},
                   "esol_crosscheck":{"max_absolute_difference_vs_inherited_50":esol_error,"candidate_values_changed":False,
                                       "control_source":"New structure-derived Delaney estimate; repository control logs was blank"}})
    matrix["feature_dictionary"]["repo.logs"]["control_row_source"] = "Fresh Delaney 2004 equation, rounded to 3 decimals; same equation reproduces original 50 to export precision"
    matrix["notes"] = ["One joint cohort: candidates and selected controls are normalized and ranked together.",
                       "All 41 ADMET endpoints use the same pinned model bytes. Most endpoints remain context.",
                       "Missing reference historical/genotype features are null with valid=false; never favorable zeros.",
                       "Peptide transferability of small-molecule ADMET/ESOL/SA is unestablished; reference labels do not validate safety or agonism ranking."]
    for name, spec in matrix["feature_dictionary"].items():
        if name.startswith("admet.") or name == "repo.logs":
            spec["evidence_tier"] = "C: applicability to this cohort not established"
    return matrix

def run():
    DATA.mkdir(parents=True,exist_ok=True)
    matrix=build_matrix()
    path=DATA/'feature_matrix.json'
    path.write_text(json.dumps(matrix,indent=2,allow_nan=False)+'\n')
    native=[REPO/'data/shortlist'/n for n in ('candidates.csv','predicted.csv','dualstate_replicates.csv','genotype.csv','controls.csv','train_oxtr.csv')]
    inputs=native+[REPO/'data/control/controls_reference.csv',REPO/'oxtr_design_bench/data/controls_oxtr.json',DATA/'candidate_measures.json',DATA/'reference_measures.json',DATA/'endpoint_metadata.json',DATA/'inputs/reference16.csv',ROOT/'policy.json']
    sources=[ROOT/n for n in ('recompute_measures.py','run_admet.py','feature_matrix.py','assemble.py','reference_helpers.py','provenance.py')]
    write_manifest(DATA/'feature_manifest.json',inputs,sources,[path],kind='admet-feature-matrix')
    print(json.dumps({'rows':len(matrix['rows']),'features':len(matrix['feature_dictionary']),'output':str(path)}))
    return matrix

def load_matrix(repo=REPO):
    repo=Path(repo)
    verify_manifest(repo/'data/admet_ai/feature_manifest.json',repo)
    return json.loads((repo/'data/admet_ai/feature_matrix.json').read_text())

if __name__=='__main__':
    run()
