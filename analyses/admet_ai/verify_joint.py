"""Verify the experimental feature matrix, ranking outputs and model hashes."""
import argparse
import importlib.util
import json
from pathlib import Path

from provenance import REPO,digest,inside,verify_manifest


def verify(root=REPO,out=None,models=False):
    root=Path(root).resolve();out=root/"results/admet_ai/joint66" if out is None else Path(out)
    data=root/"data/admet_ai"
    checked=verify_manifest(data/"feature_manifest.json",root)
    checked+=verify_manifest(out/"run_manifest.json",root)
    candidate=json.loads((data/"candidate_measures.json").read_text())
    reference=json.loads((data/"reference_measures.json").read_text())
    if candidate["model_sha256"]!=reference["model_sha256"]:raise ValueError("Candidate/control models differ")
    for cache in (candidate,reference):
        if digest(root/"analyses/admet_ai/recompute_measures.py")!=cache["compute_code_sha256"]:raise ValueError("Measurement adapter changed")
    if models:
        spec=importlib.util.find_spec("admet_ai")
        if spec is None or spec.origin is None:raise ValueError("Original admet-ai installation required for --models")
        package=Path(spec.origin).parent
        for name,expected in candidate["model_sha256"].items():
            if digest(inside(package,name))!=expected:raise ValueError("Installed model mismatch: "+name)
            checked+=1
        for cache in (candidate,reference):
            if digest(package/"resources/data/admet.csv")!=cache["model_metadata_sha256"]:raise ValueError("Installed metadata mismatch")
    return {"status":"verified","checks_passed":checked,"models_checked":models,"joint_rows":66,
            "scope":"Consistency with unsigned recorded hashes; no biological validation."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path);p.add_argument("--models",action="store_true");args=p.parse_args()
    try:print(json.dumps(verify(out=args.out,models=args.models),indent=2))
    except (ValueError,OSError,KeyError) as error:p.exit(1,str(error)+"\n")
