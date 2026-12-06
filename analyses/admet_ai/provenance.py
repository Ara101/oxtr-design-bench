"""Portable, unsigned hashes for the optional ADMET-AI workflow."""
import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path

REPO=Path(__file__).resolve().parents[2]


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inside(root,name):
    root=Path(root).resolve();path=(root/name).resolve()
    if root not in path.parents:raise ValueError("Manifest path escapes its root")
    return path


def write_manifest(path,inputs,sources,outputs,kind):
    path=Path(path).resolve()
    manifest={"schema":"oxtr-admet-manifest-v1","kind":kind,
      "input_sha256":{str(Path(p).resolve().relative_to(REPO)):digest(p) for p in inputs},
      "source_code_sha256":{str(Path(p).resolve().relative_to(REPO)):digest(p) for p in sources},
      "output_sha256":{str(Path(p).resolve().relative_to(path.parent)):digest(p) for p in outputs},
      "python":platform.python_version(),"versions":{n:version(n) for n in ("numpy","scipy","rdkit")},
      "candidate_uploads":False,"applicability_domain_established":False,
      "interpretation":"Unsigned reproducibility record; does not validate experimental safety or OXTR activity."}
    path.write_text(json.dumps(manifest,indent=2)+'\n')
    return manifest


def verify_manifest(path,repo=REPO):
    path=Path(path).resolve();repo=Path(repo).resolve()
    manifest=json.loads(path.read_text());checked=0
    for key,folder in (("input_sha256",repo),("source_code_sha256",repo),("output_sha256",path.parent)):
        for name,expected in manifest[key].items():
            target=inside(folder,name)
            if not target.is_file() or digest(target)!=expected:raise ValueError("SHA-256 mismatch: "+name)
            checked+=1
    return checked
