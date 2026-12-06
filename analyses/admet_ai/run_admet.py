"""Compute ADMET-AI predictions locally from the repository's released inputs."""
import argparse
import csv
import io
import json
from pathlib import Path

from recompute_measures import compute

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parents[1]
DATA=REPO/"data/admet_ai"


def reference_input():
    doc=json.loads((REPO/"oxtr_design_bench/data/controls_oxtr.json").read_text())
    rows=sorted([{"candidate_id":"control:"+c["name"],"smiles":c["smiles"]} for c in doc["controls"]],key=lambda r:r["candidate_id"])
    if len(rows)!=16 or len({r["candidate_id"] for r in rows})!=16:raise ValueError("Expected exactly 16 unique current reference controls")
    stream=io.StringIO(newline="")
    writer=csv.DictWriter(stream,fieldnames=["candidate_id","smiles"],lineterminator="\n")
    writer.writeheader();writer.writerows(rows)
    path=DATA/"inputs/reference16.csv";path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(stream.getvalue())
    return path


def run(cohort="both"):
    DATA.mkdir(parents=True,exist_ok=True)
    if cohort in ("both","candidates"):
        compute(REPO/"data/shortlist/candidates.csv",DATA/"candidate_measures.json")
    if cohort in ("both","references"):
        compute(reference_input(),DATA/"reference_measures.json")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cohort",choices=["both","candidates","references"],default="both")
    run(p.parse_args().cohort)
