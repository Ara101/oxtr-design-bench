"""Small optional entry point for cached joint prioritization."""
from pathlib import Path
from joint_runner import run,RESULTS
from build_joint_report import build


def prioritize_joint(output_dir=RESULTS):
    output_dir=Path(output_dir)
    result=run(out=output_dir)
    build(output_dir)
    return result["all_molecules_sorted"]
