# ALTERNATIVE IMPLEMENTATION -- NOT USED BY THIS REPO'S PIPELINE.
# Category rules (applies_to, hard, soft_floor), the NA evidence tier and a
# SAscore-only profile. It lives in alternatives/category_rules/overlay and is applied
# to a scratch copy of the repo by alternatives/category_rules/run_alt.py.
# Read alternatives/category_rules/README.md first.
"""Rank the named OXTR controls under a profile's category-aware ranking.

Why this exists. The released candidates are all small molecules, so the
category-aware rules (``applies_to`` and soft objectives) change nothing for
them. They change a great deal for the controls, which include peptides: the four
oral drug-likeness terms were derived from oral small-molecule data, and applying
them to oxytocin, carbetocin, atosiban, barusiban or vasopressin scored every one
of them 0. This module runs the same ranking on the controls so the effect of the
rules can be seen, and tested, on real structures.

What it is not. The controls are known ligands, not candidates, so a rank here is
not a prediction about anything. It shows how the ranking treats molecules whose
properties are known, nothing more. Peptides are marked NOT APPLICABLE on the
oral terms and abstain; they are not scored on a threshold borrowed from another
class.

    python -m oxtr_design_bench.triage.control_check --tpp tpps/labor_induction.yaml
"""
from __future__ import annotations

import argparse
import json
from dataclasses import replace
from typing import Any

from ..audit.controls import load_controls
from ..modality import get as get_modality
from ..tpp import TPP, load_tpp
from . import evidence

# Delaney (2004) ESOL equation, with RDKit Crippen cLogP. This is the published
# linear model; it is not necessarily the implementation that produced the
# released candidates' logS column, so controls and candidates should not be
# mixed in one ordering without checking that.
ESOL_INTERCEPT = 0.16
ESOL_CLOGP = -0.63
ESOL_MW = -0.0062
ESOL_RB = 0.066
ESOL_AP = -0.74


def esol(props: dict[str, Any], aromatic_proportion: float) -> float:
    return (ESOL_INTERCEPT + ESOL_CLOGP * props["clogp"] + ESOL_MW * props["mw"]
            + ESOL_RB * props["rotatable_bonds"] + ESOL_AP * aromatic_proportion)


def _aromatic_proportion(smiles: str) -> float:
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    return sum(a.GetIsAromatic() for a in mol.GetAtoms()) / mol.GetNumHeavyAtoms()


def control_evidence(tpp: TPP, controls: dict[str, Any] | None = None
                     ) -> list[evidence.MoleculeEvidence]:
    """Per-control evidence, with the same four properties for every control."""
    controls = controls or load_controls()
    sm = get_modality("small_molecule")
    out: list[evidence.MoleculeEvidence] = []
    for c in controls["controls"]:
        modality = c["modality"]
        # Properties are computed for EVERY control, peptides included. If they
        # were left blank, a peptide would abstain for want of data and the
        # applicability rule would never be exercised. With values present, the
        # only thing that can keep a peptide off the oral terms is ``applies_to``.
        ent = sm.represent({"name": c["name"], "smiles": c["smiles"]})
        p = ent.properties
        values: dict[str, float | None] = {
            "qed": p.get("qed"),
            "synthetic_accessibility": p.get("sascore"),
            "aqueous_solubility": esol(p, _aromatic_proportion(c["smiles"])),
            "oral_absorption_shape": p["tpsa"],
        }
        ev = evidence.MoleculeEvidence(
            identifier=c["name"], values=values, category=modality,
            flags={"direction": c.get("direction"), "modality": modality})
        ev.tiers = evidence.assign_tiers(tpp, c["name"], values, {}, {},
                                         category=modality)
        ev.desirabilities = evidence.desirability_scores(tpp, values, ev.tiers)
        out.append(ev)
    return out


def rank_controls(tpp: TPP, soft_floor: float | None = None,
                  controls: dict[str, Any] | None = None
                  ) -> evidence.EvidenceRankingReport:
    """Run the evidence ranking over the controls, optionally at another floor."""
    if soft_floor is not None:
        ranking = dict(tpp.raw.get("ranking") or {})
        ranking["soft_floor"] = soft_floor
        tpp = replace(tpp, raw={**tpp.raw, "ranking": ranking})
    return evidence.run(tpp, control_evidence(tpp, controls), draws=1, seeds=[1])


def format_table(rep: evidence.EvidenceRankingReport) -> str:
    lines = ["| control | status | desirability | rank | floor applied to | note |",
             "|---|---|---|---|---|---|"]
    for m in rep.molecules:
        note = ("not applicable on the oral terms" if m.not_applicable
                and m.status == "abstained" else "")
        d = "" if m.desirability is None else f"{m.desirability:.3f}"
        r = "" if m.desirability_rank is None else str(m.desirability_rank)
        lines.append(f"| {m.identifier} | {m.status} | {d} | {r} | "
                     f"{', '.join(m.floored) or '-'} | {note} |")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tpp", required=True)
    ap.add_argument("--soft-floor", type=float, default=None)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    rep = rank_controls(load_tpp(args.tpp), soft_floor=args.soft_floor)
    print(json.dumps(rep.as_dict(), indent=2) if args.json else format_table(rep))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
