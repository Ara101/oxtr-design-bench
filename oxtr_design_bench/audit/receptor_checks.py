"""
Receptor hygiene: the three ways a receptor file quietly stops being the thing
you think you are docking into.

1. A FLEXIBLE TERMINUS IN THE BOX. Predicted full-length structures drape a
   disordered N-terminal tail across the orthosteric site. Experimental
   structures do not resolve that tail, so the two are not comparable: the
   prediction has dozens of atoms inside the search box where the reference has
   none. Peptide ligands cannot dock at all, and the occlusion varies between
   predictions of the same sequence for reasons unrelated to any mutation.

2. A SUBSTITUTION LOST TO TRIMMING. Trimming to a shared residue range is the
   right fix for mismatched constructs -- and it silently deletes any mutation
   outside that range. The model is then wild-type at the position the run is
   named after, and every number it produces is a wild-type number wearing a
   variant's label.

3. A MISLABELLED MODEL. A file named for a substitution may not carry it. Assert
   the residue identity at the position, from the coordinates, before the model
   is used for anything.

All three are assertions rather than warnings. Each one, undetected, produces a
complete set of plausible numbers that mean something other than what they say.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

import numpy as np

from .alignment import (Box, THREE_TO_ONE, ca_map, coords, read_pdb)


@dataclass
class Substitution:
    """A substitution to assert, in 1-letter/position/1-letter form."""

    wildtype: str
    position: int
    variant: str

    @classmethod
    def parse(cls, text: str) -> "Substitution":
        t = text.strip()
        if len(t) < 3 or not t[1:-1].isdigit():
            raise ValueError(f"cannot parse substitution {text!r}; expected e.g. L206V")
        return cls(t[0].upper(), int(t[1:-1]), t[-1].upper())

    def __str__(self) -> str:
        return f"{self.wildtype}{self.position}{self.variant}"


@dataclass
class ReceptorCheck:
    name: str
    verdict: str                       # PASS | WARN | FAIL | NOT_RUN
    detail: str = ""
    values: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "verdict": self.verdict,
                "detail": self.detail, "values": self.values}


@dataclass
class ReceptorReport:
    receptor: str
    verdict: str = "NOT_RUN"
    checks: list[ReceptorCheck] = field(default_factory=list)
    messages: list[str] = field(default_factory=list)

    def add(self, check: ReceptorCheck) -> None:
        self.checks.append(check)
        order = {"FAIL": 3, "WARN": 2, "PASS": 1, "NOT_RUN": 0}
        if order[check.verdict] > order.get(self.verdict, 0):
            self.verdict = check.verdict
        elif self.verdict == "NOT_RUN" and check.verdict == "PASS":
            self.verdict = "PASS"

    def as_dict(self) -> dict[str, Any]:
        return {"check": "receptor_hygiene", "receptor": self.receptor,
                "verdict": self.verdict,
                "checks": [c.as_dict() for c in self.checks],
                "messages": self.messages}


# ---------------------------------------------------------------------------
def terminus_in_box(pdb: str | Path, box: Box, chain: str | None = None,
                    terminus_residues: int = 40,
                    reference_pdb: str | Path | None = None,
                    reference_chain: str | None = None) -> ReceptorCheck:
    """Count N-terminal atoms sitting inside the search box.

    Compared against a reference when one is given, because the number that
    matters is not "are there atoms here" but "are there atoms here that the
    reference structure does not have".
    """
    lines = read_pdb(pdb)
    if chain:
        lines = [L for L in lines if L[21] == chain]
    if not lines:
        return ReceptorCheck("terminus_in_box", "FAIL",
                             f"no atoms found in {Path(pdb).name}"
                             + (f" chain {chain}" if chain else ""))

    def count(ls: list[str]) -> int:
        sel = []
        for L in ls:
            try:
                if int(L[22:26]) <= terminus_residues:
                    sel.append(L)
            except ValueError:
                continue
        if not sel:
            return 0
        return int(box.contains(coords(sel)).sum())

    n = count(lines)
    values: dict[str, Any] = {"n_terminal_atoms_in_box": n,
                              "terminus_residues": terminus_residues}

    n_ref = None
    if reference_pdb is not None:
        ref = read_pdb(reference_pdb)
        if reference_chain:
            ref = [L for L in ref if L[21] == reference_chain]
        n_ref = count(ref)
        values["reference_n_terminal_atoms_in_box"] = n_ref

    if n == 0:
        return ReceptorCheck("terminus_in_box", "PASS",
                             "no N-terminal atom inside the box", values)
    if n_ref is not None and n_ref > 0:
        return ReceptorCheck(
            "terminus_in_box", "WARN",
            f"{n} N-terminal atoms inside the box, and the reference has {n_ref} "
            f"there too -- so the occlusion is a property of the target, not of "
            f"this model. Comparable, but peptide docking is still obstructed.",
            values)
    return ReceptorCheck(
        "terminus_in_box", "FAIL",
        f"{n} N-terminal atoms (residues <= {terminus_residues}) sit inside the "
        f"search box"
        + (f", where the reference has none" if n_ref == 0 else "")
        + ". A disordered terminus across the orthosteric site blocks peptide "
          "ligands outright and varies between predictions of the same sequence, "
          "so differences between such models are not sequence effects. Trim the "
          "terminus to the reference range before docking.",
        values)


def substitution_present(pdb: str | Path, substitutions: Iterable[Substitution | str],
                         chain: str | None = None) -> list[ReceptorCheck]:
    """Assert each substitution is actually in the coordinates."""
    lines = read_pdb(pdb)
    chains_present = sorted({L[21] for L in lines})
    ch = chain or (chains_present[0] if chains_present else "")
    cam = ca_map(lines, ch)
    out: list[ReceptorCheck] = []

    for sub in substitutions:
        s = Substitution.parse(sub) if isinstance(sub, str) else sub
        name = f"substitution_{s}"
        if s.position not in cam:
            lo = min(cam) if cam else None
            hi = max(cam) if cam else None
            out.append(ReceptorCheck(
                name, "FAIL",
                f"residue {s.position} is absent from chain {ch} "
                + (f"(modelled range {lo}-{hi})" if lo is not None else "(no CA atoms)")
                + f". If this file was trimmed to a shared range, the {s} "
                  f"substitution was DELETED by the trim: the model is wild-type "
                  f"here and any result labelled {s} is a wild-type result.",
                {"position": s.position, "modelled_range": [lo, hi]}))
            continue
        observed3 = cam[s.position][1]
        observed = THREE_TO_ONE.get(observed3, "?")
        if observed == s.variant:
            out.append(ReceptorCheck(
                name, "PASS", f"residue {s.position} is {observed3} ({observed}) "
                              f"as expected",
                {"position": s.position, "observed": observed,
                 "expected": s.variant}))
        elif observed == s.wildtype:
            out.append(ReceptorCheck(
                name, "FAIL",
                f"residue {s.position} is still the wild-type {observed3} "
                f"({observed}); this model does NOT carry {s}",
                {"position": s.position, "observed": observed,
                 "expected": s.variant}))
        else:
            out.append(ReceptorCheck(
                name, "FAIL",
                f"residue {s.position} is {observed3} ({observed}), which is "
                f"neither the wild-type {s.wildtype} nor the expected {s.variant}. "
                f"This file is mislabelled or misnumbered.",
                {"position": s.position, "observed": observed,
                 "expected": s.variant}))
    return out


def trim_range_covers(trim_range: tuple[int, int] | list[int],
                      substitutions: Iterable[Substitution | str]) -> ReceptorCheck:
    """Check a planned trim before it deletes the thing being studied.

    Cheap, and it turns a silent void result into a refusal at setup time.
    """
    lo, hi = int(trim_range[0]), int(trim_range[1])
    subs = [Substitution.parse(s) if isinstance(s, str) else s for s in substitutions]
    outside = [s for s in subs if not (lo <= s.position <= hi)]
    values = {"trim_range": [lo, hi],
              "substitutions": [str(s) for s in subs],
              "outside": [str(s) for s in outside]}
    if not subs:
        return ReceptorCheck("trim_range_covers", "NOT_RUN",
                             "no substitutions to check", values)
    if outside:
        return ReceptorCheck(
            "trim_range_covers", "FAIL",
            f"{len(outside)} substitution(s) fall outside the trim range {lo}-{hi}: "
            f"{', '.join(str(s) for s in outside)}. Trimming would delete them, and "
            f"the run would compare wild-type against wild-type while reporting a "
            f"variant effect. Widen the range, or drop these substitutions from the "
            f"panel and say so.",
            values)
    return ReceptorCheck(
        "trim_range_covers", "PASS",
        f"all {len(subs)} substitution(s) lie inside the trim range {lo}-{hi}",
        values)


def audit_receptor(pdb: str | Path, box: Box,
                   chain: str | None = None,
                   substitutions: Iterable[Substitution | str] = (),
                   trim_range: tuple[int, int] | list[int] | None = None,
                   reference_pdb: str | Path | None = None,
                   reference_chain: str | None = None,
                   terminus_residues: int = 40) -> ReceptorReport:
    """Run every hygiene check on one receptor file."""
    rep = ReceptorReport(receptor=str(Path(pdb).name))
    subs = list(substitutions)

    if trim_range is not None and subs:
        rep.add(trim_range_covers(trim_range, subs))
    rep.add(terminus_in_box(pdb, box, chain, terminus_residues,
                            reference_pdb, reference_chain))
    for check in substitution_present(pdb, subs, chain):
        rep.add(check)

    lines = read_pdb(pdb)
    if chain:
        lines = [L for L in lines if L[21] == chain]
    cam = ca_map(lines, chain or (sorted({L[21] for L in lines})[0] if lines else ""))
    if cam:
        in_box = int(box.contains(coords(lines)).sum())
        rep.add(ReceptorCheck(
            "atoms_in_box", "PASS" if in_box > 0 else "FAIL",
            f"{in_box} receptor atoms inside the box"
            + ("" if in_box else "; the box is in solvent or mis-centred"),
            {"atoms_in_box": in_box, "modelled_range": [min(cam), max(cam)],
             "n_residues": len(cam)}))
    return rep
