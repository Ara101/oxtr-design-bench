"""
Audit check 2: do known ligands behave, and are they allowed to say so?

Controls come from the TPP and from data/controls_oxtr.json. They never come from
the pipeline's own output -- a shortlist cannot validate the setup that produced
it.

TWO THINGS MAKE THIS MODULE DIFFERENT FROM A PLAIN CONTROL CHECK.

1. STRUCTURE CONFLICT. The receptor structures were solved around two of these
   ligands: 6TPK is OXTR bound to retosiban, 7QVM is OXTR with oxytocin. Docking
   either one back into its own structure is self-docking -- the pocket was built
   around that molecule. It is a valid REDOCKING sanity check, reported as pose
   RMSD to the crystal pose in its own section, and it is not evidence that the
   setup generalizes. Close analogs (epelsiban shares retosiban's
   diketopiperazine chemistry; carbetocin and atosiban are oxytocin backbone
   analogs) are semi-circular and labelled. The PASS/FAIL verdict rests ONLY on
   controls whose structure_conflict is 'none'.

2. SIZE AND MODALITY MATCHING. Docking score is dominated by molecular size. A
   ~1,000 Da peptide control passing says little about a 300-500 Da small-molecule
   setup, because the two are not in the same regime of the scoring function.
   So controls are drawn per modality, and the report prints the control MW range
   beside the query MW range: if they do not overlap, the check says so instead
   of reporting a pass.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path
from typing import Any, Iterable

import numpy as np

CONFLICT_ORDER = ("none", "scaffold_analog_of_cocrystal",
                  "cocrystal_inactive", "cocrystal_active")

CONFLICT_LABEL = {
    "none": "independent (the verdict rests on these)",
    "scaffold_analog_of_cocrystal": "semi-circular: close to a co-crystal ligand",
    "cocrystal_inactive": "SELF-DOCKING against the inactive structure",
    "cocrystal_active": "SELF-DOCKING against the active structure",
}


# ---------------------------------------------------------------------------
def load_controls(path: str | Path | None = None) -> dict[str, Any]:
    """Read the control definitions. Packaged data unless a path is given."""
    if path is not None:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    with resources.files("oxtr_design_bench.data").joinpath(
            "controls_oxtr.json").open("r", encoding="utf-8") as fh:
        return json.load(fh)


def controls_for(tpp, modality: str, path: str | Path | None = None
                 ) -> list[dict[str, Any]]:
    """The TPP's named controls for one modality, with their full records.

    Raises on a name the data file does not know, rather than quietly running a
    shorter control set than the profile asked for.
    """
    doc = load_controls(path)
    by_name = {c["name"]: c for c in doc["controls"]}
    wanted = tpp.controls_for(modality)
    missing = [n for n in wanted if n not in by_name]
    if missing:
        raise KeyError(
            f"TPP {tpp.name!r} names controls that controls_oxtr.json does not "
            f"define: {missing}. Add them with a verified structure and a "
            f"structure_conflict, or remove them from the profile.")

    out = []
    for name in wanted:
        rec = dict(by_name[name])
        declared = _declared_conflict(tpp, modality, name)
        if declared and declared != rec["structure_conflict"]:
            raise ValueError(
                f"TPP {tpp.name!r} files control {name!r} under "
                f"structure_conflict {declared!r}, but controls_oxtr.json measures "
                f"it as {rec['structure_conflict']!r} ({rec['structure_conflict_basis']}). "
                f"The measurement wins; fix the TPP.")
        if rec["modality"] != modality:
            raise ValueError(
                f"TPP {tpp.name!r} lists {name!r} as a {modality} control but it is "
                f"a {rec['modality']}. Modality-matched controls are the point: a "
                f"peptide control cannot validate a small-molecule setup.")
        out.append(rec)
    return out


def _declared_conflict(tpp, modality: str, name: str) -> str | None:
    for conflict, group in (tpp.controls.get(modality, {}) or {}).items():
        if isinstance(group, list) and name in group:
            return conflict
    return None


# ---------------------------------------------------------------------------
@dataclass
class ControlOutcome:
    name: str
    structure_conflict: str
    direction: str
    mw: float
    delta: float | None = None            # active - inactive; negative = prefers active
    delta_sd: float | None = None
    active: float | None = None
    inactive: float | None = None
    n: int = 0
    expected_state: str | None = None
    observed_state: str | None = None
    concordant: bool | None = None
    status: str = "not_run"
    redock_rmsd: float | None = None

    def as_dict(self) -> dict[str, Any]:
        return {k: getattr(self, k) for k in self.__dataclass_fields__}


@dataclass
class ControlReport:
    verdict: str = "NOT_RUN"
    modality: str = ""
    outcomes: list[ControlOutcome] = field(default_factory=list)
    gate_names: tuple[str, ...] = ()
    mw_range_controls: tuple[float, float] | None = None
    mw_range_queries: tuple[float, float] | None = None
    mw_overlap: bool | None = None
    redock: list[ControlOutcome] = field(default_factory=list)
    messages: list[str] = field(default_factory=list)

    def by_conflict(self) -> dict[str, list[ControlOutcome]]:
        out: dict[str, list[ControlOutcome]] = {k: [] for k in CONFLICT_ORDER}
        for o in self.outcomes:
            out.setdefault(o.structure_conflict, []).append(o)
        return {k: v for k, v in out.items() if v}

    def as_dict(self) -> dict[str, Any]:
        return {
            "check": "controls",
            "verdict": self.verdict,
            "modality": self.modality,
            "gate_controls": list(self.gate_names),
            "outcomes_by_structure_conflict": {
                k: [o.as_dict() for o in v] for k, v in self.by_conflict().items()},
            "self_docking_redock": [o.as_dict() for o in self.redock],
            "mw_range_controls": list(self.mw_range_controls)
            if self.mw_range_controls else None,
            "mw_range_queries": list(self.mw_range_queries)
            if self.mw_range_queries else None,
            "mw_ranges_overlap": self.mw_overlap,
            "messages": self.messages,
        }


# ---------------------------------------------------------------------------
def expected_state(direction: str) -> str:
    """An agonist should prefer the active state; an antagonist the inactive one."""
    return {"agonist": "ACTIVE", "antagonist": "INACTIVE"}.get(direction, "unknown")


def score_controls(tpp,
                   modality: str,
                   scores: dict[str, dict[str, Any]],
                   query_mw: Iterable[float] | None = None,
                   controls_path: str | Path | None = None,
                   redock_rmsd: dict[str, float] | None = None,
                   rmsd_pass: float = 2.0) -> ControlReport:
    """Score the control experiment.

    ``scores`` maps control name -> {'active': float|list, 'inactive': float|list}.
    A list is replicate scores and produces a standard deviation; a single float
    produces none, and the report says so because an unreplicated delta cannot
    be compared with its own scatter.

    Sign convention: delta = active - inactive, so NEGATIVE means the ligand
    prefers the ACTIVE state (a more negative affinity is better binding).
    """
    recs = controls_for(tpp, modality, controls_path)
    rep = ControlReport(modality=modality)
    gate_names = tuple(tpp.gate_controls(modality))
    rep.gate_names = gate_names

    if not gate_names:
        rep.messages.append(
            f"TPP {tpp.name!r} declares no structure_conflict 'none' controls for "
            f"{modality}. Without an independent control there is nothing for a "
            f"PASS to rest on.")

    for rec in recs:
        o = ControlOutcome(name=rec["name"],
                           structure_conflict=rec["structure_conflict"],
                           direction=rec["direction"], mw=float(rec["mw"]),
                           expected_state=expected_state(rec["direction"]))
        s = scores.get(rec["name"])
        if s:
            a, asd, na = _stat(s.get("active"))
            i, isd, ni = _stat(s.get("inactive"))
            if a is not None and i is not None:
                o.active, o.inactive = a, i
                o.n = min(na, ni)
                o.delta = round(a - i, 3)
                if asd is not None and isd is not None:
                    o.delta_sd = round(float(np.hypot(asd, isd)), 3)
                o.observed_state = "ACTIVE" if o.delta < 0 else "INACTIVE"
                o.status = "ok"
                if o.expected_state in ("ACTIVE", "INACTIVE"):
                    o.concordant = (o.observed_state == o.expected_state)
        if redock_rmsd and rec["name"] in redock_rmsd:
            o.redock_rmsd = float(redock_rmsd[rec["name"]])
        if o.structure_conflict in ("cocrystal_active", "cocrystal_inactive"):
            rep.redock.append(o)
        else:
            rep.outcomes.append(o)

    # Size and modality matching -----------------------------------------
    cmw = [r["mw"] for r in recs]
    if cmw:
        rep.mw_range_controls = (round(min(cmw), 1), round(max(cmw), 1))
    qmw = [float(m) for m in (query_mw or []) if m is not None]
    if qmw:
        rep.mw_range_queries = (round(min(qmw), 1), round(max(qmw), 1))
        lo_c, hi_c = rep.mw_range_controls or (0.0, 0.0)
        rep.mw_overlap = not (hi_c < min(qmw) or lo_c > max(qmw))
        if not rep.mw_overlap:
            gap = min(qmw) - hi_c if hi_c < min(qmw) else lo_c - max(qmw)
            rep.messages.append(
                f"controls span {lo_c:.0f}-{hi_c:.0f} Da and queries span "
                f"{min(qmw):.0f}-{max(qmw):.0f} Da -- no overlap, a {abs(gap):.0f} Da "
                f"gap. Docking score is dominated by size, so these controls cannot "
                f"speak for these queries whatever they do. Pick modality- and "
                f"size-matched controls.")

    # Verdict, resting only on structure_conflict 'none' -------------------
    gate = [o for o in rep.outcomes
            if o.structure_conflict == "none" and o.name in gate_names]
    scored = [o for o in gate if o.status == "ok" and o.concordant is not None]
    if not scored:
        rep.verdict = "NOT_RUN"
        rep.messages.append(
            "no independent control produced a usable dual-state score, so the "
            "setup is unvalidated. This is not a failure and not a pass; it means "
            "the check did not run.")
    else:
        n_ok = sum(1 for o in scored if o.concordant)
        unresolved = [o for o in scored
                      if o.delta_sd is not None and o.delta is not None
                      and abs(o.delta) <= 2 * o.delta_sd / max(np.sqrt(o.n), 1)]
        if unresolved:
            rep.messages.append(
                "unresolved above conformer scatter: "
                + ", ".join(f"{o.name} (delta {o.delta:+.2f} +/- {o.delta_sd:.2f})"
                            for o in unresolved)
                + ". Treat their direction as undetermined, not as agreement.")
        if n_ok == len(scored):
            rep.verdict = "PASS"
            rep.messages.append(
                f"all {len(scored)} independent control(s) prefer the expected state.")
        elif n_ok == 0:
            rep.verdict = "FAIL"
            rep.messages.append(
                f"no independent control prefers its expected state. Rigid "
                f"dual-state docking does not reproduce known pharmacology at this "
                f"target; drop the state comparison rather than reporting it.")
        else:
            rep.verdict = "PARTIAL"
            rep.messages.append(
                f"{n_ok} of {len(scored)} independent controls behave. Treat the "
                f"state comparison as suggestive and do not rank on it.")
        if len(scored) < 2:
            rep.messages.append(
                f"the verdict rests on {len(scored)} control. One control is an "
                f"anecdote; add independent controls before relying on it.")

    # Self-docking, reported separately and never pooled -------------------
    for o in rep.redock:
        if o.redock_rmsd is None:
            o.status = o.status if o.status == "ok" else "not_run"
            rep.messages.append(
                f"{o.name} is the co-crystal ligand ({o.structure_conflict}). Its "
                f"only valid use is a redocking check, and no pose RMSD was supplied "
                f"-- so it contributes nothing here. Its dual-state delta, if any, "
                f"is NOT evidence that the setup generalizes.")
        else:
            verdict = "within" if o.redock_rmsd <= rmsd_pass else "outside"
            rep.messages.append(
                f"redock {o.name}: pose RMSD {o.redock_rmsd:.2f} A, {verdict} the "
                f"{rmsd_pass:.1f} A criterion. This tests that the setup can "
                f"reproduce a pose it was built around; it says nothing about a "
                f"molecule it was not.")

    return rep


def _stat(value: Any) -> tuple[float | None, float | None, int]:
    if value is None:
        return None, None, 0
    if isinstance(value, (int, float, np.floating)):
        return float(value), None, 1
    arr = np.asarray([v for v in value if v is not None], dtype=float)
    if arr.size == 0:
        return None, None, 0
    sd = float(arr.std(ddof=1)) if arr.size > 1 else None
    return float(arr.mean()), sd, int(arr.size)
