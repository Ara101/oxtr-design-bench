"""
Target product profiles: the only place objectives live.

A TPP says what a good molecule would be for one clinical need -- direction,
counter-targets, objective weights, hard gates, which controls apply, which
docking backend to use, and crucially WHETHER REDISCOVERY VALIDATION IS
AVAILABLE FOR IT. Code reads a TPP; code never contains an objective.

That last field is what keeps the bench honest. Public OXTR bioactivity data is
dominated by antagonists and its pChEMBL values mix binding constants with
functional potencies, so an agonist profile can be DESIGNED for but its
rediscovery cannot be MEASURED. A TPP whose ``rediscovery_validation.available``
is false still runs end to end; the report states that no benchmark number
exists for it rather than quoting one.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import yaml

Direction = Literal["agonist", "antagonist", "either"]
Modality = Literal["small_molecule", "peptide"]

VALID_DIRECTIONS = ("agonist", "antagonist", "either")
VALID_MODALITIES = ("small_molecule", "peptide")
VALID_CONFLICTS = ("none", "cocrystal_active", "cocrystal_inactive",
                   "scaffold_analog_of_cocrystal")


class TPPError(ValueError):
    """A TPP that cannot be trusted to mean what it says."""


@dataclass(frozen=True)
class RediscoveryValidation:
    """Whether a rediscovery benchmark can speak about this profile at all."""

    available: bool
    reason: str
    direction_label_required: bool = True
    notes: str = ""

    def gate(self) -> str:
        return "AVAILABLE" if self.available else "UNAVAILABLE"


@dataclass(frozen=True)
class Objective:
    name: str
    weight: float
    goal: Literal["maximize", "minimize"]
    role: Literal["rank", "gate", "flag"] = "rank"
    validated: bool = True
    note: str = ""


@dataclass(frozen=True)
class TPP:
    name: str
    clinical_need: str
    direction: Direction
    status: Literal["benchmarkable", "design_only"]
    modalities: tuple[str, ...]
    counter_targets: tuple[str, ...]
    objectives: tuple[Objective, ...]
    hard_gates: dict[str, Any]
    controls: dict[str, Any]
    rediscovery_validation: RediscoveryValidation
    docking: dict[str, Any]
    source_path: Path | None = None
    raw: dict[str, Any] = field(default_factory=dict, repr=False)

    # -- derived views ----------------------------------------------------
    @property
    def rank_objectives(self) -> tuple[Objective, ...]:
        return tuple(o for o in self.objectives if o.role == "rank")

    @property
    def flag_objectives(self) -> tuple[Objective, ...]:
        return tuple(o for o in self.objectives if o.role == "flag")

    @property
    def gate_objectives(self) -> tuple[Objective, ...]:
        return tuple(o for o in self.objectives if o.role == "gate")

    def gates_for(self, modality: str) -> dict[str, Any]:
        """Hard gates that apply to one modality.

        Lipinski and ADMET rules are meaningless for a 1,000 Da cyclic peptide,
        so a gate block is keyed by modality and a missing block means no gates
        rather than the small-molecule ones by default.
        """
        block = self.hard_gates.get(modality)
        return dict(block) if isinstance(block, dict) else {}

    def controls_for(self, modality: str, conflict: str | None = None) -> list[str]:
        """Named controls for one modality, optionally one conflict class."""
        block = self.controls.get(modality, {})
        names: list[str] = []
        for key, group in block.items():
            if conflict is not None and key != conflict:
                continue
            if isinstance(group, list):
                names.extend(str(x) for x in group)
        return names

    def gate_controls(self, modality: str) -> list[str]:
        """Controls the PASS/FAIL verdict may rest on: conflict class 'none' only."""
        return self.controls_for(modality, conflict="none")

    def docking_backend(self, modality: str) -> str:
        block = self.docking.get(modality, {})
        return str(block.get("backend", "none"))

    def summary(self) -> str:
        lines = [
            f"TPP              {self.name}",
            f"clinical need    {self.clinical_need}",
            f"direction        {self.direction}",
            f"status           {self.status}",
            f"modalities       {', '.join(self.modalities)}",
            f"counter-targets  {', '.join(self.counter_targets) or '(none)'}",
            f"rediscovery      {self.rediscovery_validation.gate()}"
            f" -- {self.rediscovery_validation.reason}",
        ]
        for m in self.modalities:
            lines.append(f"  {m:<16s} backend={self.docking_backend(m)}  "
                         f"gates={len(self.gates_for(m))}  "
                         f"gate-controls={len(self.gate_controls(m))}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
def _require(doc: dict, key: str, path: Path) -> Any:
    if key not in doc:
        raise TPPError(f"{path}: missing required key '{key}'")
    return doc[key]


def load_tpp(path: str | Path) -> TPP:
    """Read and validate a TPP. Raises TPPError rather than guessing a default."""
    path = Path(path)
    if not path.is_file():
        raise TPPError(f"no TPP at {path}")
    try:
        doc = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError as exc:
        raise TPPError(f"{path}: not valid YAML ({exc})") from exc
    if not isinstance(doc, dict):
        raise TPPError(f"{path}: top level must be a mapping")

    name = str(_require(doc, "name", path))
    if not re.fullmatch(r"[a-z][a-z0-9_]*", name):
        raise TPPError(f"{path}: name {name!r} must be lower_snake_case")

    direction = str(_require(doc, "direction", path))
    if direction not in VALID_DIRECTIONS:
        raise TPPError(f"{path}: direction {direction!r} not in {VALID_DIRECTIONS}")

    modalities = tuple(str(m) for m in _require(doc, "modalities", path))
    if not modalities:
        raise TPPError(f"{path}: at least one modality is required")
    for m in modalities:
        if m not in VALID_MODALITIES:
            raise TPPError(f"{path}: modality {m!r} not in {VALID_MODALITIES}")

    rv_doc = _require(doc, "rediscovery_validation", path)
    if not isinstance(rv_doc, dict) or "available" not in rv_doc:
        raise TPPError(
            f"{path}: rediscovery_validation must be a mapping with 'available'. "
            f"This field is not optional: a profile that cannot be validated must "
            f"say so, so the report can refuse to quote a number for it.")
    if not isinstance(rv_doc["available"], bool):
        raise TPPError(f"{path}: rediscovery_validation.available must be true/false")
    reason = str(rv_doc.get("reason", "")).strip()
    if not reason:
        raise TPPError(f"{path}: rediscovery_validation.reason must say why")
    rv = RediscoveryValidation(
        available=bool(rv_doc["available"]),
        reason=reason,
        direction_label_required=bool(rv_doc.get("direction_label_required", True)),
        notes=str(rv_doc.get("notes", "")),
    )

    status = str(doc.get("status", "benchmarkable" if rv.available else "design_only"))
    if status not in ("benchmarkable", "design_only"):
        raise TPPError(f"{path}: status {status!r} must be benchmarkable or design_only")
    if status == "benchmarkable" and not rv.available:
        raise TPPError(
            f"{path}: status is 'benchmarkable' but rediscovery_validation.available "
            f"is false. One of the two is wrong, and shipping both would let the "
            f"report claim a benchmark that cannot exist.")

    objectives: list[Objective] = []
    for i, o in enumerate(doc.get("objectives", []) or []):
        if not isinstance(o, dict) or "name" not in o:
            raise TPPError(f"{path}: objectives[{i}] must be a mapping with 'name'")
        goal = str(o.get("goal", "maximize"))
        if goal not in ("maximize", "minimize"):
            raise TPPError(f"{path}: objective {o['name']!r} goal must be "
                           f"maximize or minimize")
        role = str(o.get("role", "rank"))
        if role not in ("rank", "gate", "flag"):
            raise TPPError(f"{path}: objective {o['name']!r} role must be "
                           f"rank, gate or flag")
        weight = float(o.get("weight", 0.0))
        if role == "rank" and weight <= 0:
            raise TPPError(f"{path}: ranking objective {o['name']!r} needs a "
                           f"positive weight")
        if role != "rank" and weight:
            raise TPPError(
                f"{path}: objective {o['name']!r} has role {role!r} but a nonzero "
                f"weight. A gate or a flag must not also be a ranker -- that is how "
                f"an unvalidated score ends up ordering a shortlist.")
        objectives.append(Objective(
            name=str(o["name"]), weight=weight, goal=goal, role=role,
            validated=bool(o.get("validated", True)), note=str(o.get("note", ""))))

    rank_total = sum(o.weight for o in objectives if o.role == "rank")
    if objectives and rank_total > 0 and abs(rank_total - 1.0) > 1e-6:
        raise TPPError(
            f"{path}: ranking weights sum to {rank_total:.6f}, not 1.0. Normalise "
            f"them in the file so the profile states the trade-off it means.")

    controls = doc.get("controls", {}) or {}
    if not isinstance(controls, dict):
        raise TPPError(f"{path}: controls must be a mapping keyed by modality")
    for modality, block in controls.items():
        if modality not in VALID_MODALITIES:
            raise TPPError(f"{path}: controls has unknown modality {modality!r}")
        if not isinstance(block, dict):
            raise TPPError(f"{path}: controls.{modality} must be a mapping keyed by "
                           f"structure_conflict class")
        for conflict in block:
            if conflict not in VALID_CONFLICTS:
                raise TPPError(
                    f"{path}: controls.{modality} has key {conflict!r}; controls must "
                    f"be grouped by structure_conflict, one of {VALID_CONFLICTS}")

    docking = doc.get("docking", {}) or {}
    if not isinstance(docking, dict):
        raise TPPError(f"{path}: docking must be a mapping keyed by modality")
    for modality, block in docking.items():
        if modality not in VALID_MODALITIES:
            raise TPPError(f"{path}: docking has unknown modality {modality!r}")
        if not isinstance(block, dict) or "backend" not in block:
            raise TPPError(f"{path}: docking.{modality} needs a 'backend' "
                           f"(use 'none' to declare it is not run)")

    hard_gates = doc.get("hard_gates", {}) or {}
    if not isinstance(hard_gates, dict):
        raise TPPError(f"{path}: hard_gates must be a mapping keyed by modality")
    for modality in hard_gates:
        if modality not in VALID_MODALITIES:
            raise TPPError(f"{path}: hard_gates has unknown modality {modality!r}")

    return TPP(
        name=name,
        clinical_need=str(_require(doc, "clinical_need", path)),
        direction=direction,  # type: ignore[arg-type]
        status=status,  # type: ignore[arg-type]
        modalities=modalities,
        counter_targets=tuple(str(c) for c in doc.get("counter_targets", []) or []),
        objectives=tuple(objectives),
        hard_gates=hard_gates,
        controls=controls,
        rediscovery_validation=rv,
        docking=docking,
        source_path=path,
        raw=doc,
    )


def validate_file(path: str | Path) -> tuple[bool, str]:
    """(ok, message) for the CLI, so a bad TPP is a report and not a traceback."""
    try:
        tpp = load_tpp(path)
    except TPPError as exc:
        return False, str(exc)
    return True, tpp.summary()


def fingerprint(tpp: TPP) -> str:
    """Stable content hash of a TPP, for the run manifest."""
    import hashlib

    blob = json.dumps(tpp.raw, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(blob).hexdigest()
