# ALTERNATIVE IMPLEMENTATION -- NOT USED BY THIS REPO'S PIPELINE.
# Category rules (applies_to, hard, soft_floor), the NA evidence tier and a
# SAscore-only profile. It lives in alternatives/category_rules/overlay and is applied
# to a scratch copy of the repo by alternatives/category_rules/run_alt.py.
# Read alternatives/category_rules/README.md first.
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

# Evidence tiers. Tier placement is a property of the PREDICTION, not of the
# property: the same affinity model is Tier B for a molecule inside its domain
# and Tier C for one outside it, so the final placement is decided per molecule
# at triage. What the TPP declares is the BEST tier an objective can reach.
#
#   A  deterministic, or empirical with a published error      -> ranks
#   B  model prediction WITH quantified uncertainty AND the
#      query inside the model's domain                         -> ranks, with an interval
#   C  out-of-domain, unvalidated, or non-reproducible         -> gate or flag only
#
# The rule this encodes: unreliable predictions do not get ranking authority.
# Reweighting cannot fix a weighted sum whose terms are unreliable, because the
# weights were never the problem.
VALID_TIERS = ("A", "B", "C")
VALID_DESIRABILITY_SHAPES = ("larger_is_better", "smaller_is_better", "hump")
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
class Desirability:
    """A Derringer-Suich desirability transform declared in the TPP.

    ``shape`` is larger_is_better, smaller_is_better, or hump (two-sided, where
    anything between ``target`` and ``target_upper`` is fully desirable). The
    breakpoints are scientific judgements and belong in the profile with their
    citation, never as a default in code.
    """

    shape: str
    lower: float
    target: float
    target_upper: float | None = None
    upper: float | None = None
    citation: str = ""

    def __call__(self, value: float | None) -> float | None:
        """Map a value to d in [0, 1]. None in, None out -- never 0.

        A missing value is not an undesirable value. Returning 0 would eliminate
        the molecule under a geometric mean, which is a verdict the data does
        not support.
        """
        if value is None:
            return None
        v = float(value)
        if self.shape == "larger_is_better":
            if v <= self.lower:
                return 0.0
            if v >= self.target:
                return 1.0
            return (v - self.lower) / (self.target - self.lower)
        if self.shape == "smaller_is_better":
            if v >= self.lower:
                return 0.0
            if v <= self.target:
                return 1.0
            return (self.lower - v) / (self.lower - self.target)
        # hump: fully desirable on [target, target_upper], tailing to 0 at the
        # outer bounds.
        hi_plateau = self.target_upper if self.target_upper is not None else self.target
        if self.target <= v <= hi_plateau:
            return 1.0
        if v < self.target:
            if self.lower is None or v <= self.lower:
                return 0.0
            return (v - self.lower) / (self.target - self.lower)
        if self.upper is None or v >= self.upper:
            return 0.0
        return (self.upper - v) / (self.upper - hi_plateau)


@dataclass(frozen=True)
class Objective:
    name: str
    weight: float
    goal: Literal["maximize", "minimize"]
    tier: Literal["A", "B", "C"] = "A"
    role: Literal["rank", "gate", "flag"] = "rank"
    validated: bool = True
    note: str = ""
    desirability: Desirability | None = None
    source: str = ""
    # Modalities this objective's thresholds were derived for. Empty means it
    # applies to every modality. A molecule outside the list is NOT APPLICABLE on
    # this objective: it is neither scored 0 nor scored on a borrowed threshold.
    applies_to: tuple[str, ...] = ()
    # A hard objective is a requirement with evidence behind it, and a
    # desirability of 0 eliminates the molecule. A soft objective is a
    # preference: its desirability is lifted to the profile's ``soft_floor``
    # before aggregation, so one poor term lowers the score without ending it.
    hard: bool = True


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
    def soft_floor(self) -> float | None:
        """Floor applied to soft objectives' desirability, or None if unused."""
        v = (self.raw.get("ranking") or {}).get("soft_floor")
        return None if v is None else float(v)

    def applicable(self, objective: str, modality: str | None) -> bool:
        """Does ``objective``'s threshold set apply to a molecule of ``modality``?

        An unknown modality (None) is treated as applicable, which preserves the
        behaviour of callers that never declared one.
        """
        obj = next((o for o in self.objectives if o.name == objective), None)
        if obj is None or not obj.applies_to or modality is None:
            return True
        return modality in obj.applies_to

    def objectives_in_tier(self, tier: str) -> tuple[Objective, ...]:
        return tuple(o for o in self.objectives if o.tier == tier.upper())

    @property
    def tier_c_objectives(self) -> tuple[Objective, ...]:
        """Tier C objectives, which gate or flag and never rank."""
        return self.objectives_in_tier("C")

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
            f"evidence tiers   A={len(self.objectives_in_tier('A'))} "
            f"B={len(self.objectives_in_tier('B'))} "
            f"C={len(self.objectives_in_tier('C'))} (C never ranks)",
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

        if "tier" not in o:
            raise TPPError(
                f"{path}: objective {o['name']!r} declares no evidence tier. "
                f"Every objective must say which of {VALID_TIERS} it can reach, "
                f"because that is what decides whether it may rank.")
        tier = str(o["tier"]).upper()
        if tier not in VALID_TIERS:
            raise TPPError(f"{path}: objective {o['name']!r} tier {tier!r} not in "
                           f"{VALID_TIERS}")

        # THE RULE THE SCHEMA EXISTS TO ENFORCE. A Tier C prediction is
        # out-of-domain, unvalidated or non-reproducible. Giving it a weight is
        # exactly the defect the ranking redesign removes, so it is refused here
        # rather than left to the author's discipline.
        if tier == "C" and weight > 0:
            raise TPPError(
                f"{path}: objective {o['name']!r} is Tier C and carries weight "
                f"{weight}. Tier C evidence is out-of-domain, unvalidated or "
                f"non-reproducible and must never have ranking authority -- use "
                f"role 'gate' or 'flag' with no weight. Reweighting cannot repair "
                f"a composite whose terms are unreliable.")
        if tier == "C" and role == "rank":
            raise TPPError(
                f"{path}: objective {o['name']!r} is Tier C with role 'rank'. "
                f"Tier C may only gate or flag.")

        des = None
        d = o.get("desirability")
        if d is not None:
            if not isinstance(d, dict):
                raise TPPError(f"{path}: {o['name']!r} desirability must be a mapping")
            shape = str(d.get("shape", ""))
            if shape not in VALID_DESIRABILITY_SHAPES:
                raise TPPError(
                    f"{path}: {o['name']!r} desirability shape {shape!r} not in "
                    f"{VALID_DESIRABILITY_SHAPES}")
            for key in ("lower", "target"):
                if key not in d:
                    raise TPPError(f"{path}: {o['name']!r} desirability needs {key!r}")
            if shape == "hump" and d.get("upper") is None:
                raise TPPError(f"{path}: {o['name']!r} hump desirability needs 'upper'")
            if not str(d.get("citation", "")).strip():
                raise TPPError(
                    f"{path}: {o['name']!r} desirability has no citation. These "
                    f"breakpoints are scientific judgements; record where they "
                    f"come from so a reader can disagree with them.")
            des = Desirability(
                shape=shape, lower=float(d["lower"]), target=float(d["target"]),
                target_upper=(float(d["target_upper"])
                              if d.get("target_upper") is not None else None),
                upper=(float(d["upper"]) if d.get("upper") is not None else None),
                citation=str(d["citation"]))
        if role == "rank" and des is None:
            raise TPPError(
                f"{path}: ranking objective {o['name']!r} has no desirability "
                f"block. Desirability aggregation needs one per ranking term; a "
                f"bare weight is the procedure this redesign replaces.")

        applies_raw = o.get("applies_to", []) or []
        if not isinstance(applies_raw, list):
            raise TPPError(f"{path}: {o['name']!r} applies_to must be a list of "
                           f"modalities")
        applies_to = tuple(str(m) for m in applies_raw)
        for m in applies_to:
            if m not in VALID_MODALITIES:
                raise TPPError(f"{path}: {o['name']!r} applies_to has unknown "
                               f"modality {m!r}; expected one of {VALID_MODALITIES}")
            if m not in modalities:
                raise TPPError(f"{path}: {o['name']!r} applies_to {m!r}, which is "
                               f"not one of this profile's modalities {modalities}")
        hard = o.get("hard", True)
        if not isinstance(hard, bool):
            raise TPPError(f"{path}: {o['name']!r} hard must be true or false")
        if not hard and role != "rank":
            raise TPPError(f"{path}: {o['name']!r} is soft (hard: false) but has "
                           f"role {role!r}; only ranking objectives can be soft")

        objectives.append(Objective(
            name=str(o["name"]), weight=weight, goal=goal, tier=tier, role=role,
            validated=bool(o.get("validated", True)), note=str(o.get("note", "")),
            desirability=des, source=str(o.get("source", "")),
            applies_to=applies_to, hard=hard))

    if any(not ob.hard for ob in objectives):
        floor = (doc.get("ranking") or {}).get("soft_floor")
        if floor is None:
            raise TPPError(
                f"{path}: a ranking objective is soft (hard: false) but "
                f"ranking.soft_floor is not declared. The floor is a judgement and "
                f"belongs in the profile, with the reason for it, not as a default "
                f"in code.")
        try:
            floor_f = float(floor)
        except (TypeError, ValueError) as exc:
            raise TPPError(f"{path}: ranking.soft_floor must be a number") from exc
        if not 0.0 < floor_f < 1.0:
            raise TPPError(f"{path}: ranking.soft_floor must be strictly between "
                           f"0 and 1, got {floor_f}")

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
