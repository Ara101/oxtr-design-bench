"""
The modality protocol.

Audit, benchmark and triage must never branch on modality. If they did, the
small-molecule path would be the tested one and the peptide path would quietly
inherit checks that do not apply to it -- which is the mistake this bench exists
to catch: the source project's controls were ~1,000 Da peptides and its
candidates were ~260-500 Da small molecules, so a passing control said nothing
about the thing being ranked.

Every modality therefore implements the same seven operations:

    represent()        normalise an input record into an Entity
    featurize()        Entity -> fixed-width vector, for domain and models
    propose()          generate new entities from a seed, or refuse
    gates()            apply the TPP's hard gates for THIS modality
    dock()             run the configured backend, or report "not run"
    domain_distance()  how far an entity is from a training set
    cost_proxy()       what making it would cost

An operation that cannot be performed returns a NOT-RUN or ABSTAIN result. None
of them may return a number that the modality cannot support.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from typing import Any, Iterable, Protocol, runtime_checkable

import numpy as np


# ---------------------------------------------------------------------------
@dataclass
class Entity:
    """One molecule, in whatever representation its modality uses.

    ``redacted`` is the default posture for anything the pipeline GENERATED:
    the structure is recorded as a salted hash plus aggregate properties, not as
    a structure. ``identifier`` is always safe to print; ``structure`` may not be.
    """

    identifier: str
    modality: str
    structure: str | None = None
    properties: dict[str, Any] = field(default_factory=dict)
    provenance: str = "unknown"
    redacted: bool = False

    def hashed_id(self, salt: str) -> str:
        """Stable, salted digest. Two runs with different salts do not correlate."""
        payload = f"{salt}|{self.modality}|{self.structure or self.identifier}"
        return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]

    def redact(self, salt: str) -> "Entity":
        """Return a copy that carries no structure, only a hash and properties."""
        return Entity(
            identifier=self.hashed_id(salt),
            modality=self.modality,
            structure=None,
            properties=dict(self.properties),
            provenance=self.provenance,
            redacted=True,
        )

    def safe_label(self) -> str:
        return self.identifier if self.redacted else (self.structure or self.identifier)


@dataclass
class GateResult:
    """Outcome of the hard gates for one entity."""

    passed: bool
    failures: tuple[str, ...] = ()
    values: dict[str, Any] = field(default_factory=dict)
    not_evaluated: tuple[str, ...] = ()

    def reason(self) -> str:
        if self.passed and not self.not_evaluated:
            return "pass"
        parts = []
        if self.failures:
            parts.append("fail: " + ", ".join(self.failures))
        if self.not_evaluated:
            parts.append("not evaluated: " + ", ".join(self.not_evaluated))
        return "; ".join(parts) or "pass"


@dataclass
class DockResult:
    """A docking outcome, including the honest absence of one.

    ``status`` is one of:
        ok            a score was produced and the backend is calibrated for it
        low_confidence a score was produced by a backend not calibrated for this
                      size class; usable as a flag, never as a ranking term
        not_run       no backend was configured, or the tool is missing
        failed        the backend ran and errored
    """

    status: str
    score: float | None = None
    score_sd: float | None = None
    n_replicates: int = 0
    backend: str = "none"
    detail: str = ""
    poses: Any = None

    @property
    def usable_for_ranking(self) -> bool:
        return self.status == "ok" and self.score is not None

    def display(self) -> str:
        if self.score is None:
            return f"{self.status}"
        sd = f" +/- {self.score_sd:.2f}" if self.score_sd is not None else ""
        tag = "" if self.status == "ok" else f" [{self.status}]"
        return f"{self.score:.2f}{sd}{tag}"


@dataclass
class DomainResult:
    """How far an entity sits from the data a model was fitted on."""

    distance: float | None
    in_domain: bool | None
    threshold: float | None = None
    metric: str = ""
    detail: str = ""

    @property
    def abstain(self) -> bool:
        """True when no number may be reported for this entity."""
        return self.in_domain is not True


@dataclass
class CostProxy:
    """What making this would cost, in units the modality defines."""

    units: float | None
    basis: str
    detail: str = ""


# ---------------------------------------------------------------------------
@runtime_checkable
class Modality(Protocol):
    """The protocol every modality satisfies. See the module docstring."""

    name: str

    def represent(self, record: dict[str, Any]) -> Entity | None: ...

    def featurize(self, entities: Iterable[Entity]) -> tuple[np.ndarray, list[int]]: ...

    def propose(self, seed: Entity, n: int, **kwargs: Any) -> list[Entity]: ...

    def gates(self, entity: Entity, spec: dict[str, Any]) -> GateResult: ...

    def dock(self, entity: Entity, config: dict[str, Any]) -> DockResult: ...

    def domain_distance(self, entity: Entity,
                        training: Iterable[Entity]) -> DomainResult: ...

    def cost_proxy(self, entity: Entity) -> CostProxy: ...


# ---------------------------------------------------------------------------
class BaseModality:
    """Shared behaviour. Subclasses supply the modality-specific parts."""

    name: str = "base"

    def represent_many(self, records: Iterable[dict[str, Any]]) -> list[Entity]:
        """Normalise a table of records, silently dropping nothing.

        Records that cannot be represented are returned as None by represent()
        and counted here, because a quietly shorter table is how a parse failure
        becomes a missing data point nobody notices.
        """
        out, dropped = [], 0
        for rec in records:
            ent = self.represent(rec)  # type: ignore[attr-defined]
            if ent is None:
                dropped += 1
                continue
            out.append(ent)
        self.last_dropped = dropped
        return out

    def gates(self, entity: Entity, spec: dict[str, Any]) -> GateResult:
        raise NotImplementedError

    def dock(self, entity: Entity, config: dict[str, Any]) -> DockResult:
        """Default: delegate to the configured backend, honestly.

        A modality that has no calibrated backend does not fall through to one
        that happens to be installed.
        """
        from ..docking import runners

        return runners.run(entity, config)

    def cost_proxy(self, entity: Entity) -> CostProxy:
        return CostProxy(units=None, basis="unspecified",
                         detail=f"{self.name} defines no cost proxy")


def registry() -> dict[str, type]:
    """Available modalities, by name. Imported lazily to keep RDKit optional."""
    from .peptide import PeptideModality
    from .small_molecule import SmallMoleculeModality

    return {
        SmallMoleculeModality.name: SmallMoleculeModality,
        PeptideModality.name: PeptideModality,
    }


def get(name: str, **kwargs: Any):
    """Instantiate a modality by name, or say which names exist."""
    reg = registry()
    if name not in reg:
        raise KeyError(f"unknown modality {name!r}; have {sorted(reg)}")
    return reg[name](**kwargs)
