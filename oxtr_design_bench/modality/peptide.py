"""
Peptide modality: sequence + bridge chemistry in, analog enumeration out.

Oxytocin is a nine-residue cyclic peptide: CYIQNCPLG, with a disulfide between
Cys1 and Cys6 and a C-terminal amide. Every clinical OXTR peptide is a
substitution pattern on that scaffold -- carbetocin replaces the disulfide with
a carba bridge and O-methylates Tyr2; atosiban is 1-deamino-2-D-Tyr(OEt)-4-Thr-
8-Orn-oxytocin. So ``propose()`` here is position-wise analog enumeration on a
known scaffold, not a deep generator: the space worth searching is small, well
charted, and enumerable exactly.

What this modality deliberately does NOT do is score a ~1,000 Da cyclic peptide
with a rigid-receptor Vina-family function. The configured backend for peptides
is ``none`` in every shipped TPP, so ``dock()`` reports "not run". That is a real
limitation reported as one, rather than a number the scoring function cannot
support.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any, Iterable

import numpy as np

from .base import (BaseModality, CostProxy, DomainResult, Entity, GateResult)

# Oxytocin, the scaffold every analog in this modality is a substitution on.
OXYTOCIN_SEQ = "CYIQNCPLG"

# The 20 proteinogenic residues plus the non-natural ones that appear in
# marketed or trialled OXTR peptides. Cost units are relative SPPS cost per
# coupling: a standard Fmoc amino acid is 1.0, a non-natural or D-residue costs
# more because of reagent price and lower coupling yield.
RESIDUES: dict[str, dict[str, Any]] = {
    **{aa: {"natural": True, "cost": 1.0, "name": aa} for aa in "ACDEFGHIKLMNPQRSTVWY"},
    "Orn": {"natural": False, "cost": 2.5, "name": "ornithine"},
    "d-Tyr": {"natural": False, "cost": 2.0, "name": "D-tyrosine"},
    "d-Trp": {"natural": False, "cost": 2.0, "name": "D-tryptophan"},
    "Tyr(OEt)": {"natural": False, "cost": 3.0, "name": "O-ethyl-tyrosine"},
    "Tyr(OMe)": {"natural": False, "cost": 3.0, "name": "O-methyl-tyrosine"},
    "Hgl": {"natural": False, "cost": 3.5, "name": "homoglutamine"},
    "Abu": {"natural": False, "cost": 2.0, "name": "2-aminobutyric acid"},
    "Mpa": {"natural": False, "cost": 2.5, "name": "3-mercaptopropionic acid"},
}

# Bridge chemistry. The carba bridge is why carbetocin tolerates ambient
# storage: a thioether cannot be reduced or scrambled the way a disulfide can.
BRIDGES: dict[str, dict[str, Any]] = {
    "disulfide": {"stability": 0.30, "cost": 1.0,
                  "note": "reducible and prone to scrambling; oxytocin's own bridge"},
    "carba": {"stability": 0.90, "cost": 2.5,
              "note": "thioether; carbetocin's bridge, the ambient-stability precedent"},
    "lactam": {"stability": 0.85, "cost": 3.0,
               "note": "amide bridge; stable but changes ring geometry more"},
    "none": {"stability": 0.10, "cost": 0.0,
             "note": "linear peptide; loses the cyclic conformation OXTR binds"},
}

# Protease cleavage motifs, as a transparent proxy. These are coarse specificity
# rules, not a predictor: the point is to count obvious liabilities, and the
# report must label the number a proxy.
PROTEASE_MOTIFS: tuple[tuple[str, str], ...] = (
    (r"[KR](?![P])", "trypsin (K/R not followed by P)"),
    (r"[FWY](?![P])", "chymotrypsin (F/W/Y not followed by P)"),
    (r"[LM](?![P])", "pepsin-like (L/M)"),
    (r"[AVL]A", "elastase-like"),
)


@dataclass
class PeptideSpec:
    """A peptide as this modality represents it: residues plus bridge."""

    residues: tuple[str, ...]
    bridge: str = "disulfide"
    c_terminal_amide: bool = True
    n_terminal_mod: str = "none"

    def sequence(self) -> str:
        """One-letter where possible, bracketed token otherwise."""
        return "".join(r if len(r) == 1 else f"[{r}]" for r in self.residues)

    def descriptor(self) -> str:
        bits = [self.sequence(), f"bridge={self.bridge}"]
        if self.c_terminal_amide:
            bits.append("C-amide")
        if self.n_terminal_mod != "none":
            bits.append(f"N-{self.n_terminal_mod}")
        return " ".join(bits)

    @classmethod
    def parse(cls, text: str, bridge: str = "disulfide", **kw) -> "PeptideSpec | None":
        """Parse 'CY[Tyr(OMe)]IQNCPLG' or plain 'CYIQNCPLG'."""
        residues: list[str] = []
        i = 0
        while i < len(text):
            ch = text[i]
            if ch == "[":
                j = text.find("]", i)
                if j < 0:
                    return None
                token = text[i + 1:j]
                if token not in RESIDUES:
                    return None
                residues.append(token)
                i = j + 1
            elif ch.isspace():
                i += 1
            else:
                if ch.upper() not in RESIDUES:
                    return None
                residues.append(ch.upper())
                i += 1
        if not residues:
            return None
        return cls(residues=tuple(residues), bridge=bridge, **kw)


class PeptideModality(BaseModality):
    name = "peptide"

    def __init__(self, scaffold: str = OXYTOCIN_SEQ):
        self.scaffold = scaffold
        self.last_dropped = 0

    # -- protocol ---------------------------------------------------------
    def represent(self, record: dict[str, Any]) -> Entity | None:
        raw = (record.get("sequence") or record.get("helm")
               or record.get("peptide") or record.get("structure"))
        if not raw:
            # A peptide given only as SMILES is accepted but flagged: the
            # position-wise machinery cannot operate on it.
            smi = record.get("smiles") or record.get("SMILES")
            if not smi:
                return None
            return Entity(
                identifier=str(record.get("name") or "peptide"),
                modality=self.name, structure=str(smi),
                properties={"representation": "smiles_only",
                            "note": "no sequence given; position-wise gates "
                                    "cannot be evaluated"},
                provenance=str(record.get("provenance", "input")))
        spec = PeptideSpec.parse(str(raw), bridge=str(record.get("bridge", "disulfide")),
                                 c_terminal_amide=bool(record.get("c_terminal_amide", True)),
                                 n_terminal_mod=str(record.get("n_terminal_mod", "none")))
        if spec is None:
            return None
        return Entity(
            identifier=str(record.get("name") or spec.sequence()),
            modality=self.name,
            structure=spec.descriptor(),
            properties=self.properties(spec) | {"spec": spec},
            provenance=str(record.get("provenance", "input")))

    def properties(self, spec: PeptideSpec) -> dict[str, Any]:
        seq_natural = "".join(r for r in spec.residues if len(r) == 1)
        n_nonnat = sum(1 for r in spec.residues if len(r) > 1)
        bridge = BRIDGES.get(spec.bridge, BRIDGES["none"])
        sites = self.protease_sites(spec)
        return {
            "sequence": spec.sequence(),
            "length": len(spec.residues),
            "n_non_natural": n_nonnat,
            "bridge": spec.bridge,
            "cyclic": spec.bridge != "none",
            "c_terminal_amide": spec.c_terminal_amide,
            "n_terminal_mod": spec.n_terminal_mod,
            "protease_sites": len(sites),
            "protease_detail": sites,
            "free_cysteine": self.free_cysteine(spec),
            "aggregation_proxy": self.aggregation_proxy(seq_natural),
            "ambient_stability_proxy": self.stability_proxy(spec),
            "spps_cost_units": self.spps_cost(spec),
            "mw_estimate": self.mw_estimate(spec),
        }

    def featurize(self, entities: Iterable[Entity]) -> tuple[np.ndarray, list[int]]:
        """Position-wise one-hot over the scaffold, plus bridge and modifications.

        Fixed width so the matrix is comparable across analogs of one scaffold.
        Anything longer than the scaffold is truncated into the trailing block
        and flagged by its length property, rather than silently reshaping the
        feature space.
        """
        alphabet = sorted(RESIDUES)
        idx = {r: i for i, r in enumerate(alphabet)}
        bridges = sorted(BRIDGES)
        width = len(self.scaffold) * len(alphabet) + len(bridges) + 2
        rows, kept = [], []
        for i, ent in enumerate(entities):
            spec = ent.properties.get("spec")
            if not isinstance(spec, PeptideSpec):
                continue
            vec = np.zeros(width, dtype=np.float32)
            for pos, res in enumerate(spec.residues[:len(self.scaffold)]):
                if res in idx:
                    vec[pos * len(alphabet) + idx[res]] = 1.0
            base = len(self.scaffold) * len(alphabet)
            if spec.bridge in bridges:
                vec[base + bridges.index(spec.bridge)] = 1.0
            vec[base + len(bridges)] = 1.0 if spec.c_terminal_amide else 0.0
            vec[base + len(bridges) + 1] = 0.0 if spec.n_terminal_mod == "none" else 1.0
            rows.append(vec)
            kept.append(i)
        if not rows:
            return np.zeros((0, width), dtype=np.float32), []
        return np.vstack(rows), kept

    def propose(self, seed: Entity, n: int,
                positions: Iterable[int] | None = None,
                substitutions: Iterable[str] | None = None,
                bridges: Iterable[str] | None = None,
                include_seed: bool = False,
                **kwargs: Any) -> list[Entity]:
        """Enumerate position-wise analogs of the seed, deterministically.

        Enumeration order is fixed, so two runs with the same arguments produce
        the same analogs in the same order -- which is what makes the run
        manifest able to assert that a result is reproducible.
        """
        spec = seed.properties.get("spec")
        if not isinstance(spec, PeptideSpec):
            raise ValueError("peptide propose() needs a seed with a parsed sequence; "
                             "a SMILES-only peptide cannot be enumerated position-wise")
        L = len(spec.residues)
        pos_list = sorted(set(positions)) if positions is not None else list(range(L))
        subs = sorted(set(substitutions)) if substitutions is not None else \
            sorted(r for r in RESIDUES if RESIDUES[r]["natural"])
        bridge_list = sorted(set(bridges)) if bridges is not None else [spec.bridge]

        out: list[Entity] = []
        if include_seed:
            out.append(seed)
        for bridge in bridge_list:
            for pos in pos_list:
                if not (0 <= pos < L):
                    continue
                for res in subs:
                    if res == spec.residues[pos] and bridge == spec.bridge:
                        continue
                    residues = list(spec.residues)
                    residues[pos] = res
                    cand = PeptideSpec(tuple(residues), bridge=bridge,
                                       c_terminal_amide=spec.c_terminal_amide,
                                       n_terminal_mod=spec.n_terminal_mod)
                    label = (f"{seed.identifier}:{pos + 1}"
                             f"{spec.residues[pos]}>{res}"
                             + (f"/{bridge}" if bridge != spec.bridge else ""))
                    out.append(Entity(
                        identifier=label, modality=self.name,
                        structure=cand.descriptor(),
                        properties=self.properties(cand) | {"spec": cand,
                                                            "parent": seed.identifier},
                        provenance="enumerated"))
                    if len(out) >= n:
                        return out
        return out

    def gates(self, entity: Entity, spec_dict: dict[str, Any]) -> GateResult:
        p = entity.properties
        spec = p.get("spec")
        failures: list[str] = []
        not_evaluated: list[str] = []
        values: dict[str, Any] = {}

        if not isinstance(spec, PeptideSpec):
            return GateResult(
                passed=False, failures=("no sequence; position-wise gates "
                                        "cannot be evaluated",),
                not_evaluated=tuple(sorted(spec_dict)))

        numeric = (
            ("length_max", "length", "<="), ("length_min", "length", ">="),
            ("protease_sites_max", "protease_sites", "<="),
            ("aggregation_proxy_max", "aggregation_proxy", "<="),
            ("spps_cost_units_max", "spps_cost_units", "<="),
            ("n_non_natural_max", "n_non_natural", "<="),
        )
        for key, prop, op in numeric:
            if key not in spec_dict:
                continue
            limit = float(spec_dict[key])
            got = p.get(prop)
            if got is None:
                not_evaluated.append(f"{key} ({prop} unavailable)")
                continue
            values[prop] = got
            bad = (float(got) > limit) if op == "<=" else (float(got) < limit)
            if bad:
                failures.append(f"{prop}={float(got):g} vs {key}={limit:g}")

        if spec_dict.get("require_cyclic") and not p.get("cyclic"):
            failures.append("not cyclic (bridge=none); OXTR binds the cyclic conformation")
        if spec_dict.get("forbid_free_cysteine") and p.get("free_cysteine"):
            failures.append(f"free cysteine x{p['free_cysteine']} (oxidation liability)")
        if spec_dict.get("prefer_non_disulfide_bridge") and p.get("bridge") == "disulfide":
            # A preference, not a gate: recorded so triage can weight it, and
            # never silently promoted into a rejection.
            values["bridge_preference"] = "disulfide penalised but not rejected"

        for key in ("require_in_domain", "require_direction_label"):
            if spec_dict.get(key):
                not_evaluated.append(f"{key} (enforced at triage)")

        # Lipinski/ADMET keys must never appear in a peptide gate block. If one
        # does it is a TPP authoring error, and silently ignoring it would let a
        # profile believe it was filtering when it was not.
        for key in spec_dict:
            if key in ("mw_max", "clogp_max", "qed_min", "pains", "brenk",
                       "tpsa_max", "hbd_max", "hba_max", "rotatable_bonds_max"):
                not_evaluated.append(
                    f"{key} (small-molecule rule; does not apply to peptides)")

        return GateResult(passed=not failures, failures=tuple(failures),
                          values=values, not_evaluated=tuple(not_evaluated))

    def domain_distance(self, entity: Entity,
                        training: Iterable[Entity]) -> DomainResult:
        """Normalised edit distance to the nearest known OT/AVP-family peptide."""
        spec = entity.properties.get("spec")
        if not isinstance(spec, PeptideSpec):
            return DomainResult(None, None, None, "sequence_edit_distance",
                                "no sequence to compare")
        refs = [t.properties.get("spec") for t in training]
        refs = [r for r in refs if isinstance(r, PeptideSpec)]
        if not refs:
            return DomainResult(None, None, None, "sequence_edit_distance",
                                "no sequence-bearing training peptides")
        best = min(self.edit_distance(spec.residues, r.residues) /
                   max(len(spec.residues), len(r.residues)) for r in refs)
        similarity = 1.0 - best
        # One substitution in a nonapeptide is ~0.11; three is ~0.33. Atosiban is
        # four changes from oxytocin and is a licensed drug, so the floor is set
        # at four-ish rather than at "almost identical".
        floor = 0.55
        return DomainResult(
            distance=float(similarity), in_domain=bool(similarity >= floor),
            threshold=floor, metric="sequence_identity_to_nearest_known",
            detail=(f"identity {similarity:.3f} to nearest known OT/AVP-family "
                    f"peptide; floor {floor:.2f} (~4 substitutions in a nonapeptide, "
                    f"the atosiban distance)"))

    def cost_proxy(self, entity: Entity) -> CostProxy:
        units = entity.properties.get("spps_cost_units")
        if units is None:
            return CostProxy(None, "spps", "no sequence")
        return CostProxy(units=float(units), basis="spps_cost_units",
                         detail="sum of per-residue coupling cost plus bridge "
                                "chemistry; relative units, not currency")

    # -- proxies ----------------------------------------------------------
    def protease_sites(self, spec: PeptideSpec) -> list[str]:
        seq = "".join(r if len(r) == 1 else "X" for r in spec.residues)
        hits: list[str] = []
        for pattern, label in PROTEASE_MOTIFS:
            for m in re.finditer(pattern, seq):
                hits.append(f"{label} @{m.start() + 1}")
        return hits

    def free_cysteine(self, spec: PeptideSpec) -> int:
        n_cys = sum(1 for r in spec.residues if r == "C")
        bridged = 2 if spec.bridge == "disulfide" else 0
        return max(0, n_cys - bridged)

    def aggregation_proxy(self, natural_seq: str) -> float:
        """Fraction of residues that are strongly hydrophobic or beta-prone.

        A coarse transparent proxy, reported as one. Real aggregation needs
        measurement; this only flags a sequence that has drifted toward a
        composition known to be trouble.
        """
        if not natural_seq:
            return 0.0
        prone = set("FILVWYMAC")
        return round(sum(1 for c in natural_seq if c in prone) / len(natural_seq), 3)

    def stability_proxy(self, spec: PeptideSpec) -> float:
        """Ambient-stability proxy in [0, 1]. A PROXY, never a shelf life."""
        bridge = BRIDGES.get(spec.bridge, BRIDGES["none"])["stability"]
        sites = len(self.protease_sites(spec))
        protease_term = 1.0 / (1.0 + 0.25 * sites)
        cys_term = 0.8 if self.free_cysteine(spec) else 1.0
        amide_term = 1.0 if spec.c_terminal_amide else 0.9
        return round(float(bridge * protease_term * cys_term * amide_term), 3)

    def spps_cost(self, spec: PeptideSpec) -> float:
        total = sum(RESIDUES.get(r, {"cost": 2.0})["cost"] for r in spec.residues)
        total += BRIDGES.get(spec.bridge, BRIDGES["none"])["cost"]
        if spec.c_terminal_amide:
            total += 0.5
        if spec.n_terminal_mod != "none":
            total += 1.0
        return round(float(total), 2)

    def mw_estimate(self, spec: PeptideSpec) -> float:
        """Rough residue-mass sum. Labelled an estimate because it is one."""
        masses = {
            "A": 71.08, "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.14,
            "Q": 128.13, "E": 129.12, "G": 57.05, "H": 137.14, "I": 113.16,
            "L": 113.16, "K": 128.17, "M": 131.19, "F": 147.18, "P": 97.12,
            "S": 87.08, "T": 101.10, "W": 186.21, "Y": 163.18, "V": 99.13,
            "Orn": 114.15, "d-Tyr": 163.18, "d-Trp": 186.21,
            "Tyr(OEt)": 191.23, "Tyr(OMe)": 177.20, "Hgl": 142.16,
            "Abu": 85.11, "Mpa": 88.13,
        }
        total = sum(masses.get(r, 110.0) for r in spec.residues) + 18.02
        if spec.c_terminal_amide:
            total += -0.98
        if spec.bridge == "disulfide":
            total += -2.02
        return round(float(total), 2)

    @staticmethod
    def edit_distance(a: tuple[str, ...], b: tuple[str, ...]) -> int:
        prev = list(range(len(b) + 1))
        for i, x in enumerate(a, 1):
            cur = [i]
            for j, y in enumerate(b, 1):
                cur.append(min(prev[j] + 1, cur[j - 1] + 1,
                               prev[j - 1] + (x != y)))
            prev = cur
        return prev[-1]
