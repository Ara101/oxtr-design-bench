"""
Small-molecule modality: SMILES in, Morgan fingerprints, RDKit gates.

The applicability-domain threshold here is not an arbitrary similarity cut. It
is the 5th percentile of the TRAINING SET'S OWN leave-one-out nearest-neighbour
similarity, so a query is judged against the density of the data the model was
actually fitted on rather than against a number from a paper about a different
dataset. A query below that floor is less well supported than the training data
itself, and the honest output is an abstention.
"""
from __future__ import annotations

from typing import Any, Iterable

import numpy as np

from .base import (BaseModality, CostProxy, DomainResult, Entity, GateResult)

FP_RADIUS = 3
FP_NBITS = 2048

# Reported alongside the self-calibrated floor so results can be compared with
# the wider literature, never used as the gate.
TC_REFERENCE = 0.30


def _rdkit():
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import (Crippen, Descriptors, QED, rdFingerprintGenerator,
                            rdMolDescriptors)
    RDLogger.DisableLog("rdApp.*")
    return Chem, DataStructs, Descriptors, Crippen, QED, rdMolDescriptors, \
        rdFingerprintGenerator


class SmallMoleculeModality(BaseModality):
    name = "small_molecule"

    def __init__(self, fp_radius: int = FP_RADIUS, fp_nbits: int = FP_NBITS):
        self.fp_radius = fp_radius
        self.fp_nbits = fp_nbits
        self._gen = None
        self._catalog = None
        self._sascore = None
        self.last_dropped = 0

    # -- plumbing ---------------------------------------------------------
    @property
    def generator(self):
        if self._gen is None:
            *_, rdfg = _rdkit()
            self._gen = rdfg.GetMorganGenerator(radius=self.fp_radius,
                                                fpSize=self.fp_nbits)
        return self._gen

    def _mol(self, entity: Entity):
        Chem, *_ = _rdkit()
        if entity.structure is None:
            return None
        return Chem.MolFromSmiles(entity.structure)

    # -- protocol ---------------------------------------------------------
    def represent(self, record: dict[str, Any]) -> Entity | None:
        Chem, _, Descriptors, Crippen, QED, rdMD, _ = _rdkit()
        smi = record.get("smiles") or record.get("SMILES")
        if not smi:
            return None
        mol = Chem.MolFromSmiles(str(smi))
        if mol is None:
            return None
        canonical = Chem.MolToSmiles(mol)
        props = {
            "mw": float(Descriptors.MolWt(mol)),
            "clogp": float(Crippen.MolLogP(mol)),
            "hbd": int(rdMD.CalcNumHBD(mol)),
            "hba": int(rdMD.CalcNumHBA(mol)),
            "tpsa": float(rdMD.CalcTPSA(mol)),
            "rotatable_bonds": int(rdMD.CalcNumRotatableBonds(mol)),
            "heavy_atoms": int(mol.GetNumHeavyAtoms()),
            "rings": int(rdMD.CalcNumRings(mol)),
            "formula": rdMD.CalcMolFormula(mol),
        }
        try:
            props["qed"] = float(QED.qed(mol))
        except Exception:
            props["qed"] = None
        props["sascore"] = self.sascore(mol)
        # Carry through anything the caller already measured, without letting it
        # overwrite a property computed from the structure.
        for k, v in record.items():
            if k.lower() not in ("smiles",) and k not in props:
                props[k] = v
        return Entity(
            identifier=str(record.get("name") or record.get("identifier") or canonical),
            modality=self.name,
            structure=canonical,
            properties=props,
            provenance=str(record.get("provenance", "input")),
        )

    def featurize(self, entities: Iterable[Entity]) -> tuple[np.ndarray, list[int]]:
        """Morgan fingerprints as a dense bit matrix, plus the kept indices.

        Unparseable entities are DROPPED and their indices omitted, never
        imputed as a zero vector -- a zero fingerprint is maximally dissimilar
        to everything and would read as "out of domain" rather than "unknown".
        """
        from rdkit import DataStructs

        rows, kept = [], []
        for i, ent in enumerate(entities):
            mol = self._mol(ent)
            if mol is None:
                continue
            fp = self.generator.GetFingerprint(mol)
            arr = np.zeros((self.fp_nbits,), dtype=np.uint8)
            DataStructs.ConvertToNumpyArray(fp, arr)
            rows.append(arr)
            kept.append(i)
        if not rows:
            return np.zeros((0, self.fp_nbits), dtype=np.uint8), []
        return np.vstack(rows), kept

    def fingerprints(self, entities: Iterable[Entity]) -> tuple[list, list[int]]:
        """RDKit fingerprint objects, for BulkTanimotoSimilarity."""
        fps, kept = [], []
        for i, ent in enumerate(entities):
            mol = self._mol(ent)
            if mol is None:
                continue
            fps.append(self.generator.GetFingerprint(mol))
            kept.append(i)
        return fps, kept

    def propose(self, seed: Entity, n: int, **kwargs: Any) -> list[Entity]:
        """Scaffold-constrained generation, via an external generator.

        Deliberately NOT implemented in this repo. The intended backend is
        DrugEx (MIT-licensed, pinned as an optional dependency, configured by
        the TPP); no weights are vendored here and none are trained here. In
        benchmark mode generation is refused outright, because a benchmark that
        can invent its own held-out actives is not a benchmark.
        """
        raise NotImplementedError(
            "small-molecule propose() requires an external generator. Configure "
            "one in the TPP and install it; this repo vendors no weights. "
            "Generation is refused in benchmark mode by design."
        )

    def gates(self, entity: Entity, spec: dict[str, Any]) -> GateResult:
        mol = self._mol(entity)
        if mol is None:
            return GateResult(passed=False, failures=("unparseable",))

        p = entity.properties
        failures: list[str] = []
        not_evaluated: list[str] = []
        values: dict[str, Any] = {}

        numeric = (
            ("mw_max", "mw", "<="), ("mw_min", "mw", ">="),
            ("clogp_max", "clogp", "<="), ("clogp_min", "clogp", ">="),
            ("hbd_max", "hbd", "<="), ("hba_max", "hba", "<="),
            ("tpsa_max", "tpsa", "<="), ("tpsa_min", "tpsa", ">="),
            ("rotatable_bonds_max", "rotatable_bonds", "<="),
            ("qed_min", "qed", ">="), ("sascore_max", "sascore", "<="),
        )
        for key, prop, op in numeric:
            if key not in spec:
                continue
            limit = float(spec[key])
            got = p.get(prop)
            if got is None:
                not_evaluated.append(f"{key} ({prop} unavailable)")
                continue
            values[prop] = got
            bad = (float(got) > limit) if op == "<=" else (float(got) < limit)
            if bad:
                failures.append(f"{prop}={float(got):.2f} vs {key}={limit:g}")

        for key, families in (("pains", ("PAINS_A", "PAINS_B", "PAINS_C")),
                              ("brenk", ("Brenk",))):
            if spec.get(key) != "reject":
                continue
            alerts = self.structural_alerts(mol, families)
            values[f"{key}_alerts"] = alerts
            if alerts:
                failures.append(f"{key}: {', '.join(alerts[:3])}"
                                + (f" (+{len(alerts) - 3})" if len(alerts) > 3 else ""))

        # require_in_domain and require_direction_label are enforced by the
        # triage stage, which is the only stage holding the training set and the
        # assay labels. Recording them here keeps the TPP's intent visible in
        # the gate report rather than silently ignored.
        for key in ("require_in_domain", "require_direction_label"):
            if spec.get(key):
                not_evaluated.append(f"{key} (enforced at triage)")

        return GateResult(passed=not failures, failures=tuple(failures),
                          values=values, not_evaluated=tuple(not_evaluated))

    def domain_distance(self, entity: Entity,
                        training: Iterable[Entity]) -> DomainResult:
        res = self.domain_distances([entity], training)
        return res[0]

    def domain_distances(self, queries: list[Entity],
                         training: Iterable[Entity]) -> list[DomainResult]:
        """Nearest-neighbour Tanimoto against a self-calibrated floor."""
        from rdkit import DataStructs

        train = list(training)
        train_fps, _ = self.fingerprints(train)
        if not train_fps:
            return [DomainResult(None, None, None, "morgan_tanimoto",
                                 "no parseable training molecules") for _ in queries]

        floor = self.domain_floor(train_fps)
        out: list[DomainResult] = []
        for ent in queries:
            mol = self._mol(ent)
            if mol is None:
                out.append(DomainResult(None, None, floor, "morgan_tanimoto",
                                        "unparseable query"))
                continue
            fp = self.generator.GetFingerprint(mol)
            nn = max(DataStructs.BulkTanimotoSimilarity(fp, train_fps))
            out.append(DomainResult(
                distance=float(nn), in_domain=bool(nn >= floor), threshold=floor,
                metric="morgan_tanimoto",
                detail=(f"nn_tc={nn:.3f} vs self-calibrated floor {floor:.3f} "
                        f"(p5 of training LOO nn); literature reference "
                        f"{TC_REFERENCE:.2f}")))
        return out

    def domain_floor(self, train_fps: list) -> float:
        """5th percentile of the training set's own leave-one-out nn similarity."""
        from rdkit import DataStructs

        if len(train_fps) < 2:
            return 0.0
        self_nn = np.empty(len(train_fps), dtype=float)
        for i, q in enumerate(train_fps):
            sims = DataStructs.BulkTanimotoSimilarity(q, train_fps)
            sims[i] = -1.0          # exclude self, never the whole row
            self_nn[i] = max(sims)
        return float(np.percentile(self_nn, 5))

    def cost_proxy(self, entity: Entity) -> CostProxy:
        sa = entity.properties.get("sascore")
        if sa is None:
            return CostProxy(None, "sascore", "SAScore unavailable")
        return CostProxy(units=float(sa), basis="sascore",
                         detail="RDKit synthetic accessibility, 1 (easy) to 10 (hard)")

    # -- helpers ----------------------------------------------------------
    def structural_alerts(self, mol, families: tuple[str, ...]) -> list[str]:
        """Matched RDKit FilterCatalog entries from the named families."""
        from rdkit.Chem import FilterCatalog
        from rdkit.Chem.FilterCatalog import FilterCatalogParams

        if self._catalog is None:
            self._catalog = {}
        key = families
        if key not in self._catalog:
            params = FilterCatalogParams()
            known = {
                "PAINS_A": FilterCatalogParams.FilterCatalogs.PAINS_A,
                "PAINS_B": FilterCatalogParams.FilterCatalogs.PAINS_B,
                "PAINS_C": FilterCatalogParams.FilterCatalogs.PAINS_C,
                "Brenk": FilterCatalogParams.FilterCatalogs.BRENK,
                "NIH": FilterCatalogParams.FilterCatalogs.NIH,
                "ZINC": FilterCatalogParams.FilterCatalogs.ZINC,
            }
            for fam in families:
                if fam in known:
                    params.AddCatalog(known[fam])
            self._catalog[key] = FilterCatalog.FilterCatalog(params)
        catalog = self._catalog[key]
        return [m.GetDescription() for m in catalog.GetMatches(mol)]

    def sascore(self, mol) -> float | None:
        """RDKit's synthetic accessibility score, if the contrib module is present."""
        if self._sascore is None:
            try:
                import os
                import sys

                from rdkit.Chem import RDConfig
                path = os.path.join(RDConfig.RDContribDir, "SA_Score")
                if path not in sys.path:
                    sys.path.append(path)
                import sascorer  # type: ignore

                self._sascore = sascorer.calculateScore
            except Exception:
                self._sascore = False
        if self._sascore is False:
            return None
        try:
            return float(self._sascore(mol))
        except Exception:
            return None
