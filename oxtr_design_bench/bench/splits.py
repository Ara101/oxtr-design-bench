"""
Splits: hold out whole series, and report how small the folds really are.

A random split over congeneric series measures interpolation within a series,
which is the easy question and not the one that matters. Holding out a whole
Murcko scaffold asks the question that matters: given everything else, would the
method have found THIS series?

THE DATA CEILING THIS MODULE MAKES VISIBLE. The public OXTR small-molecule set is
about 380 compounds across roughly 150 Murcko scaffolds, of which about 100
appear exactly once and only about 10 have ten or more members. So:

    - there are roughly ten usable held-out folds, not hundreds;
    - most scaffolds are singletons and cannot be a fold at all;
    - a single averaged headline number over folds this small is not a
      measurement, it is a summary statistic of ten noisy measurements.

``scaffold_split`` therefore returns per-fold objects carrying their own n, and
the benchmark refuses to average across them into one number. Singletons are
pooled into a named group so they are reported rather than silently dropped.

A FOLD CAN BE SPECIAL. When a receptor structure was solved with a member of one
series, a good score on that series may be structural memorization rather than
generalization. Such folds are marked ``circular`` and are reported separately
and never pooled.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np


@dataclass
class Fold:
    """One held-out group, with everything needed to report it honestly."""

    name: str
    test_idx: tuple[int, ...]
    train_idx: tuple[int, ...]
    scaffold: str = ""
    circular: bool = False
    circular_reason: str = ""
    kind: str = "scaffold"          # scaffold | singleton_pool | analog | random

    @property
    def n_test(self) -> int:
        return len(self.test_idx)

    @property
    def n_train(self) -> int:
        return len(self.train_idx)

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "kind": self.kind, "n_test": self.n_test,
                "n_train": self.n_train, "scaffold": self.scaffold,
                "circular": self.circular, "circular_reason": self.circular_reason}


@dataclass
class SplitReport:
    folds: list[Fold] = field(default_factory=list)
    n_compounds: int = 0
    n_scaffolds: int = 0
    n_singletons: int = 0
    scaffold_sizes: dict[str, int] = field(default_factory=dict)
    min_fold_size: int = 0
    messages: list[str] = field(default_factory=list)

    @property
    def usable_folds(self) -> list[Fold]:
        return [f for f in self.folds if not f.circular]

    @property
    def circular_folds(self) -> list[Fold]:
        return [f for f in self.folds if f.circular]

    def as_dict(self) -> dict[str, Any]:
        top = sorted(self.scaffold_sizes.items(), key=lambda kv: -kv[1])[:10]
        return {
            "n_compounds": self.n_compounds,
            "n_distinct_scaffolds": self.n_scaffolds,
            "n_singleton_scaffolds": self.n_singletons,
            "min_fold_size": self.min_fold_size,
            "n_folds": len(self.folds),
            "n_usable_folds": len(self.usable_folds),
            "n_circular_folds": len(self.circular_folds),
            "largest_scaffold_sizes": [n for _, n in top],
            "share_in_10_largest": (
                round(sum(n for _, n in top) / self.n_compounds, 4)
                if self.n_compounds else None),
            "folds": [f.as_dict() for f in self.folds],
            "messages": self.messages,
        }

    def summary(self) -> str:
        lines = [
            f"  compounds                 {self.n_compounds}",
            f"  distinct Murcko scaffolds {self.n_scaffolds}",
            f"  singleton scaffolds       {self.n_singletons}",
            f"  folds (>= {self.min_fold_size} members)       "
            f"{len(self.folds)}  ({len(self.circular_folds)} circular)",
        ]
        for f in self.folds:
            tag = "  <-- CIRCULAR" if f.circular else ""
            lines.append(f"    {f.name:<28s} n_test={f.n_test:<4d} "
                         f"n_train={f.n_train:<4d}{tag}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# An acyclic molecule has no Bemis-Murcko scaffold: RDKit returns an empty
# structure. That is not a parse failure, and excluding such compounds from
# every fold -- train and test alike -- would silently shrink the dataset. They
# are grouped under this sentinel instead, so they are held out as their own
# series and counted.
ACYCLIC = "(no ring system)"


def murcko_scaffold(smiles: str, generic: bool = False) -> str:
    """Bemis-Murcko scaffold as canonical SMILES.

    Returns '' only when the SMILES will not parse, and ACYCLIC when it parses
    but has no ring system. The caller must distinguish the two: the first is a
    bad record, the second is a legitimate compound class.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold
    RDLogger.DisableLog("rdApp.*")

    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return ""
    try:
        scaf = MurckoScaffold.GetScaffoldForMol(mol)
        if generic:
            scaf = MurckoScaffold.MakeScaffoldGeneric(scaf)
        smi = Chem.MolToSmiles(scaf)
        return smi if smi else ACYCLIC
    except Exception:
        return ""


def scaffold_split(smiles: Sequence[str],
                   min_fold_size: int = 10,
                   circular_reference: dict[str, str] | None = None,
                   circular_tanimoto: float = 0.50,
                   pool_singletons: bool = True,
                   generic: bool = False) -> SplitReport:
    """Hold out whole Murcko scaffolds.

    ``circular_reference`` maps a label to a reference SMILES -- typically a
    receptor structure's co-crystal ligand. Any fold containing that ligand's
    scaffold, or a member within ``circular_tanimoto`` of it, is marked circular,
    because a good score there may be the pocket recognising the molecule it was
    solved around.
    """
    rep = SplitReport(n_compounds=len(smiles), min_fold_size=min_fold_size)
    by_scaffold: dict[str, list[int]] = defaultdict(list)
    unparseable: list[int] = []
    for i, smi in enumerate(smiles):
        scaf = murcko_scaffold(smi, generic)
        if not scaf:
            unparseable.append(i)
            continue
        by_scaffold[scaf].append(i)

    if unparseable:
        rep.messages.append(
            f"{len(unparseable)} compound(s) could not be parsed and are excluded "
            f"from every fold, train and test alike.")
    n_acyclic = len(by_scaffold.get(ACYCLIC, []))
    if n_acyclic:
        rep.messages.append(
            f"{n_acyclic} compound(s) have no ring system and so no Murcko "
            f"scaffold. They are grouped as one series rather than dropped, but "
            f"'{ACYCLIC}' is a chemically heterogeneous group and a fold built "
            f"from it tests something closer to 'anything acyclic' than a series.")

    rep.n_scaffolds = len(by_scaffold)
    rep.scaffold_sizes = {k: len(v) for k, v in by_scaffold.items()}
    rep.n_singletons = sum(1 for v in by_scaffold.values() if len(v) == 1)

    circ_info = _circular_scaffolds(by_scaffold, smiles, circular_reference,
                                    circular_tanimoto)

    all_idx = set(range(len(smiles))) - set(unparseable)
    big = {k: v for k, v in by_scaffold.items() if len(v) >= min_fold_size}
    ordered = sorted(big.items(), key=lambda kv: (-len(kv[1]), kv[0]))

    for rank, (scaf, idx) in enumerate(ordered, 1):
        label, reason = circ_info.get(scaf, ("", ""))
        rep.folds.append(Fold(
            name=(f"series{rank:02d}" + (f"_{label}" if label else "")),
            test_idx=tuple(sorted(idx)),
            train_idx=tuple(sorted(all_idx - set(idx))),
            scaffold=scaf, circular=bool(label), circular_reason=reason))

    if pool_singletons:
        singles = [i for v in by_scaffold.values() if len(v) == 1 for i in v]
        if len(singles) >= min_fold_size:
            rep.folds.append(Fold(
                name="singleton_pool", kind="singleton_pool",
                test_idx=tuple(sorted(singles)),
                train_idx=tuple(sorted(all_idx - set(singles))),
                scaffold="(various; one compound each)"))
            rep.messages.append(
                f"{len(singles)} singleton-scaffold compounds are pooled into one "
                f"fold. It is the hardest fold by construction -- nothing in the "
                f"training set shares a scaffold with any member -- and it is also "
                f"the most realistic picture of a novel series.")

    if not rep.folds:
        rep.messages.append(
            f"no scaffold has {min_fold_size} members, so no scaffold-held-out fold "
            f"exists. Lower min_fold_size and report the smaller n, or state that "
            f"this dataset cannot support a series-held-out benchmark.")
    if rep.n_compounds and rep.n_singletons / max(rep.n_scaffolds, 1) > 0.5:
        rep.messages.append(
            f"{rep.n_singletons} of {rep.n_scaffolds} scaffolds appear exactly once. "
            f"Most of this dataset is structurally isolated, so per-fold n is small "
            f"and results must be reported per fold, never averaged into one number.")
    if rep.circular_folds:
        for f in rep.circular_folds:
            rep.messages.append(
                f"fold {f.name} is CIRCULAR: {f.circular_reason}. Report it in its own "
                f"section and never pool it with the others.")
    return rep


def _circular_scaffolds(by_scaffold: dict[str, list[int]],
                        smiles: Sequence[str],
                        reference: dict[str, str] | None,
                        cutoff: float) -> dict[str, tuple[str, str]]:
    """Which scaffolds are structurally entangled with a reference ligand."""
    if not reference:
        return {}
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
    refs: dict[str, Any] = {}
    ref_scaffolds: dict[str, str] = {}
    for label, smi in reference.items():
        mol = Chem.MolFromSmiles(str(smi))
        if mol is None:
            continue
        refs[label] = gen.GetFingerprint(mol)
        ref_scaffolds[label] = murcko_scaffold(smi)

    out: dict[str, tuple[str, str]] = {}
    for scaf, idx in by_scaffold.items():
        for label, ref_fp in refs.items():
            if ref_scaffolds.get(label) and scaf == ref_scaffolds[label]:
                out[scaf] = (label,
                             f"shares the Murcko scaffold of {label}, a co-crystal "
                             f"ligand of a receptor structure used for docking")
                break
            best = 0.0
            for i in idx:
                mol = Chem.MolFromSmiles(str(smiles[i]))
                if mol is None:
                    continue
                best = max(best, DataStructs.TanimotoSimilarity(
                    gen.GetFingerprint(mol), ref_fp))
            if best >= cutoff:
                out[scaf] = (label,
                             f"a member sits at Morgan(r=3) Tanimoto {best:.2f} to "
                             f"{label}, a co-crystal ligand of a receptor structure "
                             f"used for docking (cutoff {cutoff:.2f})")
                break
    return out


def leave_one_analog_out(identifiers: Sequence[str],
                         parents: Sequence[str] | None = None
                         ) -> SplitReport:
    """One fold per analog, for peptide SAR where series are tiny.

    Grouped by parent scaffold when parents are given, so analogs of one seed do
    not leak into each other's training sets.
    """
    rep = SplitReport(n_compounds=len(identifiers), min_fold_size=1)
    all_idx = set(range(len(identifiers)))
    if parents is not None and len(parents) == len(identifiers):
        groups: dict[str, list[int]] = defaultdict(list)
        for i, p in enumerate(parents):
            groups[str(p)].append(i)
        rep.n_scaffolds = len(groups)
        for name, idx in sorted(groups.items()):
            rep.folds.append(Fold(
                name=f"analogs_of_{name}", kind="analog",
                test_idx=tuple(sorted(idx)),
                train_idx=tuple(sorted(all_idx - set(idx)))))
        rep.messages.append(
            f"{len(groups)} analog group(s). Analogs of one parent are held out "
            f"together, because leaving out one analog of a parent whose siblings "
            f"remain in training measures almost nothing.")
    else:
        rep.n_scaffolds = len(identifiers)
        rep.n_singletons = len(identifiers)
        for i, name in enumerate(identifiers):
            rep.folds.append(Fold(
                name=f"loo_{name}", kind="analog", test_idx=(i,),
                train_idx=tuple(sorted(all_idx - {i}))))
        rep.messages.append(
            f"{len(identifiers)} leave-one-out folds of n=1 each. A single held-out "
            f"point gives no per-fold interval; only the pooled hit rate across "
            f"folds is interpretable, and it is reported with its binomial interval.")
    if len(identifiers) < 10:
        rep.messages.append(
            f"only {len(identifiers)} analogs. Below about ten points this is a "
            f"demonstration that the split runs, not a measurement of anything.")
    return rep


def random_split(n: int, n_folds: int = 5, seed: int = 42) -> SplitReport:
    """A random split, provided ONLY as the baseline a scaffold split beats.

    Reported beside the scaffold split so the gap between them is visible. A
    random split over congeneric series flatters any method; quoting it alone
    would be the error this whole module exists to avoid.
    """
    rep = SplitReport(n_compounds=n, min_fold_size=max(1, n // n_folds))
    rng = np.random.default_rng(seed)
    order = rng.permutation(n)
    chunks = np.array_split(order, n_folds)
    for k, test in enumerate(chunks, 1):
        test_set = set(int(i) for i in test)
        rep.folds.append(Fold(
            name=f"random{k:02d}", kind="random",
            test_idx=tuple(sorted(test_set)),
            train_idx=tuple(sorted(set(range(n)) - test_set))))
    rep.messages.append(
        "random folds are a BASELINE, not a result: they measure interpolation "
        "within series. Report them only beside the scaffold-held-out numbers.")
    return rep
