"""
Adapters: reshape the released shortlist into the audit functions' signatures.

The audit functions already exist and are tested. Nothing here modifies them --
each adapter's only job is to turn a CSV into the exact shape one of them
expects, and to refuse rather than improvise when the data cannot support it.

Why adapters at all: the audit was written to be modality- and project-agnostic,
taking plain mappings of scores. That is what makes it reusable, and it is also
why a project-specific reader has to live somewhere. Here.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

CONTROL_IDS = ("carbetocin", "oxytocin", "atosiban", "vasopressin")


def _read(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing {path}")
    with open(path, newline="", encoding="utf-8") as fh:
        return [{k.strip(): (v if v is not None else "") for k, v in row.items() if k}
                for row in csv.DictReader(fh)]


def _f(value: str | None) -> float | None:
    if value is None or str(value).strip() == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _b(value: str | None) -> bool:
    return str(value).strip().lower() in ("true", "1", "yes")


@dataclass
class Shortlist:
    """The released shortlist, loaded."""

    root: Path
    candidates: list[dict[str, Any]] = field(default_factory=list)
    predicted: dict[str, dict[str, Any]] = field(default_factory=dict)
    replicates: list[dict[str, Any]] = field(default_factory=list)
    controls: list[dict[str, Any]] = field(default_factory=list)
    genotypes: list[dict[str, Any]] = field(default_factory=list)
    train_smiles: list[str] = field(default_factory=list)
    source_files: list[Path] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def ids(self) -> list[str]:
        return [c["candidate_id"] for c in self.candidates]

    @property
    def docked_ids(self) -> list[str]:
        return sorted({r["candidate_id"] for r in self.replicates})

    def candidate(self, cid: str) -> dict[str, Any] | None:
        for c in self.candidates:
            if c["candidate_id"] == cid:
                return c
        return None


def load(root: str | Path) -> Shortlist:
    root = Path(root)
    sl = Shortlist(root=root)

    def read(name: str) -> list[dict[str, str]]:
        path = root / name
        rows = _read(path)
        sl.source_files.append(path)
        return rows

    for row in read("candidates.csv"):
        sl.candidates.append({
            "candidate_id": row["candidate_id"],
            "smiles": row.get("smiles", ""),
            "mw": _f(row.get("mw")), "clogp": _f(row.get("clogp")),
            "tpsa": _f(row.get("tpsa")), "hbd": _f(row.get("hbd")),
            "hba": _f(row.get("hba")),
            "rotatable_bonds": _f(row.get("rotatable_bonds")),
            "qed": _f(row.get("qed")), "sascore": _f(row.get("sascore")),
            "logs": _f(row.get("logs")),
            "pains_pass": _b(row.get("pains_pass")),
            "legacy_final_rank": _f(row.get("legacy_final_rank")),
            "legacy_composite_score": _f(row.get("legacy_composite_score")),
        })

    for row in read("predicted.csv"):
        sl.predicted[row["candidate_id"]] = {
            k: _f(row.get(k)) for k in
            ("pred_affinity", "pred_selectivity_v1ar",
             "pred_selectivity_min_counter", "bias_score",
             "legacy_overall_rl_score", "dock_affinity_active_single",
             "dock_affinity_inactive_single")
        }

    for name, target in (("dualstate_replicates.csv", sl.replicates),
                         ("controls.csv", sl.controls)):
        for row in read(name):
            target.append({"candidate_id": row["candidate_id"],
                           "state": row["state"],
                           "conformer": int(row["conformer"]),
                           "affinity": _f(row.get("affinity"))})

    gpath = root / "genotype.csv"
    if gpath.is_file():
        for row in read(gpath.name):
            sl.genotypes.append({
                "candidate_id": row["candidate_id"],
                "genotype": row["genotype"],
                "model": int(row.get("model") or 0),
                "conformer": int(row.get("conformer") or 1),
                "affinity": _f(row.get("affinity")),
                "is_wildtype_sample": _b(row.get("is_wildtype_sample")),
            })

    tpath = root / "train_oxtr.csv"
    if tpath.is_file():
        sl.train_smiles = [r["smiles"] for r in read(tpath.name) if r.get("smiles")]

    n_missing = len(sl.ids) - len(sl.docked_ids)
    if n_missing > 0:
        sl.notes.append(
            f"{len(sl.docked_ids)} of {len(sl.ids)} candidates have replicate "
            f"docking. The other {n_missing} have no replicate docking in "
            f"this release, so every replicate-based verdict speaks about "
            f"{len(sl.docked_ids)} molecules, not {len(sl.ids)}.")
    return sl


# ---------------------------------------------------------------------------
# audit/replicates.py
# ---------------------------------------------------------------------------
def to_replicate_scores(rows: Iterable[dict[str, Any]]
                        ) -> dict[str, dict[str, list[float | None]]]:
    """-> scores[candidate_id][state] = [per-conformer affinities].

    Conformer order is sorted so the pairing in the paired delta is per
    conformer, which is what removes the conformer as a source of variance.
    """
    tmp: dict[str, dict[str, dict[int, float | None]]] = {}
    for r in rows:
        cid, state, conformer = r["candidate_id"], r["state"], int(r["conformer"])
        values = tmp.setdefault(cid, {}).setdefault(state, {})
        if conformer in values:
            raise ValueError(f"duplicate score for {cid}, {state}, conformer {conformer}")
        values[conformer] = r["affinity"]
    out: dict[str, dict[str, list[float | None]]] = {}
    for cid, states in tmp.items():
        ids = sorted({conformer for values in states.values() for conformer in values})
        out[cid] = {state: [values.get(i) for i in ids]
                    for state, values in states.items()}
    return out


# ---------------------------------------------------------------------------
# audit/null_models.py
# ---------------------------------------------------------------------------
def to_null_inputs(rows: Iterable[dict[str, Any]]
                   ) -> tuple[dict[str, dict[str, float | None]],
                              dict[str, dict[str, dict[str, float | None]]],
                              list[str]]:
    """-> (reference_scores, group_scores, notes).

    The reference is every structure flagged ``is_wildtype_sample``: those models
    differ only by seed, so the spread between them is an effect with no cause
    behind it, which is exactly the null a genotype claim must clear. Conformers
    are averaged within a model, because the model is the unit of the null.

    E339K lands here rather than in the groups: residue 339 is outside the docked
    construct, so those models carry no substitution at all.
    """
    acc: dict[tuple[str, str], list[float]] = {}
    is_wt: dict[str, bool] = {}
    for r in rows:
        if r["affinity"] is None:
            continue
        key = (f"{r['genotype']}_m{r['model']}", r["candidate_id"])
        acc.setdefault(key, []).append(float(r["affinity"]))
        is_wt[f"{r['genotype']}_m{r['model']}"] = bool(r["is_wildtype_sample"])

    reference: dict[str, dict[str, float | None]] = {}
    groups: dict[str, dict[str, dict[str, float | None]]] = {}
    for (struct, cid), vals in acc.items():
        mean = float(np.mean(vals))
        if is_wt.get(struct):
            reference.setdefault(struct, {})[cid] = mean
        else:
            genotype = struct.rsplit("_m", 1)[0]
            groups.setdefault(genotype, {}).setdefault(struct, {})[cid] = mean

    notes = []
    wt_labels = sorted({s.rsplit("_m", 1)[0] for s in reference})
    if len(reference) < 2:
        notes.append(
            f"only {len(reference)} same-sequence structure(s) available, so no "
            f"null can be built and every genotype effect is CONFOUNDED with "
            f"prediction noise.")
    else:
        notes.append(
            f"same-sequence null built from {len(reference)} structures "
            f"({', '.join(wt_labels)}); these differ only by seed, so the spread "
            f"between them is an effect with no cause.")
    return reference, groups, notes


# ---------------------------------------------------------------------------
# audit/size_confound.py
# ---------------------------------------------------------------------------
def to_size_confound_inputs(sl: Shortlist
                            ) -> tuple[list[float], list[float], list[float],
                                       list[str]]:
    """-> (predicted affinity, replicate-mean docking affinity, MW, ids).

    Only candidates with both a prediction and replicate docking. Docking is the
    mean over conformers AND states' active arm, matching what a ranking would
    have consumed.
    """
    dock: dict[str, list[float]] = {}
    for r in sl.replicates:
        if r["affinity"] is not None and r["state"] == "active":
            dock.setdefault(r["candidate_id"], []).append(float(r["affinity"]))

    a, b, size, ids = [], [], [], []
    for c in sl.candidates:
        cid = c["candidate_id"]
        pred = (sl.predicted.get(cid) or {}).get("pred_affinity")
        if pred is None or cid not in dock or c["mw"] is None:
            continue
        a.append(float(pred))
        b.append(float(np.mean(dock[cid])))
        size.append(float(c["mw"]))
        ids.append(cid)
    return a, b, size, ids


# ---------------------------------------------------------------------------
# audit/controls.py
# ---------------------------------------------------------------------------
def to_control_scores(rows: Iterable[dict[str, Any]]
                      ) -> dict[str, dict[str, list[float]]]:
    """-> scores[control_name][state] = [per-conformer affinities].

    Replicate lists, not means: score_controls derives the delta's standard
    deviation from them, and an unreplicated delta cannot be compared with its
    own scatter.
    """
    out: dict[str, dict[str, list[float]]] = {}
    for r in rows:
        if r["affinity"] is None:
            continue
        out.setdefault(r["candidate_id"], {}).setdefault(
            r["state"], []).append(float(r["affinity"]))
    return out
