"""
Public bioactivity data, fetched at runtime and never vendored.

WHY AT RUNTIME. The repo owns its own provenance chain: the manifest records the
hash of what was fetched, so a dataset cannot drift from the source it claims to
be, and no third-party dump is redistributed from here.

WHAT THE DATA CANNOT DO, AND WHY THAT SHAPES THE SCHEMA.

pChEMBL values are aggregates. A single ``pchembl_value`` can be the mean of a
pKi, a pKd, an pIC50 and a pEC50 -- a binding constant and a functional potency
averaged into one figure, with mechanism discarded. That is why this module:

    * keeps ``assay_types`` as a column through the whole pipeline;
    * keeps ``activity_class`` / ``mechanism`` when the source carries it;
    * reports what FRACTION of the set carries a usable direction label;
    * never averages across assay types silently.

``direction_label_coverage`` is the number that decides whether an agonist
profile can be benchmarked at all. On the aggregated public set it is close to
zero, which is the finding, not a bug.
"""
from __future__ import annotations

import io
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

import numpy as np

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
USER_AGENT = "oxtr-design-bench/0.1 (public bioactivity fetch)"

# UniProt accessions. The targets are named by accession rather than by ChEMBL
# id so the lookup is verifiable against a stable identifier.
TARGET_ACCESSIONS = {
    "OXTR": "P30559",      # oxytocin receptor
    "V1aR": "P37288",      # vasopressin V1a
    "V1bR": "P47901",      # vasopressin V1b
    "V2R": "P30518",       # vasopressin V2
}

# Assay types that measure binding vs function. Keeping them apart is the whole
# point; a single pActivity column that mixes them has lost the mechanism.
BINDING_TYPES = frozenset({"Ki", "Kd", "IC50"})
FUNCTIONAL_TYPES = frozenset({"EC50", "Potency", "Activity"})

DIRECTION_FROM_ACTION = {
    "AGONIST": "agonist",
    "PARTIAL AGONIST": "agonist",
    "INVERSE AGONIST": "antagonist",
    "ANTAGONIST": "antagonist",
    "BLOCKER": "antagonist",
    "NEGATIVE ALLOSTERIC MODULATOR": "antagonist",
    "POSITIVE ALLOSTERIC MODULATOR": "agonist",
}


@dataclass
class Dataset:
    target: str
    accession: str
    records: list[dict[str, Any]] = field(default_factory=list)
    source: str = ""
    fetched_utc: str = ""
    messages: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.records)

    @property
    def direction_label_coverage(self) -> float | None:
        """Fraction of compounds carrying an agonist/antagonist label.

        The number that decides whether a direction-dependent profile can be
        benchmarked. Reported always, so an agonist claim cannot be made without
        someone seeing it.
        """
        if not self.records:
            return None
        n = sum(1 for r in self.records if r.get("direction"))
        return round(n / len(self.records), 4)

    @property
    def assay_type_mix(self) -> dict[str, int]:
        mix: dict[str, int] = {}
        for r in self.records:
            for t in (r.get("assay_types") or ["unknown"]):
                mix[t] = mix.get(t, 0) + 1
        return dict(sorted(mix.items(), key=lambda kv: -kv[1]))

    def stats(self) -> dict[str, Any]:
        vals = np.array([r["pactivity"] for r in self.records
                         if r.get("pactivity") is not None], dtype=float)
        mixed = sum(1 for r in self.records
                    if len(set(r.get("assay_types") or [])) > 1)
        return {
            "target": self.target,
            "accession": self.accession,
            "source": self.source,
            "fetched_utc": self.fetched_utc,
            "n_compounds": len(self.records),
            "pactivity_median": round(float(np.median(vals)), 3) if vals.size else None,
            "pactivity_range": ([round(float(vals.min()), 3),
                                 round(float(vals.max()), 3)] if vals.size else None),
            "assay_type_mix": self.assay_type_mix,
            "n_compounds_mixing_assay_types": mixed,
            "direction_label_coverage": self.direction_label_coverage,
            "n_with_direction_label": sum(1 for r in self.records
                                          if r.get("direction")),
            "messages": self.messages,
        }

    def to_entities(self, modality) -> list:
        """Represent through a modality, carrying every provenance column."""
        out = []
        for r in self.records:
            rec = {
                "smiles": r.get("smiles"),
                "name": r.get("molecule_chembl_id") or r.get("inchikey"),
                "provenance": f"{self.source}:{self.target}",
                "pactivity": r.get("pactivity"),
                "assay_types": r.get("assay_types"),
                "direction": r.get("direction"),
                "n_measurements": r.get("n_measurements"),
            }
            ent = modality.represent(rec)
            if ent is not None:
                out.append(ent)
        return out

    def activity(self) -> list[float]:
        return [float(r["pactivity"]) for r in self.records
                if r.get("pactivity") is not None]

    def write(self, path: str | Path) -> Path:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(
            {"stats": self.stats(), "records": self.records}, indent=2) + "\n",
            encoding="utf-8")
        return p

    @classmethod
    def read(cls, path: str | Path) -> "Dataset":
        doc = json.loads(Path(path).read_text(encoding="utf-8"))
        st = doc.get("stats", {})
        ds = cls(target=st.get("target", ""), accession=st.get("accession", ""),
                 records=doc.get("records", []), source=st.get("source", ""),
                 fetched_utc=st.get("fetched_utc", ""))
        ds.messages = list(st.get("messages", []))
        return ds


# ---------------------------------------------------------------------------
def _get_json(url: str, timeout: int = 120, retries: int = 3) -> dict[str, Any]:
    last: Exception | None = None
    for attempt in range(retries):
        req = urllib.request.Request(url, headers={
            "User-Agent": USER_AGENT, "Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"request failed after {retries} attempts: {url} ({last})")


def target_ids(accession: str) -> list[str]:
    """ChEMBL target ids for a UniProt accession. Verified, not assumed."""
    url = (f"{CHEMBL}/target.json?target_components__accession={accession}"
           f"&limit=50")
    doc = _get_json(url)
    out = []
    for t in doc.get("targets", []):
        if t.get("target_type") == "SINGLE PROTEIN":
            out.append(t["target_chembl_id"])
    return out


def fetch_activities(target_chembl_ids: Iterable[str], page_size: int = 1000,
                     max_pages: int = 60) -> list[dict[str, Any]]:
    """Every pActivity record for these targets, with assay type retained."""
    rows: list[dict[str, Any]] = []
    for tid in target_chembl_ids:
        url = (f"{CHEMBL}/activity.json?target_chembl_id={tid}"
               f"&pchembl_value__isnull=false&limit={page_size}")
        pages = 0
        while url and pages < max_pages:
            doc = _get_json(url)
            rows.extend(doc.get("activities", []))
            nxt = (doc.get("page_meta") or {}).get("next")
            url = f"https://www.ebi.ac.uk{nxt}" if nxt else None
            pages += 1
    return rows


def fetch_mechanisms(target_chembl_ids: Iterable[str]) -> dict[str, str]:
    """molecule_chembl_id -> direction, from ChEMBL's curated mechanisms.

    The only authoritative direction label in ChEMBL. It covers the small
    minority of compounds with a curated mechanism of action -- typically drugs
    and clinical candidates -- which is precisely why direction coverage over a
    whole screening set is low.
    """
    out: dict[str, str] = {}
    for tid in target_chembl_ids:
        url = f"{CHEMBL}/mechanism.json?target_chembl_id={tid}&limit=1000"
        try:
            doc = _get_json(url)
        except Exception:
            continue
        for m in doc.get("mechanisms", []):
            action = str(m.get("action_type") or "").upper()
            mol = m.get("molecule_chembl_id")
            direction = DIRECTION_FROM_ACTION.get(action)
            if mol and direction:
                out[mol] = direction
    return out


def aggregate(rows: list[dict[str, Any]],
              mechanisms: dict[str, str] | None = None,
              keep_assay_types: Iterable[str] | None = None
              ) -> list[dict[str, Any]]:
    """One record per compound, with the assay types that produced it RETAINED.

    This is the aggregation the public datasets do silently. Doing it here, in
    the open, is what lets the pipeline report that a compound's pActivity is a
    mean over a Ki and an EC50 -- and refuse to call that a direction.
    """
    mechanisms = mechanisms or {}
    keep = frozenset(keep_assay_types) if keep_assay_types else None
    by_mol: dict[str, dict[str, Any]] = {}
    for r in rows:
        mol = r.get("molecule_chembl_id")
        smi = r.get("canonical_smiles")
        pval = r.get("pchembl_value")
        atype = (r.get("standard_type") or "unknown").strip()
        if not mol or not smi or pval is None:
            continue
        if keep is not None and atype not in keep:
            continue
        try:
            p = float(pval)
        except (TypeError, ValueError):
            continue
        rec = by_mol.setdefault(mol, {
            "molecule_chembl_id": mol, "smiles": smi,
            "values": [], "assay_types": [], "assay_type_values": {},
        })
        rec["values"].append(p)
        rec["assay_types"].append(atype)
        rec["assay_type_values"].setdefault(atype, []).append(p)

    out: list[dict[str, Any]] = []
    for mol, rec in by_mol.items():
        vals = np.asarray(rec["values"], dtype=float)
        types = sorted(set(rec["assay_types"]))
        binding = [t for t in types if t in BINDING_TYPES]
        functional = [t for t in types if t in FUNCTIONAL_TYPES]
        out.append({
            "molecule_chembl_id": mol,
            "smiles": rec["smiles"],
            "pactivity": round(float(vals.mean()), 4),
            "pactivity_sd": (round(float(vals.std(ddof=1)), 4)
                             if vals.size > 1 else None),
            "n_measurements": int(vals.size),
            "assay_types": types,
            "per_assay_type_mean": {t: round(float(np.mean(v)), 4)
                                    for t, v in rec["assay_type_values"].items()},
            "mixes_binding_and_functional": bool(binding and functional),
            "direction": mechanisms.get(mol),
        })
    out.sort(key=lambda r: (-r["pactivity"], r["molecule_chembl_id"]))
    return out


def build(target: str = "OXTR", accession: str | None = None,
          cache_dir: str | Path | None = None, refresh: bool = False,
          keep_assay_types: Iterable[str] | None = None) -> Dataset:
    """Fetch, aggregate and describe one target's public bioactivity set."""
    acc = accession or TARGET_ACCESSIONS.get(target)
    if not acc:
        raise ValueError(f"no UniProt accession known for {target!r}; pass one")

    cache = Path(cache_dir) if cache_dir else None
    cached = (cache / f"{target}_{acc}.json") if cache else None
    if cached and cached.is_file() and not refresh:
        ds = Dataset.read(cached)
        ds.messages.append(f"read from cache {cached}")
        return ds

    tids = target_ids(acc)
    if not tids:
        raise RuntimeError(f"no SINGLE PROTEIN ChEMBL target for accession {acc}")

    rows = fetch_activities(tids)
    mechs = fetch_mechanisms(tids)
    records = aggregate(rows, mechs, keep_assay_types)

    ds = Dataset(target=target, accession=acc, records=records,
                 source="ChEMBL", fetched_utc=time.strftime(
                     "%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    ds.messages.append(f"ChEMBL targets {', '.join(tids)}; "
                       f"{len(rows)} activity rows -> {len(records)} compounds")

    cov = ds.direction_label_coverage
    if cov is not None:
        ds.messages.append(
            f"direction label coverage {100 * cov:.1f}% "
            f"({sum(1 for r in records if r.get('direction'))} of {len(records)} "
            f"compounds carry a curated agonist/antagonist mechanism). An "
            f"agonist/antagonist claim can only be made about that subset.")
        if cov < 0.05:
            ds.messages.append(
                "Below 5% coverage there is no usable direction label for this "
                "target. A profile that depends on direction cannot be benchmarked "
                "on this data, and its TPP should declare rediscovery validation "
                "unavailable.")
    mixed = sum(1 for r in records if r.get("mixes_binding_and_functional"))
    if mixed:
        ds.messages.append(
            f"{mixed} compound(s) have their pActivity averaged across BINDING and "
            f"FUNCTIONAL assay types. For those the aggregate is neither an "
            f"affinity nor a potency. Per-assay-type means are retained in "
            f"'per_assay_type_mean' so the mixture can be undone.")

    if cached:
        ds.write(cached)
        ds.messages.append(f"cached to {cached}")
    return ds
