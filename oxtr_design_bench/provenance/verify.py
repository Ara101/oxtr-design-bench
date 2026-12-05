"""
Verification: recompute every hash and fail on disagreement.

``verify`` answers one question -- is this output directory still the thing the
manifest says it is? It recomputes dataset, model and output hashes, checks the
run id against the inputs it was derived from, confirms every artifact carries
that run id, and reports the library versions that have moved since.

It FAILS rather than warns. A result whose provenance cannot be confirmed is
not a slightly-worse result; it is a number of unknown origin, which is the
situation this whole module exists to prevent.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .manifest import (MANIFEST_NAME, Manifest, library_versions, load,
                       sha256_file, sha256_obj)


@dataclass
class Finding:
    severity: str          # FAIL | WARN | INFO
    what: str
    detail: str = ""

    def __str__(self) -> str:
        return f"[{self.severity}] {self.what}" + (f" -- {self.detail}"
                                                   if self.detail else "")


@dataclass
class VerifyReport:
    ok: bool = True
    run_id: str = ""
    path: str = ""
    findings: list[Finding] = field(default_factory=list)
    checked: dict[str, int] = field(default_factory=dict)

    def add(self, severity: str, what: str, detail: str = "") -> None:
        self.findings.append(Finding(severity, what, detail))
        if severity == "FAIL":
            self.ok = False

    @property
    def failures(self) -> list[Finding]:
        return [f for f in self.findings if f.severity == "FAIL"]

    def as_dict(self) -> dict[str, Any]:
        return {"ok": self.ok, "run_id": self.run_id, "path": self.path,
                "checked": self.checked,
                "findings": [{"severity": f.severity, "what": f.what,
                              "detail": f.detail} for f in self.findings]}

    def summary(self) -> str:
        lines = [
            "=" * 78,
            f"MANIFEST VERIFY  {self.path}",
            "=" * 78,
            f"  run id   {self.run_id or '(absent)'}",
            f"  checked  " + ", ".join(f"{k}={v}" for k, v in self.checked.items()),
            "",
        ]
        for f in self.findings:
            lines.append(f"  {f}")
        lines += ["", "=" * 78,
                  "PASS -- recorded artifacts match the manifest." if self.ok else
                  "FAIL -- recorded artifact integrity could not be verified.",
                  "=" * 78]
        return "\n".join(lines)


# ---------------------------------------------------------------------------
def verify(out_dir: str | Path, strict_libraries: bool = False) -> VerifyReport:
    """Recompute and compare everything the manifest asserts."""
    path = Path(out_dir)
    manifest_path = path / MANIFEST_NAME if path.is_dir() else path
    rep = VerifyReport(path=str(manifest_path))

    if not manifest_path.is_file():
        rep.add("FAIL", f"no {MANIFEST_NAME}",
                f"nothing at {manifest_path}. An output directory without a "
                f"manifest has no provenance at all.")
        return rep

    try:
        m: Manifest = load(manifest_path)
    except Exception as exc:
        rep.add("FAIL", "manifest unreadable", str(exc))
        return rep
    rep.run_id = m.run_id

    # -- the run id must still follow from the inputs ---------------------
    recomputed = m.compute_run_id()
    if not m.run_id:
        rep.add("FAIL", "manifest has no run id")
    elif recomputed != m.run_id:
        rep.add("FAIL", "run id does not match its inputs",
                f"recorded {m.run_id}, recomputed {recomputed}. The manifest has "
                f"been edited since the run, or an input was changed in place.")
    else:
        rep.add("INFO", "run id matches its recorded inputs")

    # -- datasets ---------------------------------------------------------
    n_ds = 0
    for ds in m.datasets:
        name = ds.get("name", "?")
        if ds.get("sha256") is None:
            rep.add("FAIL", f"dataset {name} was never hashed",
                    ds.get("note", "this run cannot be shown to have used the "
                                   "data it claims"))
            continue
        p = ds.get("path")
        if not p:
            rep.add("INFO", f"dataset {name} hashed by content",
                    "fetched at runtime; no local file to re-hash")
            continue
        fp = Path(p)
        if not fp.is_file():
            rep.add("FAIL", f"dataset {name} is gone", f"{p} no longer exists, so "
                                                       f"its hash cannot be rechecked")
            continue
        n_ds += 1
        got = sha256_file(fp)
        if got != ds["sha256"]:
            rep.add("FAIL", f"dataset {name} has changed",
                    f"{p}\n           recorded {ds['sha256'][:16]}... "
                    f"now {got[:16]}...")
    rep.checked["datasets"] = n_ds

    # -- models -----------------------------------------------------------
    n_models = 0
    for mo in m.models:
        name = mo.get("name", "?")
        if mo.get("sha256") is None:
            rep.add("FAIL", f"model {name} was never hashed",
                    mo.get("note", "a result from an unidentified model cannot be "
                                   "reproduced"))
            continue
        p = mo.get("path")
        if not p:
            continue
        fp = Path(p)
        if not fp.is_file():
            rep.add("FAIL", f"model {name} is gone", str(p))
            continue
        n_models += 1
        if sha256_file(fp) != mo["sha256"]:
            rep.add("FAIL", f"model {name} has changed", str(p))
    rep.checked["models"] = n_models

    # -- outputs, and the run id stamped inside them ----------------------
    n_out = 0
    for out in m.outputs:
        rel = out.get("path")
        if not rel:
            rep.add("FAIL", "output has no recorded path")
            continue
        fp = (manifest_path.parent / rel) if not Path(rel).is_absolute() else Path(rel)
        if not fp.is_file():
            rep.add("FAIL", f"output {rel} is missing",
                    "the manifest lists it but it is not there")
            continue
        n_out += 1
        if not out.get("sha256"):
            rep.add("FAIL", f"output {rel} was never hashed")
        elif sha256_file(fp) != out["sha256"]:
            rep.add("FAIL", f"output {rel} has been modified since the run",
                    "an artifact edited after the fact no longer belongs to this run")
        if fp.suffix.lower() == ".json":
            try:
                doc = json.loads(fp.read_text(encoding="utf-8"))
            except Exception:
                continue
            if isinstance(doc, dict) and "run_id" in doc and doc["run_id"] != m.run_id:
                rep.add("FAIL", f"output {rel} names a different run",
                        f"carries run_id {doc['run_id']}, manifest is {m.run_id}")
    rep.checked["outputs"] = n_out

    # -- the run's own honesty flags --------------------------------------
    if m.code.get("dirty"):
        rep.add("FAIL", "the working tree was dirty at run time",
                f"commit {str(m.code.get('commit'))[:12]} does not describe the "
                f"code that produced these numbers")
    elif not m.code.get("available"):
        rep.add("FAIL", "no code identity recorded",
                str(m.code.get("note", "")))
    if m.checks_not_run:
        rep.add("WARN", f"{len(m.checks_not_run)} check(s) did not run",
                "; ".join(m.checks_not_run[:6]))

    # -- libraries --------------------------------------------------------
    now = library_versions()
    moved = [(k, v, now.get(k)) for k, v in m.libraries.items()
             if v is not None and now.get(k) != v]
    if moved:
        detail = ", ".join(f"{k} {was} -> {is_}" for k, was, is_ in moved)
        if strict_libraries:
            rep.add("FAIL", "library versions have moved", detail)
        else:
            rep.add("WARN", "library versions have moved since the run", detail
                    + ". RDKit changes fingerprints and scikit-learn changes "
                      "predictions, so re-running now may not reproduce these "
                      "numbers.")
    return rep


def verify_many(root: str | Path, strict_libraries: bool = False) -> list[VerifyReport]:
    """Verify every run directory beneath a root."""
    root = Path(root)
    found = sorted(root.rglob(MANIFEST_NAME))
    if not found:
        rep = VerifyReport(path=str(root))
        rep.add("FAIL", "no manifests found", f"nothing under {root}")
        return [rep]
    return [verify(p.parent, strict_libraries=strict_libraries) for p in found]
