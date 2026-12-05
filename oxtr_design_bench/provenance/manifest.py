"""
Run manifests: every number can name the run that produced it.

THE FAULT THIS EXISTS FOR. A counter-screen run twice gave unrelated results
(r = 0.02), and the shortlist that had been acted on came from a run whose models
were not in the repository. There was no way to tell which of the two runs the
shortlist belonged to, because nothing recorded it.

So: every run writes a ``run_manifest.json`` holding the code commit, the config
hash, the TPP hash, every dataset hash, every model hash, library versions and
seeds. Every artifact carries the run id. ``verify`` recomputes the hashes and
FAILS on any disagreement.

The run id is derived from the content, not from a timestamp. Two runs with
identical inputs get the same id, which makes "is this reproducible" a
comparison rather than an argument.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

MANIFEST_NAME = "run_manifest.json"
SCHEMA_VERSION = 1

# Libraries whose version changes the numbers. scikit-learn and RDKit are named
# explicitly because a silent minor-version move in either changes predictions
# and fingerprints respectively.
TRACKED_LIBRARIES = ("numpy", "pandas", "scipy", "scikit-learn", "rdkit",
                     "pyyaml", "oxtr-design-bench")


def sha256_file(path: str | Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_obj(obj: Any) -> str:
    return sha256_text(json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                  default=str))


def git_state(root: str | Path | None = None) -> dict[str, Any]:
    """Commit, dirty flag and branch, or an explicit absence.

    A dirty tree is recorded as dirty rather than being treated as the commit.
    A result produced from uncommitted code is not reproducible from that commit
    and the manifest must not imply that it is.
    """
    root = str(root or Path(__file__).resolve().parents[2])

    def run(*args: str) -> str | None:
        try:
            out = subprocess.run(["git", "-C", root, *args], capture_output=True,
                                 text=True, timeout=20)
            return out.stdout.strip() if out.returncode == 0 else None
        except Exception:
            return None

    sha = run("rev-parse", "HEAD")
    if sha is None:
        return {"available": False,
                "note": "not a git repository, or git unavailable; the code that "
                        "produced this run cannot be identified"}
    status = run("status", "--porcelain") or ""
    return {
        "available": True,
        "commit": sha,
        "branch": run("rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(status.strip()),
        "dirty_files": [L[3:] for L in status.splitlines()][:50],
    }


def library_versions() -> dict[str, str | None]:
    from importlib import metadata

    out: dict[str, str | None] = {"python": platform.python_version()}
    for name in TRACKED_LIBRARIES:
        try:
            out[name] = metadata.version(name)
        except Exception:
            out[name] = None
    return out


@dataclass
class Artifact:
    path: str
    sha256: str
    bytes: int
    role: str = ""

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class Manifest:
    run_id: str = ""
    schema_version: int = SCHEMA_VERSION
    created_utc: str = ""
    command: list[str] = field(default_factory=list)
    tpp: dict[str, Any] = field(default_factory=dict)
    modality: str = ""
    config: dict[str, Any] = field(default_factory=dict)
    seeds: dict[str, int] = field(default_factory=dict)
    datasets: list[dict[str, Any]] = field(default_factory=list)
    models: list[dict[str, Any]] = field(default_factory=list)
    tools: dict[str, Any] = field(default_factory=dict)
    code: dict[str, Any] = field(default_factory=dict)
    libraries: dict[str, Any] = field(default_factory=dict)
    environment: dict[str, Any] = field(default_factory=dict)
    outputs: list[dict[str, Any]] = field(default_factory=list)
    checks_not_run: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)

    def fingerprint_inputs(self) -> dict[str, Any]:
        """The inputs the run id is derived from. Outputs are excluded.

        Deliberately excludes created_utc and the outputs: two runs with the same
        inputs must produce the same id, or the id cannot be used to ask whether
        a result is reproducible.
        """
        return {
            "schema_version": self.schema_version,
            "tpp": self.tpp,
            "modality": self.modality,
            "config": self.config,
            "seeds": self.seeds,
            "datasets": self.datasets,
            "models": self.models,
            "tools": self.tools,
            "code": {k: v for k, v in self.code.items() if k != "dirty_files"},
            "libraries": self.libraries,
        }

    def compute_run_id(self) -> str:
        return sha256_obj(self.fingerprint_inputs())[:16]


# ---------------------------------------------------------------------------
class RunRecorder:
    """Builds a manifest while a run happens, then writes it."""

    def __init__(self, out_dir: str | Path, tpp=None, modality: str = "",
                 config: dict[str, Any] | None = None,
                 command: Iterable[str] | None = None,
                 repo_root: str | Path | None = None):
        self.out_dir = Path(out_dir)
        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.m = Manifest(
            created_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            command=list(command) if command is not None else list(sys.argv),
            modality=modality,
            config=dict(config or {}),
            code=git_state(repo_root),
            libraries=library_versions(),
            environment={
                "platform": platform.platform(),
                "machine": platform.machine(),
                # Hostnames and usernames are deliberately NOT recorded: they
                # identify people and machines without making a run any more
                # reproducible.
                "cpu_count": os.cpu_count(),
            },
        )
        if tpp is not None:
            from ..tpp import fingerprint
            self.m.tpp = {
                "name": tpp.name,
                "status": tpp.status,
                "direction": tpp.direction,
                "rediscovery_available": tpp.rediscovery_validation.available,
                "sha256": fingerprint(tpp),
                "path": str(tpp.source_path) if tpp.source_path else None,
            }
            if tpp.source_path:
                self.dataset("target_product_profile", path=tpp.source_path,
                             role="ranking and audit configuration")

    # -- recording --------------------------------------------------------
    def seed(self, name: str, value: int) -> int:
        self.m.seeds[name] = int(value)
        return int(value)

    def dataset(self, name: str, path: str | Path | None = None,
                content: Any = None, role: str = "", **extra: Any) -> None:
        rec: dict[str, Any] = {"name": name, "role": role, **extra}
        if path is not None and Path(path).is_file():
            rec["path"] = str(path)
            rec["sha256"] = sha256_file(path)
            rec["bytes"] = Path(path).stat().st_size
        elif content is not None:
            rec["sha256"] = sha256_obj(content)
            rec["content_hashed"] = True
        else:
            rec["sha256"] = None
            rec["note"] = ("neither a file nor content was supplied, so this "
                           "dataset is unverifiable")
        self.m.datasets.append(rec)

    def model(self, name: str, path: str | Path | None = None,
              spec: Any = None, **extra: Any) -> None:
        rec: dict[str, Any] = {"name": name, **extra}
        if path is not None and Path(path).is_file():
            rec["path"] = str(path)
            rec["sha256"] = sha256_file(path)
        elif spec is not None:
            rec["sha256"] = sha256_obj(spec)
            rec["spec_hashed"] = True
        else:
            rec["sha256"] = None
            rec["note"] = ("no weights or spec hashed. A result from an "
                           "unidentified model cannot be reproduced or audited.")
        self.m.models.append(rec)

    def tool(self, name: str, version: str | None = None,
             path: str | None = None, status: str = "available") -> None:
        self.m.tools[name] = {"version": version, "path": path, "status": status}

    def not_run(self, check: str, why: str = "") -> None:
        """Record a check that did not run. The report prints these."""
        entry = check if not why else f"{check}: {why}"
        if entry not in self.m.checks_not_run:
            self.m.checks_not_run.append(entry)

    def note(self, text: str) -> None:
        self.m.notes.append(text)

    def output(self, path: str | Path, role: str = "") -> dict[str, Any]:
        p = Path(path).resolve()
        try:
            recorded_path = os.path.relpath(p, self.out_dir)
        except ValueError:  # Windows paths on different drives
            recorded_path = str(p)
        rec = {"path": Path(recorded_path).as_posix(), "role": role}
        if p.is_file():
            rec["sha256"] = sha256_file(p)
            rec["bytes"] = p.stat().st_size
        self.m.outputs.append(rec)
        return rec

    # -- finishing --------------------------------------------------------
    @property
    def run_id(self) -> str:
        if not self.m.run_id:
            self.m.run_id = self.m.compute_run_id()
        return self.m.run_id

    def stamp(self, obj: dict[str, Any]) -> dict[str, Any]:
        """Embed the run id in an artifact, so an orphan file names its run."""
        obj = dict(obj)
        obj["run_id"] = self.run_id
        obj["manifest"] = MANIFEST_NAME
        return obj

    def write(self) -> Path:
        self.m.run_id = self.run_id
        if self.m.code.get("dirty"):
            self.note("The working tree was DIRTY when this ran. The recorded "
                      "commit does not describe the code that produced these "
                      "numbers, so this run is not reproducible from it.")
        if any(d.get("sha256") is None for d in self.m.datasets):
            self.note("One or more datasets are unverifiable; `manifest verify` "
                      "cannot confirm this run used the data it claims.")
        path = self.out_dir / MANIFEST_NAME
        path.write_text(json.dumps(self.m.as_dict(), indent=2, default=str) + "\n",
                        encoding="utf-8")
        return path


def load(path: str | Path) -> Manifest:
    p = Path(path)
    if p.is_dir():
        p = p / MANIFEST_NAME
    doc = json.loads(p.read_text(encoding="utf-8"))
    known = {f for f in Manifest.__dataclass_fields__}
    return Manifest(**{k: v for k, v in doc.items() if k in known})
