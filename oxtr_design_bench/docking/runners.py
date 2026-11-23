"""
Docking backends, toggleable by config.

The backend is named in the TPP, per modality, and chosen here by registry
lookup. Nothing calls GNINA directly, so adding a complex-prediction backend
later changes this file and no call site.

FOUR BACKENDS, AND TWO OF THEM REFUSE TO PRODUCE A NUMBER.

    none              no docking configured. Returns status 'not_run'.
    gnina             runs GNINA. Calibrated for drug-sized ligands.
    gnina_lowconf     runs GNINA on something it is not calibrated for (a
                      ~1,000 Da cyclic peptide) and labels every score
                      'low_confidence' so no ranking stage can consume it.
    complex_prediction a declared slot for AlphaFold-Multimer / Boltz / Chai.
                      Unimplemented, and it says so rather than silently
                      falling back to GNINA.

WHY 'not_run' IS A FIRST-CLASS RESULT. If a tool is missing, the honest output
is which checks did not run. The alternative -- quietly substituting whatever is
installed -- is how a peptide ends up scored by a function calibrated for
300 Da ligands, with nothing in the output saying so.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from ..modality.base import DockResult

# GNINA prints: mode | affinity | CNN pose score | CNN affinity
_GNINA_ROW = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)")

# Above this mass, Vina-family scoring functions are outside the regime they
# were fitted on. Not a cliff, but the point past which a score needs a label.
PEPTIDE_MASS_THRESHOLD = 900.0


@dataclass
class Backend:
    name: str
    run: Callable[..., DockResult]
    calibrated_up_to_da: float | None
    description: str


# ---------------------------------------------------------------------------
def _which(binary: str) -> str | None:
    return shutil.which(binary) or (binary if os.path.isfile(binary) else None)


def gnina_available(binary: str = "gnina") -> tuple[bool, str]:
    path = _which(binary)
    if not path:
        return False, f"{binary} not on PATH"
    try:
        out = subprocess.run([path, "--version"], capture_output=True, text=True,
                             timeout=60)
        return True, (out.stdout or out.stderr).strip().splitlines()[0][:120]
    except Exception as exc:
        return False, f"{binary} present but would not run ({exc})"


def parse_gnina_log(text: str) -> float | None:
    """Best (most negative) affinity in a GNINA log, or None."""
    best = None
    for line in text.splitlines():
        m = _GNINA_ROW.match(line)
        if not m:
            continue
        aff = float(m.group(2))
        if best is None or aff < best:
            best = aff
    return best


# ---------------------------------------------------------------------------
def run_none(entity, config: dict[str, Any]) -> DockResult:
    reason = str(config.get("reason") or
                 "no docking backend is configured for this modality")
    return DockResult(status="not_run", backend="none", detail=reason)


def run_complex_prediction(entity, config: dict[str, Any]) -> DockResult:
    return DockResult(
        status="not_run", backend="complex_prediction",
        detail=("complex prediction (AlphaFold-Multimer / Boltz / Chai) is a "
                "declared backend slot with no implementation in this repo. It "
                "needs a tool and GPU access; wire it here and nothing else "
                "changes. Reporting 'not run' rather than falling back to a "
                "rigid-receptor score the peptide regime does not support."))


def run_gnina(entity, config: dict[str, Any], low_confidence: bool = False
              ) -> DockResult:
    """Run GNINA against one receptor, over independent-seed conformers.

    Returns the mean and standard deviation across replicates, never a single
    draw: single-conformer docking has a run-to-run spread of the same order as
    the differences a ranking is built on.
    """
    binary = str(config.get("binary", "gnina"))
    ok, version = gnina_available(binary)
    backend = "gnina_lowconf" if low_confidence else "gnina"
    if not ok:
        return DockResult(status="not_run", backend=backend,
                          detail=f"{version}. Docking did not run; no score is "
                                 f"reported for this entity.")

    receptor = config.get("receptor")
    box = config.get("box")
    if not receptor or not Path(str(receptor)).is_file():
        return DockResult(status="not_run", backend=backend,
                          detail=f"receptor file missing: {receptor!r}")
    if not box:
        return DockResult(status="not_run", backend=backend,
                          detail="no search box supplied; refusing to dock into a "
                                 "default box, which is how a run ends up sampling "
                                 "the wrong site")

    replicates = int(config.get("replicates", 5))
    seed = int(config.get("seed", 42))
    exhaustiveness = int(config.get("exhaustiveness", 8))
    cpu = int(config.get("cpu", 4))
    conformer_writer = config.get("conformer_writer")
    if conformer_writer is None:
        return DockResult(
            status="not_run", backend=backend,
            detail="no conformer writer supplied; this runner does not embed 3D "
                   "structures itself, so the caller must provide them")

    scores: list[float] = []
    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="oxtr_dock_") as tmp:
        tmpdir = Path(tmp)
        for k in range(replicates):
            lig = tmpdir / f"lig_r{k + 1}.sdf"
            try:
                written = conformer_writer(entity, lig, seed + k)
            except Exception as exc:
                failures.append(f"conformer {k + 1}: {exc}")
                continue
            if not written or not lig.is_file():
                failures.append(f"conformer {k + 1}: not written")
                continue
            # Force LF: SDF is column-sensitive and a CRLF file corrupts the
            # last field of every atom line, so every dock fails in a way the
            # log does not explain.
            lig.write_bytes(lig.read_bytes().replace(b"\r\n", b"\n"))
            cmd = [binary, "-r", str(receptor), "-l", str(lig),
                   "--center_x", str(box["center_x"]),
                   "--center_y", str(box["center_y"]),
                   "--center_z", str(box["center_z"]),
                   "--size_x", str(box["size_x"]),
                   "--size_y", str(box["size_y"]),
                   "--size_z", str(box["size_z"]),
                   "--exhaustiveness", str(exhaustiveness),
                   "--num_modes", str(int(config.get("num_modes", 9))),
                   "--seed", str(seed + k), "--cpu", str(cpu)]
            if config.get("cnn_scoring"):
                cmd += ["--cnn_scoring", str(config["cnn_scoring"])]
            else:
                cmd += ["--cnn_scoring", "none"]
            if config.get("out_poses"):
                cmd += ["--out", str(Path(config["out_poses"]) /
                                     f"{entity.identifier}_r{k + 1}.sdf.gz")]
            try:
                proc = subprocess.run(cmd, capture_output=True, text=True,
                                      timeout=int(config.get("timeout", 3600)))
            except subprocess.TimeoutExpired:
                failures.append(f"replicate {k + 1}: timed out")
                continue
            aff = parse_gnina_log(proc.stdout + "\n" + proc.stderr)
            if aff is None:
                failures.append(f"replicate {k + 1}: no affinity in output")
                continue
            scores.append(aff)

    if not scores:
        return DockResult(status="failed", backend=backend, n_replicates=0,
                          detail="; ".join(failures[:5]) or "no replicate produced "
                                                            "a score")

    import numpy as np
    arr = np.asarray(scores, dtype=float)
    detail = f"gnina {version}; {len(scores)}/{replicates} replicates"
    if failures:
        detail += f"; {len(failures)} failed"
    if low_confidence:
        detail += ("; LOW CONFIDENCE: this backend is a rigid-receptor "
                   "Vina-family function and is not calibrated for this size "
                   "class. Usable as a flag, never as a ranking term.")
    return DockResult(
        status="low_confidence" if low_confidence else "ok",
        score=round(float(arr.mean()), 3),
        score_sd=round(float(arr.std(ddof=1)), 3) if arr.size > 1 else None,
        n_replicates=int(arr.size), backend=backend, detail=detail)


def run_gnina_lowconf(entity, config: dict[str, Any]) -> DockResult:
    return run_gnina(entity, config, low_confidence=True)


# ---------------------------------------------------------------------------
BACKENDS: dict[str, Backend] = {
    "none": Backend("none", run_none, None,
                    "no docking; reports which checks did not run"),
    "gnina": Backend("gnina", run_gnina, PEPTIDE_MASS_THRESHOLD,
                     "GNINA, rigid receptor; calibrated for drug-sized ligands"),
    "gnina_lowconf": Backend("gnina_lowconf", run_gnina_lowconf, None,
                             "GNINA outside its calibrated range, every score "
                             "labelled low_confidence"),
    "complex_prediction": Backend("complex_prediction", run_complex_prediction, None,
                                  "declared slot for AlphaFold-Multimer/Boltz/Chai; "
                                  "unimplemented"),
}


def available() -> dict[str, dict[str, Any]]:
    """What each backend is and whether its tool is actually present."""
    out: dict[str, dict[str, Any]] = {}
    for name, b in BACKENDS.items():
        rec: dict[str, Any] = {"description": b.description,
                               "calibrated_up_to_da": b.calibrated_up_to_da}
        if name.startswith("gnina"):
            ok, detail = gnina_available()
            rec["tool_present"] = ok
            rec["tool_detail"] = detail
        elif name == "complex_prediction":
            rec["tool_present"] = False
            rec["tool_detail"] = "not implemented in this repo"
        else:
            rec["tool_present"] = True
            rec["tool_detail"] = "nothing to install"
        out[name] = rec
    return out


def run(entity, config: dict[str, Any]) -> DockResult:
    """Dispatch to the configured backend, warning when size exceeds its range."""
    name = str(config.get("backend", "none"))
    backend = BACKENDS.get(name)
    if backend is None:
        return DockResult(
            status="not_run", backend=name,
            detail=f"unknown backend {name!r}; configured backends are "
                   f"{sorted(BACKENDS)}")

    mass = entity.properties.get("mw") or entity.properties.get("mw_estimate")
    if (backend.calibrated_up_to_da is not None and mass is not None
            and float(mass) > backend.calibrated_up_to_da):
        return DockResult(
            status="not_run", backend=name,
            detail=(f"{entity.identifier} is {float(mass):.0f} Da, beyond the "
                    f"{backend.calibrated_up_to_da:.0f} Da range the {name} backend "
                    f"is calibrated for. Refusing to score it with this backend. "
                    f"Use 'gnina_lowconf' to get a flagged score, or a "
                    f"complex-prediction backend for a real one."))
    return backend.run(entity, config)
