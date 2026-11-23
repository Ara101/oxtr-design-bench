"""
Derive a search box from a receptor, and say how much to trust it.

Every box carries a CONFIDENCE, because the four ways of finding one are not
equally good and a caller needs to know which it got:

    ligand_centroid     HIGH       a co-crystal ligand's centroid. The pocket was
                                   solved around a molecule; use that molecule.
    fpocket             MEDIUM     a pocket detector's top hit. For apo structures.
    gpcr_heuristic      LOW        the extracellular end of a 7TM bundle, found by
                                   principal axis. A starting point, nothing more.
    centroid_fallback   VERY_LOW   the geometric centre of the protein. Almost
                                   certainly not a pocket.

A box is never silently defaulted. An auto-derived box at LOW or VERY_LOW
confidence must be checked against the receptor before production docking --
audit/alignment.py is what does that check, and it is a gate.
"""
from __future__ import annotations

import argparse
import json
import logging
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

logger = logging.getLogger(__name__)

# HETATM residues that are solvent, ions, cryoprotectants, lipids or caps --
# never the ligand a pocket should be centred on.
NOT_LIGANDS = frozenset({
    "HOH", "WAT", "DOD", "SOL",
    "NA", "CL", "CA", "MG", "ZN", "FE", "MN", "K", "CU", "NI", "CD", "HG",
    "SO4", "PO4", "GOL", "EDO", "PEG", "PG4", "MPD", "DMS", "TRS", "ACT",
    "ACE", "NHE", "NH2", "NMA", "UNK", "UNL",
    "CLR", "OLC", "OLA", "PLM", "MYR", "Y01", "CHS", "LMT", "LDA",
})

DEFAULT_SIZE = 22.0
DEFAULT_PADDING = 4.0
MIN_LIGAND_ATOMS = 6


def parse_pdb(path: Path) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]:
    ca: list[list[float]] = []
    allatom: list[list[float]] = []
    groups: dict[str, list[list[float]]] = {}
    names: dict[str, str] = {}
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            try:
                if line.startswith("ATOM"):
                    xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                    allatom.append(xyz)
                    if line[12:16].strip() == "CA":
                        ca.append(xyz)
                elif line.startswith("HETATM"):
                    resname = line[17:20].strip().upper()
                    if resname in NOT_LIGANDS:
                        continue
                    key = f"{resname}_{line[21]}_{line[22:26].strip()}"
                    groups.setdefault(key, []).append(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])])
                    names[key] = resname
            except (ValueError, IndexError):
                continue
    het = [{"resname": names[k], "key": k, "coords": np.array(v),
            "n_atoms": len(v), "center": np.array(v).mean(axis=0)}
           for k, v in groups.items() if len(v) >= MIN_LIGAND_ATOMS]
    return (np.array(ca) if ca else np.zeros((0, 3)),
            np.array(allatom) if allatom else np.zeros((0, 3)), het)


def _box(center: np.ndarray, size: np.ndarray, method: str, confidence: str,
         detail: str) -> dict[str, Any]:
    return {
        "center_x": round(float(center[0]), 2),
        "center_y": round(float(center[1]), 2),
        "center_z": round(float(center[2]), 2),
        "size_x": round(float(size[0]), 1),
        "size_y": round(float(size[1]), 1),
        "size_z": round(float(size[2]), 1),
        "method": method, "confidence": confidence, "detail": detail,
    }


def from_ligand(het: list[dict[str, Any]], padding: float = DEFAULT_PADDING,
                min_size: float = DEFAULT_SIZE) -> dict[str, Any] | None:
    if not het:
        return None
    best = max(het, key=lambda g: g["n_atoms"])
    extent = best["coords"].max(axis=0) - best["coords"].min(axis=0)
    size = np.maximum(extent + 2 * padding, min_size)
    others = sorted((g for g in het if g is not best),
                    key=lambda g: -g["n_atoms"])[:3]
    detail = (f"centroid of co-crystal ligand {best['resname']} "
              f"({best['n_atoms']} atoms)")
    if others:
        detail += ("; other candidates ignored: "
                   + ", ".join(f"{g['resname']}({g['n_atoms']})" for g in others))
    return _box(best["center"], size, "ligand_centroid", "HIGH", detail)


def from_fpocket(path: Path, padding: float = DEFAULT_PADDING,
                 min_size: float = DEFAULT_SIZE) -> dict[str, Any] | None:
    binary = shutil.which("fpocket")
    if not binary:
        return None
    with tempfile.TemporaryDirectory(prefix="oxtr_fpocket_") as tmp:
        work = Path(tmp) / "receptor.pdb"
        shutil.copy2(path, work)
        try:
            proc = subprocess.run([binary, "-f", str(work)], cwd=tmp,
                                  capture_output=True, text=True, timeout=300)
        except Exception:
            return None
        if proc.returncode != 0:
            logger.warning("fpocket failed: %s", (proc.stderr or "")[:200])
            return None
        pockets = sorted((Path(tmp) / "receptor_out" / "pockets").glob(
            "pocket*_atm.pdb")) if (Path(tmp) / "receptor_out" / "pockets").is_dir() \
            else []
        if not pockets:
            return None
        coords: list[list[float]] = []
        with open(pockets[0], "r", errors="replace") as fh:
            for line in fh:
                if line.startswith(("ATOM", "HETATM")):
                    try:
                        coords.append([float(line[30:38]), float(line[38:46]),
                                       float(line[46:54])])
                    except (ValueError, IndexError):
                        continue
        if not coords:
            return None
        arr = np.array(coords)
        size = np.maximum(arr.max(axis=0) - arr.min(axis=0) + 2 * padding, min_size)
        return _box(arr.mean(axis=0), size, "fpocket", "MEDIUM",
                    f"top-ranked fpocket pocket, {len(coords)} atoms "
                    f"({pockets[0].name})")


def from_gpcr_heuristic(ca: np.ndarray) -> dict[str, Any] | None:
    """The orthosteric site of a 7TM receptor, approximately.

    Finds the principal axis as a stand-in for the membrane normal and shifts
    toward the N-terminal end, which is extracellular in most GPCRs. Every step
    is an approximation, hence LOW.
    """
    if not (200 <= len(ca) <= 600):
        return None
    centroid = ca.mean(axis=0)
    centred = ca - centroid
    _, _, vt = np.linalg.svd(centred, full_matrices=False)
    axis = vt[0]
    n_term = ca[:30].mean(axis=0)
    c_term = ca[-30:].mean(axis=0)
    direction = axis if np.dot(n_term - centroid, axis) > np.dot(
        c_term - centroid, axis) else -axis
    along = centred @ axis
    shift = float(along.max() - along.min()) * 0.20
    return _box(centroid + direction * shift, np.array([24.0, 24.0, 24.0]),
                "gpcr_heuristic", "LOW",
                f"{len(ca)} residues; centroid shifted {shift:.1f} A toward the "
                f"predicted extracellular face. VERIFY against the receptor before "
                f"docking -- audit alignment is the check.")


def from_centroid(ca: np.ndarray) -> dict[str, Any]:
    if len(ca) == 0:
        return _box(np.zeros(3), np.array([30.0, 30.0, 30.0]), "empty",
                    "NONE", "no ATOM records found; check the file")
    return _box(ca.mean(axis=0), np.array([30.0, 30.0, 30.0]),
                "centroid_fallback", "VERY_LOW",
                f"geometric centroid of {len(ca)} CA atoms. This is a last resort "
                f"and is probably not a pocket.")


def predict(path: str | Path, padding: float = DEFAULT_PADDING,
            min_size: float = DEFAULT_SIZE,
            allow_fpocket: bool = True) -> dict[str, Any]:
    """Run the cascade and return the first box that works, with its confidence."""
    p = Path(path)
    ca, _, het = parse_pdb(p)
    for candidate in (
            from_ligand(het, padding, min_size),
            from_fpocket(p, padding, min_size) if allow_fpocket else None,
            from_gpcr_heuristic(ca)):
        if candidate:
            return candidate
    return from_centroid(ca)


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("receptor", type=Path)
    ap.add_argument("-o", "--output", type=Path, required=True)
    ap.add_argument("--padding", type=float, default=DEFAULT_PADDING)
    ap.add_argument("--min-size", type=float, default=DEFAULT_SIZE)
    ap.add_argument("--no-fpocket", action="store_true")
    args = ap.parse_args(argv)

    if not args.receptor.is_file():
        logger.error("receptor not found: %s", args.receptor)
        return 1
    box = predict(args.receptor, args.padding, args.min_size,
                  allow_fpocket=not args.no_fpocket)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(box, indent=2) + "\n", encoding="utf-8")

    print(f"  method     {box['method']}")
    print(f"  confidence {box['confidence']}")
    print(f"  center     ({box['center_x']}, {box['center_y']}, {box['center_z']})")
    print(f"  size       ({box['size_x']}, {box['size_y']}, {box['size_z']})")
    print(f"  detail     {box['detail']}")
    if box["confidence"] in ("LOW", "VERY_LOW", "NONE"):
        print("\n  This box is a starting point, not a result. Run the alignment "
              "audit against it before docking anything.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
