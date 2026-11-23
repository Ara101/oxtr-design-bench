"""
Audit check 1: is the search box actually on the pocket, in BOTH receptor states?

THE FAULT THIS CHECKS FOR. Dual-state docking superposes an active and an
inactive receptor and docks both with one search box. That design is right. It
fails silently when the superposition fails: the box stays centred on the
inactive structure's co-crystal ligand, the active receptor sits tens of
angstroms away, and every "active-state" score is then a score against whatever
IS near the box -- in a cryo-EM complex, the G protein. The runs complete, the
numbers look reasonable, and the comparison measures nothing.

Nothing in the output of a docking run reveals this. The only way to know is to
measure the distance from the box centre to the nearest receptor atom in each
state, and to fail hard when it exceeds a threshold. That is this module.

It is also why this is a GATE and not a warning. A receptor-state comparison
built on a misplaced box is not degraded, it is void.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

# Residues stripped so both pockets are apo and the comparison is symmetric.
# Leaving a co-crystal ligand in one state and not the other biases the
# comparison toward the state that still has its ligand.
DEFAULT_STRIP_HET = frozenset({"HOH", "WAT", "DOD", "SOL", "NH2", "ACE", "NME",
                               "PEG", "EDO", "GOL", "CLR", "OLC", "OLA", "Y01",
                               "SO4", "PO4", "DMS", "MPD", "NA", "CL", "MG",
                               "ZN", "K", "CA"})

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


@dataclass
class Box:
    center: np.ndarray
    size: np.ndarray
    source: str = ""

    @classmethod
    def from_dict(cls, d: dict[str, Any], source: str = "") -> "Box":
        return cls(
            center=np.array([float(d["center_x"]), float(d["center_y"]),
                             float(d["center_z"])]),
            size=np.array([float(d["size_x"]), float(d["size_y"]),
                           float(d["size_z"])]),
            source=source or str(d.get("method", "")))

    def to_dict(self) -> dict[str, Any]:
        return {
            "center_x": round(float(self.center[0]), 3),
            "center_y": round(float(self.center[1]), 3),
            "center_z": round(float(self.center[2]), 3),
            "size_x": round(float(self.size[0]), 2),
            "size_y": round(float(self.size[1]), 2),
            "size_z": round(float(self.size[2]), 2),
            "source": self.source,
        }

    def contains(self, xyz: np.ndarray) -> np.ndarray:
        lo, hi = self.center - self.size / 2, self.center + self.size / 2
        return ((xyz >= lo) & (xyz <= hi)).all(axis=1)


@dataclass
class AlignmentReport:
    verdict: str                       # PASS | WARN | FAIL
    threshold: float
    nearest: dict[str, float] = field(default_factory=dict)
    atoms_in_box: dict[str, int] = field(default_factory=dict)
    centroid_separation: float | None = None
    matched_residues: int = 0
    superposition_rmsd: float | None = None
    trimmed_range: tuple[int, int] | None = None
    nearest_non_receptor: dict[str, float] = field(default_factory=dict)
    box: dict[str, Any] = field(default_factory=dict)
    messages: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "check": "box_on_pocket",
            "verdict": self.verdict,
            "threshold_angstrom": self.threshold,
            "nearest_receptor_atom_angstrom": self.nearest,
            "receptor_atoms_in_box": self.atoms_in_box,
            "matched_ca_centroid_separation_angstrom": self.centroid_separation,
            "matched_residues": self.matched_residues,
            "superposition_ca_rmsd_angstrom": self.superposition_rmsd,
            "trimmed_residue_range": list(self.trimmed_range) if self.trimmed_range else None,
            "nearest_non_receptor_chain_angstrom": self.nearest_non_receptor,
            "box": self.box,
            "messages": self.messages,
        }


# ---------------------------------------------------------------------------
def read_pdb(path: str | Path) -> list[str]:
    text = Path(path).read_text(errors="replace")
    return [L for L in text.splitlines() if L.startswith(("ATOM", "HETATM"))]


def coords(lines: list[str]) -> np.ndarray:
    if not lines:
        return np.zeros((0, 3))
    return np.array([[float(L[30:38]), float(L[38:46]), float(L[46:54])]
                     for L in lines])


def set_coords(lines: list[str], xyz: np.ndarray) -> list[str]:
    return [f"{L[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{L[54:]}"
            for L, (x, y, z) in zip(lines, xyz)]


def chains(lines: list[str]) -> set[str]:
    return {L[21] for L in lines}


def ca_map(lines: list[str], chain: str) -> dict[int, tuple[np.ndarray, str]]:
    out: dict[int, tuple[np.ndarray, str]] = {}
    for L in lines:
        if not L.startswith("ATOM") or L[21] != chain:
            continue
        if L[12:16].strip() != "CA":
            continue
        try:
            resi = int(L[22:26])
        except ValueError:
            continue
        out[resi] = (np.array([float(L[30:38]), float(L[38:46]), float(L[46:54])]),
                     L[17:20].strip())
    return out


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotation and translation taking P onto Q."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def nearest_distance(xyz: np.ndarray, point: np.ndarray) -> float:
    if len(xyz) == 0:
        return float("inf")
    return float(np.linalg.norm(xyz - point, axis=1).min())


def largest_het_group(lines: list[str],
                      strip: frozenset[str] = DEFAULT_STRIP_HET
                      ) -> tuple[str, np.ndarray] | None:
    """The biggest non-solvent HETATM group: the co-crystal ligand, usually."""
    groups: dict[str, list[list[float]]] = {}
    names: dict[str, str] = {}
    for L in lines:
        if not L.startswith("HETATM"):
            continue
        resname = L[17:20].strip().upper()
        if resname in strip:
            continue
        key = f"{resname}_{L[21]}_{L[22:26].strip()}"
        groups.setdefault(key, []).append(
            [float(L[30:38]), float(L[38:46]), float(L[46:54])])
        names[key] = resname
    if not groups:
        return None
    key = max(groups, key=lambda k: len(groups[k]))
    if len(groups[key]) < 3:
        return None
    return names[key], np.array(groups[key])


def box_from_cocrystal(lines: list[str], padding: float = 4.0,
                       min_size: float = 22.0) -> Box | None:
    """Derive the box from the inactive structure's co-crystal ligand.

    Derived, not typed in. A hard-coded centre is how a box outlives the
    structure it was measured on.
    """
    found = largest_het_group(lines)
    if found is None:
        return None
    resname, xyz = found
    extent = xyz.max(axis=0) - xyz.min(axis=0)
    size = np.maximum(extent + 2 * padding, min_size)
    return Box(center=xyz.mean(axis=0), size=size,
               source=f"cocrystal_ligand:{resname}({len(xyz)} atoms)")


# ---------------------------------------------------------------------------
def audit_alignment(active_pdb: str | Path,
                    inactive_pdb: str | Path,
                    active_chain: str,
                    inactive_chain: str,
                    box: Box | None = None,
                    threshold: float = 5.0,
                    box_padding: float = 4.0,
                    box_min_size: float = 22.0,
                    rmsd_warn: float = 4.0) -> AlignmentReport:
    """Measure whether one shared box lands on both receptors' pockets.

    Diagnoses the committed state. Does not modify anything -- the repair is
    ``repair_alignment``, which is a separate call so a diagnosis can be
    reported without a silent fix.
    """
    act = read_pdb(active_pdb)
    ina = read_pdb(inactive_pdb)
    msgs: list[str] = []

    if box is None:
        box = box_from_cocrystal(ina, box_padding, box_min_size)
        if box is None:
            return AlignmentReport(
                verdict="FAIL", threshold=threshold,
                messages=["no box given and the inactive structure has no "
                          "co-crystal ligand to derive one from; supply a box "
                          "explicitly or use a structure that has a ligand"])
        msgs.append(f"box derived from the inactive structure's {box.source}")

    act_rec = [L for L in act if L[21] == active_chain]
    ina_rec = [L for L in ina if L[21] == inactive_chain and L.startswith("ATOM")]
    if not act_rec:
        return AlignmentReport(verdict="FAIL", threshold=threshold, box=box.to_dict(),
                               messages=[f"no atoms in active chain {active_chain!r}; "
                                         f"chains present: {sorted(chains(act))}"])
    if not ina_rec:
        return AlignmentReport(verdict="FAIL", threshold=threshold, box=box.to_dict(),
                               messages=[f"no atoms in inactive chain {inactive_chain!r}; "
                                         f"chains present: {sorted(chains(ina))}"])

    rep = AlignmentReport(verdict="PASS", threshold=threshold, box=box.to_dict())
    rep.messages = msgs
    rep.nearest = {
        "active": round(nearest_distance(coords(act_rec), box.center), 2),
        "inactive": round(nearest_distance(coords(ina_rec), box.center), 2),
    }
    rep.atoms_in_box = {
        "active": int(box.contains(coords(act_rec)).sum()),
        "inactive": int(box.contains(coords(ina_rec)).sum()),
    }

    # Every other chain in the active file, so a box sitting on the G protein
    # names the G protein instead of merely reporting a large distance.
    for ch in sorted(chains(act) - {active_chain}):
        sub = [L for L in act if L[21] == ch]
        rep.nearest_non_receptor[ch] = round(
            nearest_distance(coords(sub), box.center), 2)

    A = ca_map(act, active_chain)
    I = ca_map(ina, inactive_chain)
    shared = sorted(r for r in set(A) & set(I) if A[r][1] == I[r][1])
    rep.matched_residues = len(shared)
    if shared:
        P = np.array([A[r][0] for r in shared])
        Q = np.array([I[r][0] for r in shared])
        rep.centroid_separation = round(float(np.linalg.norm(P.mean(0) - Q.mean(0))), 2)
        R, t = kabsch(P, Q)
        rep.superposition_rmsd = round(
            float(np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1).mean())), 2)
        if rep.superposition_rmsd is not None and rep.superposition_rmsd > rmsd_warn:
            rep.messages.append(
                f"superposition CA RMSD {rep.superposition_rmsd:.2f} A exceeds "
                f"{rmsd_warn:.1f} A. The two states do genuinely differ, but check "
                f"that the chains are the same protein before trusting a repair.")
    else:
        rep.messages.append(
            "no CA pairs share a residue number AND residue type between the two "
            "chains, so no superposition can be assessed. Check the chain IDs and "
            "the numbering convention.")

    worst = max(rep.nearest.values())
    if worst > threshold:
        rep.verdict = "FAIL"
        off = [k for k, v in rep.nearest.items() if v > threshold]
        rep.messages.append(
            f"box centre is {worst:.1f} A from the nearest {'/'.join(off)} receptor "
            f"atom (threshold {threshold:.1f} A). Docking in that state did not "
            f"sample the pocket, so its scores measure something else.")
        if rep.nearest_non_receptor:
            closest = min(rep.nearest_non_receptor.items(), key=lambda kv: kv[1])
            if closest[1] < worst:
                rep.messages.append(
                    f"the nearest thing to the box in the active file is chain "
                    f"{closest[0]} at {closest[1]:.1f} A -- that is what those scores "
                    f"were against.")
    elif rep.centroid_separation is not None and rep.centroid_separation > threshold:
        rep.verdict = "WARN"
        rep.messages.append(
            f"both pockets are near the box but the matched-CA centroids are "
            f"{rep.centroid_separation:.1f} A apart, which is more than the "
            f"{threshold:.1f} A threshold. Inspect before pooling the two states.")
    elif min(rep.atoms_in_box.values()) == 0:
        rep.verdict = "FAIL"
        rep.messages.append(
            "a receptor has zero atoms inside the box despite a near centre; the "
            "box is probably too small or sitting in solvent.")

    return rep


def repair_alignment(active_pdb: str | Path,
                     inactive_pdb: str | Path,
                     active_chain: str,
                     inactive_chain: str,
                     out_active: str | Path,
                     out_inactive: str | Path,
                     strip_het: frozenset[str] = DEFAULT_STRIP_HET,
                     strip_cocrystal: bool = True) -> dict[str, Any]:
    """Superpose by Kabsch on matched CAs, trim to the shared range, write both.

    Two decisions here matter and are deliberate:

    * BOTH co-crystal ligands are stripped, so neither pocket keeps an advantage.
    * Both receptors are TRIMMED to the shared residue range. Crystallisation
      constructs carry fusion partners the other structure does not, and an
      untrimmed comparison is between two different constructs. The trim range
      is returned, because a substitution outside it is silently absent from the
      model -- see audit/receptor_checks.py, which asserts exactly that.
    """
    act = read_pdb(active_pdb)
    ina = read_pdb(inactive_pdb)

    A = ca_map(act, active_chain)
    I = ca_map(ina, inactive_chain)
    shared = sorted(r for r in set(A) & set(I) if A[r][1] == I[r][1])
    if len(shared) < 20:
        raise ValueError(
            f"only {len(shared)} matched CA pairs between chain {active_chain} and "
            f"chain {inactive_chain}; refusing to superpose on that. Check chain IDs "
            f"and residue numbering.")
    P = np.array([A[r][0] for r in shared])
    Q = np.array([I[r][0] for r in shared])
    R, t = kabsch(P, Q)
    rmsd = float(np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1).mean()))
    lo, hi = min(shared), max(shared)

    strip = set(strip_het)
    if strip_cocrystal:
        for lines in (act, ina):
            found = largest_het_group(lines)
            if found:
                strip.add(found[0])

    def keep(L: str) -> bool:
        try:
            resi = int(L[22:26])
        except ValueError:
            return False
        if not (lo <= resi <= hi):
            return False
        return not (L.startswith("HETATM") and L[17:20].strip().upper() in strip)

    act_moved = set_coords(act, coords(act) @ R.T + t)
    act_fixed = [L for L in act_moved if L[21] == active_chain and keep(L)]
    ina_fixed = [L for L in ina if L[21] == inactive_chain and keep(L)]

    for path, lines in ((out_active, act_fixed), (out_inactive, ina_fixed)):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text("\n".join(lines) + "\nEND\n", newline="\n")

    return {
        "matched_residues": len(shared),
        "superposition_ca_rmsd_angstrom": round(rmsd, 3),
        "trimmed_residue_range": [lo, hi],
        "stripped_hetero": sorted(strip - set(DEFAULT_STRIP_HET)),
        "atoms_written": {"active": len(act_fixed), "inactive": len(ina_fixed)},
        "out_active": str(out_active),
        "out_inactive": str(out_inactive),
    }
