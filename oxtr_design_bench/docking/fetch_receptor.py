"""
Fetch a receptor structure from a public source, at runtime.

No coordinates are committed to this repo. The provenance chain is the manifest's
dataset hash of what was fetched, not a vendored copy -- so a structure cannot
drift from the entry it claims to be, and the repo carries no third-party
coordinate data.

Sources, in priority order:
    1. a local file         --receptor-path
    2. RCSB PDB             --pdb-id 6TPK
    3. AlphaFold DB         --alphafold-uniprot P30559   (or --alphafold-id)
"""
from __future__ import annotations

import argparse
import logging
import re
import shutil
import sys
import urllib.error
import urllib.request
from pathlib import Path

logger = logging.getLogger(__name__)

RCSB_PDB = "https://files.rcsb.org/download/{pdb_id}.pdb"
RCSB_CIF = "https://files.rcsb.org/download/{pdb_id}.cif"
ALPHAFOLD = "https://alphafold.ebi.ac.uk/files/AF-{uniprot}-F1-model_v{version}.pdb"

# A generic client name. The user's identity is never sent to an external service.
USER_AGENT = "oxtr-design-bench/0.1 (structure fetch)"


def download(url: str, dest: Path, label: str = "") -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    logger.info("fetching %s from %s", label or dest.name, url)
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as fh:
        shutil.copyfileobj(resp, fh)
    logger.info("  -> %s (%d bytes)", dest, dest.stat().st_size)


def uniprot_from_rcsb_af_id(rcsb_id: str) -> str | None:
    """AF_AFP30559F1 -> P30559."""
    m = re.match(r"AF_AF([A-Z0-9]+)F\d+$", rcsb_id.strip().upper())
    return m.group(1) if m else None


def fetch_rcsb(pdb_id: str, dest: Path) -> Path:
    pdb_id = pdb_id.strip().upper()
    if pdb_id.startswith("AF_AF"):
        uniprot = uniprot_from_rcsb_af_id(pdb_id)
        if uniprot:
            logger.info("%s is a computed model; fetching from AlphaFold DB", pdb_id)
            return fetch_alphafold(uniprot, dest)
    try:
        download(RCSB_PDB.format(pdb_id=pdb_id), dest, f"RCSB {pdb_id}")
        return dest
    except urllib.error.HTTPError as exc:
        if exc.code != 404:
            raise
    # Large or recent entries are CIF-only. Fetch the CIF and SAY SO rather than
    # pretending a .pdb was produced: the PDB-format parsers in this package
    # would read an empty structure from it.
    cif = dest.with_suffix(".cif")
    download(RCSB_CIF.format(pdb_id=pdb_id), cif, f"RCSB {pdb_id} (CIF)")
    logger.warning(
        "%s has no PDB-format file at RCSB; fetched CIF to %s. The parsers in "
        "this package read PDB format, so convert it before use.", pdb_id, cif)
    return cif


def fetch_alphafold(uniprot: str, dest: Path) -> Path:
    uniprot = uniprot.strip().upper()
    last: Exception | None = None
    for version in (4, 3, 2):
        try:
            download(ALPHAFOLD.format(uniprot=uniprot, version=version), dest,
                     f"AlphaFold v{version} {uniprot}")
            return dest
        except Exception as exc:
            last = exc
            logger.debug("  v%d unavailable", version)
    raise RuntimeError(f"no AlphaFold model for UniProt {uniprot} ({last})")


def validate(path: Path) -> tuple[bool, str]:
    """A structure file must contain coordinates. Report, do not assume."""
    if not path.is_file():
        return False, "file does not exist"
    n_atom = n_het = 0
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("ATOM"):
                n_atom += 1
            elif line.startswith("HETATM"):
                n_het += 1
            elif line.startswith("_atom_site"):
                return True, "mmCIF with an atom_site loop (convert to PDB to use)"
    if n_atom == 0:
        return False, f"no ATOM records ({n_het} HETATM)"
    return True, f"{n_atom} ATOM, {n_het} HETATM records"


def fetch(receptor_path: str | None = None, pdb_id: str | None = None,
          alphafold_id: str | None = None, alphafold_uniprot: str | None = None,
          output: str | Path = "receptor.pdb") -> Path:
    """Resolve one receptor to a local file. Returns the path written."""
    out = Path(output)
    if receptor_path:
        src = Path(receptor_path)
        if not src.is_file():
            raise FileNotFoundError(f"local receptor not found: {src}")
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, out)
        return out
    if pdb_id:
        return fetch_rcsb(pdb_id, out)
    if alphafold_id:
        uniprot = uniprot_from_rcsb_af_id(alphafold_id)
        if not uniprot:
            raise ValueError(f"cannot parse a UniProt accession from "
                             f"{alphafold_id!r}; expected AF_AF<UniProt>F<n>")
        return fetch_alphafold(uniprot, out)
    if alphafold_uniprot:
        return fetch_alphafold(alphafold_uniprot, out)
    raise ValueError("no source given; pass one of receptor_path, pdb_id, "
                     "alphafold_id, alphafold_uniprot")


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--receptor-path")
    ap.add_argument("--pdb-id")
    ap.add_argument("--alphafold-id")
    ap.add_argument("--alphafold-uniprot")
    ap.add_argument("-o", "--output", type=Path, required=True)
    args = ap.parse_args(argv)

    try:
        path = fetch(args.receptor_path, args.pdb_id, args.alphafold_id,
                     args.alphafold_uniprot, args.output)
    except Exception as exc:
        logger.error("%s", exc)
        return 1
    ok, detail = validate(path)
    logger.info("%s: %s", path, detail)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
