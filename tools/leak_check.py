#!/usr/bin/env python
"""
leak_check.py -- refuse to let private material reach this repo.

This repo is a clean-room rebuild. The project it draws its lessons from holds
candidate structures in its results, its data and its git history. Nothing from
that side may appear here, in the working tree OR in any commit this repo has
ever made.

WHAT IT SCANS
    1. every tracked and untracked file in the working tree
    2. `git log -p --all` -- the full patch text of every commit on every ref,
       because a file deleted in a later commit is still in the history

WHAT IT LOOKS FOR
    - canonical SMILES and InChIKeys of GENERATED molecules, read from a
      deny-list that lives OUTSIDE this repo and is never committed
    - shortlist identifiers (rank01..rank50, top50_candidates, ...)
    - private infrastructure strings (usernames, cluster paths)
    - file extensions that carry coordinates, weights or office documents

THE DENY-LIST IS BUILT FROM GENERATED MOLECULES ONLY
    Public OXTR ligands legitimately appear on both sides: the control set here
    and the training data there are the same public Papyrus/ChEMBL compounds. A
    deny-list built from every molecule in the source repo would therefore block
    this repo's own controls. The builder subtracts the public set; this checker
    trusts that subtraction and says so in its output, so a deny-list built the
    wrong way is visible rather than silently over-blocking.

USAGE
    python tools/leak_check.py --denylist /path/outside/repo/oxtr_denylist.txt
    python tools/leak_check.py --denylist ... --no-history     # tree only, faster

Exit codes: 0 clean, 1 hit found, 2 could not run the check.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Literal strings that must never appear. Shortlist identifiers, the private
# cluster's account and path conventions, and the source project's owner handle.
FORBIDDEN_SUBSTRINGS: tuple[str, ...] = (
    *(f"rank{i:02d}" for i in range(1, 51)),
    "top50_candidates",
    "ranked_candidates_",
    "fold_oxytocin",
    "ltukei",
    "/gscratch",
    "klone",
    "ara1o1",
)

# Extensions that carry coordinates, trained weights or office documents. None
# of these belong in this repo; see README, "What this repo does not contain".
FORBIDDEN_EXTENSIONS: tuple[str, ...] = (
    ".cif", ".mlp", ".pkl", ".pptx", ".docx",
)

# This file necessarily names the things it forbids, and the README explains the
# policy. Both are allowed to contain the literals; nothing else is.
SELF_EXEMPT = {
    "tools/leak_check.py",
    "tools/build_denylist.py",
}

# Binary and vendored paths are not scanned for text hits.
SKIP_DIR_PARTS = {".git", "__pycache__", ".pytest_cache", "node_modules",
                  ".ruff_cache", ".venv", "venv", "build", "dist"}

TEXT_SUFFIXES = {
    ".py", ".md", ".txt", ".yaml", ".yml", ".json", ".toml", ".cfg", ".ini",
    ".csv", ".tsv", ".sh", ".sbatch", ".smi", ".rst", ".gitignore",
    ".gitattributes", "",
}


class Hit:
    __slots__ = ("where", "what", "detail")

    def __init__(self, where: str, what: str, detail: str = ""):
        self.where, self.what, self.detail = where, what, detail

    def __str__(self) -> str:
        d = f"  [{self.detail}]" if self.detail else ""
        return f"{self.where}: {self.what}{d}"


# ---------------------------------------------------------------------------
def load_denylist(path: Path) -> tuple[set[str], set[str], str]:
    """Parse the external deny-list into (smiles, inchikeys, header)."""
    if not path.is_file():
        raise SystemExit(
            f"leak_check: deny-list not found at {path}\n"
            f"  Build it first:  python tools/build_denylist.py "
            f"--source <source-repo> --out {path}\n"
            f"  It must live OUTSIDE this repo and must never be committed."
        )
    smiles: set[str] = set()
    keys: set[str] = set()
    header: list[str] = []
    section = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            header.append(s.lstrip("# ").rstrip())
            continue
        if s.startswith("[") and s.endswith("]"):
            section = s[1:-1].lower()
            continue
        if section == "smiles":
            smiles.add(s)
        elif section == "inchikeys":
            keys.add(s)
    if not smiles and not keys:
        raise SystemExit(
            f"leak_check: deny-list at {path} is empty. That is not a pass -- it "
            f"means the builder found nothing. Investigate before committing."
        )
    return smiles, keys, " | ".join(header)


def iter_tree_files(root: Path):
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if SKIP_DIR_PARTS & set(p.relative_to(root).parts):
            continue
        yield p


def read_text(path: Path) -> str | None:
    if path.suffix.lower() not in TEXT_SUFFIXES and path.name not in (
            ".gitignore", ".gitattributes"):
        return None
    try:
        data = path.read_bytes()
    except OSError:
        return None
    if b"\x00" in data[:8192]:
        return None
    return data.decode("utf-8", errors="replace")


# Characters that can appear in a SMILES string. Splitting on everything else
# yields the candidate tokens: a SMILES written as a CSV field, a JSON value, a
# Python literal or a word in prose is a maximal run of these characters.
_SMILES_TOKEN = re.compile(r"[A-Za-z0-9@+\-\[\]()=#$%:/\\.*]{8,}")
_INCHIKEY = re.compile(r"\b[A-Z]{14}-[A-Z]{10}-[A-Z]\b")


def scan_text(label: str, text: str, smiles: set[str], keys: set[str],
              exempt: bool = False, deep: bool = False) -> list[Hit]:
    """Scan one blob of text.

    MATCHING IS LINEAR IN THE TEXT, NOT IN THE DENY-LIST. With 25,000 denied
    molecules and a git history of thousands of added lines, testing containment
    of every entry in every line is hundreds of millions of substring searches
    and does not finish. Instead the text is split into SMILES-shaped tokens and
    intersected with the deny-list as a hash set, which is one pass either way.

    A token scan catches a SMILES anywhere it is delimited -- a CSV field, a JSON
    value, a code literal, a word in prose -- which covers every realistic way a
    structure reaches a file. What it does not catch is a denied SMILES
    concatenated into a longer unbroken string. ``deep=True`` adds the full
    substring scan for that case; it is slow and is meant for the final check
    before a push, not for every run.
    """
    hits: list[Hit] = []

    if not exempt:
        lowered = text.lower()
        for frag in FORBIDDEN_SUBSTRINGS:
            if frag.lower() in lowered:
                hits.append(Hit(label, f"forbidden string {frag!r}"))

    if keys:
        for m in set(_INCHIKEY.findall(text)):
            if m in keys:
                hits.append(Hit(label, "generated-molecule InChIKey", m))

    if smiles:
        for token in set(_SMILES_TOKEN.findall(text)):
            if token in smiles:
                hits.append(Hit(label, "generated-molecule SMILES",
                                token[:40] + ("..." if len(token) > 40 else "")))
        if deep:
            for smi in smiles:
                if len(smi) >= 12 and smi in text:
                    hits.append(Hit(label, "generated-molecule SMILES (deep)",
                                    smi[:40] + ("..." if len(smi) > 40 else "")))
    return hits


def scan_tree(root: Path, smiles: set[str], keys: set[str],
               deep: bool = False) -> tuple[list[Hit], int]:
    hits: list[Hit] = []
    n = 0
    for path in iter_tree_files(root):
        rel = path.relative_to(root).as_posix()
        if path.suffix.lower() in FORBIDDEN_EXTENSIONS:
            hits.append(Hit(rel, f"forbidden file extension {path.suffix}"))
        text = read_text(path)
        if text is None:
            continue
        n += 1
        hits.extend(scan_text(rel, text, smiles, keys,
                              exempt=rel in SELF_EXEMPT, deep=deep))
    return hits, n


def scan_history(root: Path, smiles: set[str], keys: set[str],
                  deep: bool = False) -> tuple[list[Hit], int]:
    """Scan the patch text of every commit on every ref."""
    head = subprocess.run(["git", "-C", str(root), "rev-parse", "--verify", "HEAD"],
                          capture_output=True, text=True)
    if head.returncode != 0:
        return [], 0
    proc = subprocess.run(
        ["git", "-C", str(root), "log", "-p", "--all", "--no-color",
         "--format=commit %H %s"],
        capture_output=True, text=True, errors="replace")
    if proc.returncode != 0:
        return [Hit("git history", "could not read git log -p")], 0

    hits: list[Hit] = []
    commit = "(unknown)"
    current_file = ""
    n_commits = 0
    for line in proc.stdout.splitlines():
        if line.startswith("commit "):
            commit = line.split()[1][:10]
            n_commits += 1
            continue
        if line.startswith("+++ b/"):
            current_file = line[6:]
            if Path(current_file).suffix.lower() in FORBIDDEN_EXTENSIONS:
                hits.append(Hit(f"history {commit}",
                                f"forbidden extension committed: {current_file}"))
            continue
        if not line.startswith("+") or line.startswith("+++"):
            continue
        label = f"history {commit} {current_file}".rstrip()
        hits.extend(scan_text(label, line[1:], smiles, keys,
                              exempt=current_file in SELF_EXEMPT, deep=deep))
    return hits, n_commits


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--denylist", type=Path, required=True,
                    help="path to the deny-list, which must be OUTSIDE this repo")
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--no-history", action="store_true",
                    help="scan the working tree only (faster; not sufficient to push)")
    ap.add_argument("--deep", action="store_true",
                    help="also run the full substring scan, which catches a denied "
                         "SMILES concatenated inside a longer unbroken string. Slow; "
                         "intended for the final check before a push.")
    args = ap.parse_args()

    root = args.root.resolve()
    deny = args.denylist.resolve()
    try:
        deny.relative_to(root)
    except ValueError:
        pass
    else:
        print(f"FAIL: the deny-list is inside the repo ({deny}). Move it out; "
              f"committing it would publish exactly what it protects.")
        return 2

    smiles, keys, header = load_denylist(deny)

    print("=" * 78)
    print("LEAK CHECK")
    print("=" * 78)
    print(f"  repo            : {root}")
    print(f"  deny-list       : {deny}  (not in repo)")
    print(f"  entries         : {len(smiles)} SMILES, {len(keys)} InChIKeys")
    print(f"  forbidden text  : {len(FORBIDDEN_SUBSTRINGS)} substrings, "
          f"{len(FORBIDDEN_EXTENSIONS)} extensions")
    print(f"  matching        : {'token + deep substring' if args.deep else 'token'}")
    if header:
        print(f"  deny-list build : {header}")
    if "public_subtracted" not in header:
        print("  WARNING: the deny-list header does not record a public-set")
        print("           subtraction. If it was built from every molecule in the")
        print("           source repo it will block this repo's own public")
        print("           controls. Rebuild it with tools/build_denylist.py.")
    print()

    tree_hits, n_files = scan_tree(root, smiles, keys, deep=args.deep)
    print(f"  working tree    : {n_files} text files scanned, {len(tree_hits)} hit(s)")

    hist_hits: list[Hit] = []
    if args.no_history:
        print("  git history     : SKIPPED (--no-history). Not sufficient to push.")
    else:
        hist_hits, n_commits = scan_history(root, smiles, keys, deep=args.deep)
        if n_commits == 0:
            print("  git history     : no commits yet")
        else:
            print(f"  git history     : {n_commits} commit(s) scanned, "
                  f"{len(hist_hits)} hit(s)")

    hits = tree_hits + hist_hits
    print()
    if hits:
        print("=" * 78)
        print(f"FAIL -- {len(hits)} hit(s). Nothing may be pushed until these are gone.")
        print("=" * 78)
        for h in hits[:200]:
            print(f"  {h}")
        if len(hits) > 200:
            print(f"  ... and {len(hits) - 200} more")
        print()
        print("  A hit in the WORKING TREE: delete or rewrite the offending content.")
        print("  A hit in the HISTORY: the history must be rebuilt. This repo is a")
        print("  clean room -- start a fresh `git init` rather than rewriting.")
        return 1

    print("=" * 78)
    print("PASS -- no private material in the working tree" +
          ("" if args.no_history else " or the history") + ".")
    print("=" * 78)
    if not args.no_history:
        print("  Delete the deny-list when the port is finished:")
        print(f"    rm {deny}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
