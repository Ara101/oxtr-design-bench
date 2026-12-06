#!/usr/bin/env python
"""
leak_check.py -- refuse to let private material reach this repo, except what is
deliberately released.

This repo is a clean-room rebuild. The project it draws its lessons from holds
candidate structures in its results, its data and its git history. Nothing from
that side may appear here, in the working tree OR in any commit this repo has
ever made -- unless a path is named in the release allow-list.

WHAT IT SCANS
    1. every tracked and untracked file in the working tree
    2. `git log -p --all` -- the full patch text of every commit on every ref,
       because a file deleted in a later commit is still in the history

THREE CLASSES OF FORBIDDEN CONTENT, AND THEY ARE NOT EQUIVALENT

    MOLECULES            canonical SMILES and InChIKeys of GENERATED molecules,
                         read from a deny-list that lives OUTSIDE this repo
    SHORTLIST_IDENTIFIERS  rank01..rank50, top50_candidates, ranked_candidates_
    PRIVATE_INFRA        usernames, cluster paths, private job names

The distinction is the point. Releasing a shortlist means releasing molecules and
the identifiers that cite them. It NEVER means releasing a cluster path or a
username, and it never means releasing a file nobody signed off on.

THE RELEASE ALLOW-LIST
    `data/shortlist/RELEASED.txt` names repo-relative paths whose private content
    is deliberately released, under a sign-off recorded in that file. A listed
    path is exempt from the MOLECULE deny-list and from SHORTLIST_IDENTIFIERS --
    and from NOTHING ELSE. PRIVATE_INFRA and the forbidden extensions still
    apply inside a released file.

    Absent or empty allow-list means the strict default: nothing is released.

    Publication is irreversible. A structure pushed to a public git history
    cannot be withdrawn, so the allow-list is deliberately explicit, per-path,
    and refuses directories and globs.

THE DENY-LIST IS BUILT FROM GENERATED MOLECULES ONLY
    Public OXTR ligands legitimately appear on both sides: the control set here
    and the training data there are the same public Papyrus/ChEMBL compounds. A
    deny-list built from every molecule in the source repo would therefore block
    this repo's own controls. The builder subtracts the public set.

USAGE
    python tools/leak_check.py --denylist /path/outside/repo/oxtr_denylist.txt
    python tools/leak_check.py --denylist ... --deep        # before every push
    python tools/leak_check.py --denylist ... --no-history  # tree only, faster

Exit codes: 0 clean, 1 hit found, 2 could not run the check.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Identifiers that cite a specific shortlist member. Releasing a shortlist means
# releasing these; they are exempt inside an allow-listed path and nowhere else.
SHORTLIST_IDENTIFIERS: tuple[str, ...] = (
    *(f"rank{i:02d}" for i in range(1, 51)),
    "top50_candidates",
    "ranked_candidates_",
)

# Private infrastructure. NEVER releasable, allow-list or not: a cluster path or
# a username is not science and publishing one serves no one.
PRIVATE_INFRA: tuple[str, ...] = (
    "ltukei",
    "/gscratch",
    "klone",
    "ara1o1",
    "fold_oxytocin",
)

# Strings that are PUBLIC on purpose and happen to contain a forbidden substring.
# The PRIVATE_INFRA match is deliberately loose -- it catches a username however it
# is embedded -- and that looseness has exactly one cost: a public string can
# collide with a private one. Each entry below is an exact string, published
# deliberately, recorded beside the collision it resolves. A blanket word-boundary
# rule is NOT the fix: '/gscratch/ltukei' and 'ltukei@' must both still trip.
#
#   linkedin.com/in/kltukei  contains  'ltukei'  (the cluster username)
PUBLIC_EXCEPTIONS: tuple[str, ...] = (
    "https://www.linkedin.com/in/kltukei/",
)


def _strip_public_exceptions(text: str) -> str:
    """Blank out known-public strings before the forbidden-substring scan."""
    for ok in PUBLIC_EXCEPTIONS:
        if ok in text:
            text = text.replace(ok, " " * len(ok))
    return text


# Extensions that carry coordinates, trained weights or office documents. None
# belong in this repo, inside a released path or out of it.
FORBIDDEN_EXTENSIONS: tuple[str, ...] = (
    ".cif", ".mlp", ".pkl", ".pptx", ".docx",
)

ALLOWLIST_PATH = "data/shortlist/RELEASED.txt"

# This file necessarily names the things it forbids, and the README and notice
# explain the policy. They may contain the literals; nothing else may.
SELF_EXEMPT = {
    "tools/leak_check.py",
    "tools/build_denylist.py",
}

SKIP_DIR_PARTS = {".git", "__pycache__", ".pytest_cache", "node_modules",
                  ".ruff_cache", ".venv", "venv", "build", "dist"}

TEXT_SUFFIXES = {
    ".py", ".md", ".txt", ".yaml", ".yml", ".json", ".toml", ".cfg", ".ini",
    ".csv", ".tsv", ".sh", ".sbatch", ".smi", ".rst", ".gitignore",
    ".gitattributes", "",
}

_SMILES_TOKEN = re.compile(r"[A-Za-z0-9@+\-\[\]()=#$%:/\\.*]{8,}")
_INCHIKEY = re.compile(r"\b[A-Z]{14}-[A-Z]{10}-[A-Z]\b")


class Hit:
    __slots__ = ("where", "what", "detail")

    def __init__(self, where: str, what: str, detail: str = ""):
        self.where, self.what, self.detail = where, what, detail

    def __str__(self) -> str:
        d = f"  [{self.detail}]" if self.detail else ""
        return f"{self.where}: {self.what}{d}"


# ---------------------------------------------------------------------------
def load_denylist(path: Path) -> tuple[set[str], set[str], str]:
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


def _known_to_history(root: Path, rel: str) -> bool:
    """True if git has ever tracked this path. Used to accept an allow-list
    entry for a released file that has since been moved: the old path is still
    what the history holds, and the history scan matches on path."""
    try:
        out = subprocess.run(
            ["git", "-C", str(root), "log", "--all", "--oneline", "-1", "--", rel],
            capture_output=True, text=True, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return out.returncode == 0 and bool(out.stdout.strip())


def load_allowlist(root: Path) -> tuple[set[str], list[str], list[str]]:
    """Read the release allow-list.

    Returns (released paths, sign-off lines, problems). A malformed entry is a
    PROBLEM and not a silent pass: a directory or a glob is refused, because an
    allow-list that can match a file nobody looked at is not a sign-off.
    """
    path = root / ALLOWLIST_PATH
    if not path.is_file():
        return set(), [], []
    released: set[str] = set()
    signoff: list[str] = []
    problems: list[str] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith("#"):
            signoff.append(s.lstrip("# ").rstrip())
            continue
        if any(ch in s for ch in "*?["):
            problems.append(f"glob patterns are refused: {s!r}")
            continue
        if s.endswith("/"):
            problems.append(f"directories are refused, name each file: {s!r}")
            continue
        p = (root / s)
        if p.is_dir():
            problems.append(f"{s!r} is a directory; name each file")
            continue
        if not p.is_file():
            # A released file that has since been renamed or moved still sits
            # at its old path in every commit made before the move, and the
            # history scan matches on path. So a listed path that no longer
            # exists is only a problem if git has never seen it either.
            if _known_to_history(root, s):
                released.add(s)
                continue
            problems.append(f"{s!r} is listed as released but does not exist, "
                            f"and git has no record of it")
            continue
        released.add(s)

    # The allow-list is itself released, because it has to name the identifiers
    # it exempts in order to describe the release. It is exempt from the
    # molecule deny-list and the shortlist identifiers like any released path,
    # and -- like every released path -- still subject to PRIVATE_INFRA and the
    # forbidden extensions. A cluster path inside the allow-list still fails.
    released.add(ALLOWLIST_PATH)
    return released, signoff, problems


def git_ignored(root: Path, paths: list[str]) -> set[str]:
    """Which of these repo-relative paths git ignores.

    An ignored file cannot reach a commit, so it cannot be published and is not
    what this check is protecting. One batched call rather than one per file.
    """
    if not paths:
        return set()
    # NUL-separated, in BYTES, both directions. In text mode on Windows the
    # newlines written to git's stdin become CRLF, so git receives every path
    # with a trailing carriage return, decides the name contains an unusual
    # character, and quotes it in the reply -- `"out/x.json\r"` instead of
    # `out/x.json`. Nothing then matches, every ignored file is scanned anyway,
    # and the only symptom is a pile of hits that look real. -z avoids the
    # translation and the quoting together.
    try:
        proc = subprocess.run(
            ["git", "-C", str(root), "check-ignore", "-z", "--stdin"],
            input=b"\0".join(p.encode("utf-8") for p in paths),
            capture_output=True, timeout=120)
    except Exception:
        return set()
    # check-ignore exits 0 when something matched, 1 when nothing did; both are
    # normal. Any other code means it could not answer, so assume nothing is
    # ignored and scan everything -- failing conservative.
    if proc.returncode not in (0, 1):
        return set()
    return {chunk.decode("utf-8", errors="replace").replace("\\", "/")
            for chunk in proc.stdout.split(b"\0") if chunk}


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


def scan_text(label: str, text: str, smiles: set[str], keys: set[str],
              self_exempt: bool = False, released: bool = False,
              deep: bool = False) -> list[Hit]:
    """Scan one blob of text.

    ``released`` exempts the molecule deny-list and the shortlist identifiers.
    It does NOT exempt PRIVATE_INFRA. ``self_exempt`` additionally exempts
    PRIVATE_INFRA, and is only for the two tools that must name what they
    forbid.

    MATCHING IS LINEAR IN THE TEXT, NOT IN THE DENY-LIST. With 25,000 denied
    molecules and thousands of added lines of history, testing containment of
    every entry against every line does not finish. The text is split into
    SMILES-shaped tokens and intersected with the deny-list as a hash set. That
    catches a SMILES anywhere it is delimited -- a CSV field, a JSON value, a
    code literal, a word in prose. ``deep=True`` adds the full substring scan,
    which also catches one concatenated into a longer unbroken string.
    """
    hits: list[Hit] = []
    lowered = _strip_public_exceptions(text).lower()

    if not self_exempt:
        for frag in PRIVATE_INFRA:
            if frag.lower() in lowered:
                hits.append(Hit(label, f"PRIVATE_INFRA {frag!r}",
                                "never releasable" if released else ""))
        if not released:
            for frag in SHORTLIST_IDENTIFIERS:
                if frag.lower() in lowered:
                    hits.append(Hit(label, f"shortlist identifier {frag!r}"))

    if released:
        return hits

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
              released: set[str], deep: bool = False
              ) -> tuple[list[Hit], int, int]:
    hits: list[Hit] = []
    n = 0
    candidates = [p.relative_to(root).as_posix() for p in iter_tree_files(root)]
    ignored = git_ignored(root, candidates)
    for path in iter_tree_files(root):
        rel = path.relative_to(root).as_posix()
        if rel in ignored:
            continue
        if path.suffix.lower() in FORBIDDEN_EXTENSIONS:
            hits.append(Hit(rel, f"forbidden file extension {path.suffix}",
                            "released paths are not exempt from this"
                            if rel in released else ""))
        text = read_text(path)
        if text is None:
            continue
        n += 1
        hits.extend(scan_text(rel, text, smiles, keys,
                              self_exempt=rel in SELF_EXEMPT,
                              released=rel in released, deep=deep))
    return hits, n, len(ignored)


def scan_history(root: Path, smiles: set[str], keys: set[str],
                 released: set[str], deep: bool = False) -> tuple[list[Hit], int]:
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
                              self_exempt=current_file in SELF_EXEMPT,
                              released=current_file in released, deep=deep))
    return hits, n_commits


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--denylist", type=Path, required=True,
                    help="path to the deny-list, which must be OUTSIDE this repo")
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--no-history", action="store_true",
                    help="scan the working tree only (not sufficient to push)")
    ap.add_argument("--deep", action="store_true",
                    help="also run the full substring scan. Slow; run it before "
                         "every push.")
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
    released, signoff, problems = load_allowlist(root)

    print("=" * 78)
    print("LEAK CHECK")
    print("=" * 78)
    print(f"  repo            : {root}")
    print(f"  deny-list       : {deny}  (not in repo)")
    print(f"  entries         : {len(smiles)} SMILES, {len(keys)} InChIKeys")
    print(f"  forbidden text  : {len(SHORTLIST_IDENTIFIERS)} shortlist identifiers, "
          f"{len(PRIVATE_INFRA)} private-infra strings, "
          f"{len(FORBIDDEN_EXTENSIONS)} extensions")
    print(f"  matching        : {'token + deep substring' if args.deep else 'token'}")
    if "public_subtracted" not in header:
        print("  WARNING: the deny-list header does not record a public-set")
        print("           subtraction; rebuild it with tools/build_denylist.py.")

    print()
    if released:
        print(f"  RELEASED PATHS ({len(released)}), exempt from the molecule")
        print(f"  deny-list and shortlist identifiers -- and nothing else:")
        for rel in sorted(released):
            print(f"    {rel}")
        if signoff:
            print("  sign-off recorded in the allow-list:")
            for line in signoff:
                print(f"    {line}")
    else:
        print(f"  RELEASED PATHS: none. Strict default -- no private content is")
        print(f"  releasable. (Allow-list: {ALLOWLIST_PATH})")
    if problems:
        print()
        print("  ALLOW-LIST PROBLEMS -- these entries release nothing:")
        for p in problems:
            print(f"    {p}")
    print()

    tree_hits, n_files, n_ignored = scan_tree(root, smiles, keys, released,
                                              deep=args.deep)
    print(f"  working tree    : {n_files} text files scanned, "
          f"{len(tree_hits)} hit(s)")
    if n_ignored:
        print(f"  skipped         : {n_ignored} git-ignored path(s); they "
              f"cannot reach a commit. The history scan below is what "
              f"guards what is actually published.")

    hist_hits: list[Hit] = []
    if args.no_history:
        print("  git history     : SKIPPED (--no-history). Not sufficient to push.")
    else:
        hist_hits, n_commits = scan_history(root, smiles, keys, released,
                                            deep=args.deep)
        if n_commits == 0:
            print("  git history     : no commits yet")
        else:
            print(f"  git history     : {n_commits} commit(s) scanned, "
                  f"{len(hist_hits)} hit(s)")

    hits = tree_hits + hist_hits
    print()
    if problems:
        print("=" * 78)
        print("FAIL -- the release allow-list is malformed; fix it before pushing.")
        print("=" * 78)
        return 1
    if hits:
        print("=" * 78)
        print(f"FAIL -- {len(hits)} hit(s). Nothing may be pushed until these are gone.")
        print("=" * 78)
        for h in hits[:200]:
            print(f"  {h}")
        if len(hits) > 200:
            print(f"  ... and {len(hits) - 200} more")
        print()
        print("  A hit in the WORKING TREE: delete or rewrite the offending content,")
        print(f"  or -- for a molecule or a shortlist identifier only -- add its path")
        print(f"  to {ALLOWLIST_PATH} under a recorded sign-off.")
        print("  A hit in the HISTORY: the history must be rebuilt. This repo is a")
        print("  clean room -- start a fresh `git init` rather than rewriting.")
        return 1

    print("=" * 78)
    print("PASS -- no private material in the working tree" +
          ("" if args.no_history else " or the history") +
          (f", beyond the {len(released)} released path(s) above." if released
           else "."))
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
