"""ALTERNATIVE IMPLEMENTATION runner: category rules, soft floor, SAscore-only profile.

This is not the pipeline in this repo. The alternative exists only as
``diff-from-main.patch``: the exact change to main's files (eight edited, two added). This
script copies the repo to a scratch directory, applies the patch there with ``git apply``,
runs a command, and deletes the copy. The working tree is never modified, nothing in
``oxtr_design_bench/``, ``tpps/`` or ``tests/`` imports the alternative, and no copy of any
of main's files is stored in this folder.

    python alternatives/category_rules/run_alt.py check              # is the patch current with the repo?
    python alternatives/category_rules/run_alt.py compare            # the comparison under the alternative
    python alternatives/category_rules/run_alt.py controls           # the 16 named controls under it
    python alternatives/category_rules/run_alt.py test               # main's tests plus the alternative's
    python alternatives/category_rules/run_alt.py scratch            # patched copy, kept; prints its path
    python alternatives/category_rules/run_alt.py save-patch DIR     # rewrite the patch from an edited copy

To change the alternative: ``scratch``, edit files in the printed directory, then
``save-patch <that directory>``, which writes the new difference back to the patch.

Stale-base guard. If main has changed any file the patch edits since the patch was made
(BASE.json records their sha256), applying it would silently undo main's change in the
scratch copy, so the runner refuses unless ``--allow-stale`` is given. To refresh, port
main's change into a ``scratch`` copy by hand, update BASE.json, and ``save-patch``.

The scratch copy has no git state, so a comparison run here writes a manifest that
``oxtr-bench manifest verify`` cannot vouch for. That is expected: this is an exploration
of an alternative, not a reportable run.
"""
from __future__ import annotations

import argparse
import difflib
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = HERE / "BASE.json"
PATCH = HERE / "diff-from-main.patch"
OUT_DEFAULT = ROOT / "out" / "alt_category_rules"

BANNER = ("ALTERNATIVE IMPLEMENTATION (category rules, soft floor, SAscore-only "
          "profile) -- not this repo's pipeline")

PATCH_HEADER = """# ALTERNATIVE IMPLEMENTATION (category rules, soft floor, SAscore-only profile).
# Not this repo's pipeline. This patch is the whole alternative: the exact change to eight
# of main's files (see "patched" in BASE.json) plus two new files. Each file it changes or
# adds starts with a five-line ALTERNATIVE banner, except compare.py, which carries a
# one-line label at the change.
# Apply only to a scratch copy:  python alternatives/category_rules/run_alt.py scratch
# Rewrite from an edited copy:   python alternatives/category_rules/run_alt.py save-patch DIR
#
"""


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def base() -> dict:
    return json.loads(BASE.read_text(encoding="utf-8"))


def stale_files() -> list[str]:
    b = base()
    out = []
    for rel, want in b["patched"].items():
        p = ROOT / rel
        if not p.is_file() or sha256(p) != want:
            out.append(rel)
    for rel in b["adds"]:
        if (ROOT / rel).exists():
            out.append(rel + "  (now exists in the repo; the patch would collide with it)")
    return out


def guard(allow_stale: bool) -> None:
    bad = stale_files()
    if not bad:
        return
    msg = ("The patch is NOT current with this repo. It edits or adds these files, and "
           "they have changed since it was made:\n  - " + "\n  - ".join(bad))
    if allow_stale:
        print("WARNING (--allow-stale):\n" + msg, file=sys.stderr)
        return
    raise SystemExit(msg + "\nRe-base the patch onto the current files, or pass "
                     "--allow-stale to run anyway.")


def save_patch(new_root: Path) -> Path:
    """Write the difference between the repo's files and the same files under new_root."""
    b = base()
    parts = [PATCH_HEADER]
    for rel in list(b["patched"]) + list(b["adds"]):
        existing = rel in b["patched"]
        old = (ROOT / rel).read_text(encoding="utf-8") if existing else ""
        new = (new_root / rel).read_text(encoding="utf-8")
        parts.append("".join(difflib.unified_diff(
            old.splitlines(True), new.splitlines(True),
            fromfile=f"a/{rel}" if existing else "/dev/null", tofile=f"b/{rel}", n=3)))
    PATCH.write_text("\n".join(parts), encoding="utf-8")
    return PATCH


def scratch_copy() -> Path:
    """A copy of the repo with the patch applied. The caller removes ``.parent``."""
    tmp = Path(tempfile.mkdtemp(prefix="oxtr_alt_category_rules_")) / "repo"
    ignore = shutil.ignore_patterns(".git", "out", "__pycache__", ".pytest_cache",
                                    "alternatives", "*.egg-info")
    shutil.copytree(ROOT, tmp, ignore=ignore)
    res = subprocess.run(["git", "apply", "--whitespace=nowarn", str(PATCH)], cwd=tmp,
                         capture_output=True, text=True)
    if res.returncode:
        shutil.rmtree(tmp.parent, ignore_errors=True)
        raise SystemExit("git apply failed on the scratch copy:\n" + res.stderr)
    print(f"[{BANNER}]\n  scratch copy: {tmp}\n", file=sys.stderr)
    return tmp


@contextmanager
def scratch():
    """A patched scratch copy that is deleted afterwards, so it cannot leave the
    git-ignored released-50 table (copied with the rest of the repo) lying in /tmp."""
    tmp = scratch_copy()
    try:
        yield tmp
    finally:
        shutil.rmtree(tmp.parent, ignore_errors=True)


def run(cmd: list[str], cwd: Path) -> int:
    env = dict(os.environ, PYTHONPATH=str(cwd), PYTHONDONTWRITEBYTECODE="1")
    return subprocess.call(cmd, cwd=cwd, env=env)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("command", choices=("check", "compare", "controls", "test",
                                        "scratch", "save-patch"))
    ap.add_argument("dir", nargs="?", help="save-patch: the edited scratch copy")
    ap.add_argument("--out", default=None,
                    help="compare output directory (default: out/alt_category_rules/compare)")
    ap.add_argument("--tpp", default="tpps/labor_induction.yaml",
                    help="profile for `controls` (the patched version, unless it is an absolute path)")
    ap.add_argument("--allow-stale", action="store_true")
    args = ap.parse_args(argv)

    if args.command == "check":
        bad = stale_files()
        if bad:
            print("STALE:\n  - " + "\n  - ".join(bad))
            return 1
        b = base()
        print(f"patch is current: all {len(b['patched'])} edited files match BASE.json, "
              f"and the {len(b['adds'])} added files are still absent from the repo")
        return 0
    guard(args.allow_stale)

    if args.command == "scratch":
        print(scratch_copy())
        return 0
    if args.command == "save-patch":
        if not args.dir:
            raise SystemExit("save-patch needs the edited scratch directory")
        print("wrote", save_patch(Path(args.dir).resolve()))
        return 0
    with scratch() as tmp:
        if args.command == "compare":
            out = Path(args.out) if args.out else OUT_DEFAULT / "compare"
            out.parent.mkdir(parents=True, exist_ok=True)
            return run([sys.executable, "-m", "oxtr_design_bench.cli", "compare",
                        "--out", str(out.resolve())], tmp)
        if args.command == "controls":
            return run([sys.executable, "-m", "oxtr_design_bench.triage.control_check",
                        "--tpp", args.tpp], tmp)
        if args.command == "test":
            return run([sys.executable, "-m", "pytest", "-o", "addopts=", "-p",
                        "no:warnings", "-m", "not network", "-q"], tmp)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
