"""ALTERNATIVE IMPLEMENTATION runner: category rules, soft floor, SAscore-only profile.

This is not the pipeline in this repo. The alternative lives in ``overlay/`` as whole
files that mirror the repo layout, plus ``edits.json``: a few exact text replacements to
one file (compare.py) that is edited in place rather than copied. This script copies the
repo to a scratch directory, lays the overlay over the copy, applies the edits, and runs a
command there. The working tree is never modified, and nothing in ``oxtr_design_bench/``,
``tpps/`` or ``tests/`` imports the overlay.

    python alternatives/category_rules/run_alt.py check              # is the overlay current with main?
    python alternatives/category_rules/run_alt.py compare            # the comparison under the alternative
    python alternatives/category_rules/run_alt.py controls           # the 16 named controls under it
    python alternatives/category_rules/run_alt.py test               # main's tests plus the alternative's
    python alternatives/category_rules/run_alt.py figure             # two-run three-way figure
    python alternatives/category_rules/run_alt.py patch              # rewrite diff-from-main.patch

Stale-base guard. The overlay replaces seven of main's files wholesale and edits an eighth
in place. If main has changed any of the eight since the overlay was made (BASE.json
records their sha256), applying the overlay would silently undo main's change in the
scratch copy, so the runner refuses unless ``--allow-stale`` is given. To refresh, rebase
the overlay files by hand onto main's current files and update BASE.json (see the README
in this folder).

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
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OVERLAY = HERE / "overlay"
BASE = HERE / "BASE.json"
EDITS = HERE / "edits.json"
OUT_DEFAULT = ROOT / "out" / "alt_category_rules"

BANNER = ("ALTERNATIVE IMPLEMENTATION (category rules, soft floor, SAscore-only "
          "profile) -- not this repo's pipeline")


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def apply_edits(rel: str, text: str) -> str:
    """Apply edits.json's exact replacements for ``rel``; each must match exactly once."""
    for e in json.loads(EDITS.read_text(encoding="utf-8"))[rel]:
        if text.count(e["old"]) != 1:
            raise SystemExit(f"edit for {rel} no longer matches exactly once:\n{e['old']}")
        text = text.replace(e["old"], e["new"])
    return text


def stale_files() -> list[str]:
    base = json.loads(BASE.read_text())
    out = []
    for rel, want in {**base["replaces"], **base["edits"]}.items():
        p = ROOT / rel
        if not p.is_file() or sha256(p) != want:
            out.append(rel)
    for rel in base["adds"]:
        if (ROOT / rel).exists():
            out.append(rel + "  (now exists in the repo; the overlay would overwrite it)")
    return out


def guard(allow_stale: bool) -> None:
    bad = stale_files()
    if not bad:
        return
    msg = ("The overlay is NOT current with this repo. It replaces or edits these "
           "files, and they have changed since it was made:\n  - "
           + "\n  - ".join(bad))
    if allow_stale:
        print("WARNING (--allow-stale):\n" + msg, file=sys.stderr)
        return
    raise SystemExit(msg + "\nRe-base the overlay onto the current files, or pass "
                     "--allow-stale to run anyway.")


PATCH_HEADER = """# Exact difference between this repo's files and the ALTERNATIVE overlay in ./overlay.
# Read-only reference; apply with `patch -p1` from the repo root only on a scratch copy.
# Regenerate with: python alternatives/category_rules/run_alt.py patch
#
# Each overlay file also carries a five-line ALTERNATIVE banner at its top, which appears
# below as added lines. compare.py is not copied into the overlay: it is edited in place by
# edits.json, so its hunks below carry a one-line label instead of the banner.
"""


def write_patch() -> Path:
    base = json.loads(BASE.read_text())
    parts = [PATCH_HEADER]
    for rel in list(base["replaces"]) + list(base["edits"]) + list(base["adds"]):
        existing = rel in base["replaces"] or rel in base["edits"]
        old = (ROOT / rel).read_text(encoding="utf-8") if existing else ""
        if rel in base["edits"]:
            new = apply_edits(rel, old)
        else:
            new = (OVERLAY / rel).read_text(encoding="utf-8")
        parts.append("".join(difflib.unified_diff(
            old.splitlines(True), new.splitlines(True),
            fromfile=f"a/{rel}" if existing else "/dev/null", tofile=f"b/{rel}", n=3)))
    out = HERE / "diff-from-main.patch"
    out.write_text("\n".join(parts), encoding="utf-8")
    return out


def scratch_copy() -> Path:
    tmp = Path(tempfile.mkdtemp(prefix="oxtr_alt_category_rules_")) / "repo"
    ignore = shutil.ignore_patterns(".git", "out", "__pycache__", ".pytest_cache",
                                    "alternatives", "*.egg-info")
    shutil.copytree(ROOT, tmp, ignore=ignore)
    n = 0
    for src in OVERLAY.rglob("*"):
        if src.is_file():
            dst = tmp / src.relative_to(OVERLAY)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            n += 1
    for rel in json.loads(BASE.read_text())["edits"]:
        target = tmp / rel
        target.write_text(apply_edits(rel, target.read_text(encoding="utf-8")),
                          encoding="utf-8")
        n += 1
    print(f"[{BANNER}]\n  scratch copy: {tmp}\n  overlay files applied: {n}\n",
          file=sys.stderr)
    return tmp


def run(cmd: list[str], cwd: Path) -> int:
    env = dict(os.environ, PYTHONPATH=str(cwd), PYTHONDONTWRITEBYTECODE="1")
    return subprocess.call(cmd, cwd=cwd, env=env)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("command", choices=("check", "compare", "controls", "test",
                                        "figure", "patch"))
    ap.add_argument("--out", default=None,
                    help="compare/figure output directory (default: out/alt_category_rules/...)")
    ap.add_argument("--tpp", default="tpps/labor_induction.yaml",
                    help="profile for `controls` (the overlay's version)")
    ap.add_argument("--allow-stale", action="store_true")
    args = ap.parse_args(argv)

    bad = stale_files()
    if args.command == "check":
        if bad:
            print("STALE:\n  - " + "\n  - ".join(bad))
            return 1
        base = json.loads(BASE.read_text())
        print(f"overlay is current: all {len(base['replaces']) + len(base['edits'])} "
              f"replaced or edited files match BASE.json, and the {len(base['adds'])} "
              "added files are still absent from the repo")
        return 0
    guard(args.allow_stale)

    if args.command == "patch":
        print("wrote", write_patch())
        return 0
    if args.command == "compare":
        out = Path(args.out) if args.out else OUT_DEFAULT / "compare"
        out.parent.mkdir(parents=True, exist_ok=True)
        return run([sys.executable, "-m", "oxtr_design_bench.cli", "compare",
                    "--out", str(out.resolve())], scratch_copy())
    if args.command == "controls":
        return run([sys.executable, "-m", "oxtr_design_bench.triage.control_check",
                    "--tpp", args.tpp], scratch_copy())
    if args.command == "test":
        return run([sys.executable, "-m", "pytest", "-o", "addopts=", "-p",
                    "no:warnings", "-m", "not network", "-q"], scratch_copy())
    if args.command == "figure":
        base = Path(args.out) if args.out else OUT_DEFAULT
        main_out, alt_out = base / "main_compare", base / "compare"
        rc = run([sys.executable, "-m", "oxtr_design_bench.cli", "compare", "--out",
                  str(main_out.resolve())], ROOT)           # the repo as it is: main's ranking
        if rc:
            return rc
        rc = run([sys.executable, "-m", "oxtr_design_bench.cli", "compare", "--out",
                  str(alt_out.resolve())], scratch_copy())
        if rc:
            return rc
        fig = HERE / "figures" / "ranking-comparison-three-way-pipeline.svg"
        return subprocess.call([sys.executable, str(HERE / "make_three_way_figure.py"),
                                str(main_out / "comparison.json"),
                                str(alt_out / "comparison.json"), str(fig)])
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
