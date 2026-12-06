"""Draw the deterministically best-scoring molecules in each committed dataset.

Selection uses only Tier A properties -- values computed by RDKit from the
structure itself, with no model and no applicability domain to fall outside of:
PAINS pass, then QED descending, then SAscore ascending. It is NOT a potency
ranking. None of these molecules has measured OXTR activity in this release,
and none of them sits inside the affinity model's applicability domain.

Run from the repository root:

    python tools/molecule_figures.py

Writes one SVG per dataset to docs/figures/molecules/ and prints the table that
results/README.md reproduces.
"""

from __future__ import annotations

import csv
import pathlib
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures" / "molecules"

# (slug, csv path, label, population this set was drawn from)
DATASETS: tuple[tuple[str, str, str, str], ...] = (
    ("shortlist", "data/shortlist/candidates.csv",
     "Released shortlist", "end of the three-stage cascade (n=50)"),
    ("selective229", "data/control/selective229_random50.csv",
     "Ranking input", "random 50 of the 229 that entered the ranking"),
    ("pool", "data/control/pool_random50.csv",
     "Filtered pool", "random 50 of the 7,498 that passed drug-likeness"),
    ("generated", "data/control/generated_random50.csv",
     "Unselected library", "random 50 of the 25,000 generated"),
    ("reference", "data/control/controls_reference.csv",
     "The only known small-molecule agonists",
     "all three non-peptide compounds that switch this receptor on"),
)

PER_SET = 3


def load(path: pathlib.Path) -> list[dict[str, str]]:
    """Read a committed table, skipping its leading comment lines."""
    with path.open(encoding="utf-8") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def sort_key(row: dict[str, str]) -> tuple[int, float, float]:
    pains = 0 if str(row.get("pains_pass", "")).strip().lower() == "true" else 1
    qed = float(row["qed"]) if row.get("qed") else 0.0
    sas = float(row["sascore"]) if row.get("sascore") else 99.0
    return (pains, -qed, sas)


def draw(rows: list[dict[str, str]], title: str, subtitle: str, dest: pathlib.Path) -> None:
    mols, legends = [], []
    for row in rows:
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            continue
        Chem.rdDepictor.Compute2DCoords(mol)
        mols.append(mol)
        legends.append(
            f"{row['candidate_id']}   QED {float(row['qed']):.2f}   "
            f"SA {float(row['sascore']):.2f}   MW {float(row['mw']):.0f}"
        )
    if not mols:
        raise SystemExit(f"no drawable molecule for {title}")

    cell_w, cell_h = 320, 300
    drawer = rdMolDraw2D.MolDraw2DSVG(cell_w * len(mols), cell_h, cell_w, cell_h)
    opts = drawer.drawOptions()
    opts.legendFontSize = 15
    opts.clearBackground = True
    drawer.DrawMolecules(mols, legends=legends)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()

    # A caption band above the grid, and an opaque surface so the structures
    # read on both the light and the dark GitHub themes.
    band = 46
    svg = svg.replace(
        f"height='{cell_h}px'", f"height='{cell_h + band}px'", 1
    ).replace(
        f"viewBox='0 0 {cell_w * len(mols)} {cell_h}'",
        f"viewBox='0 -{band} {cell_w * len(mols)} {cell_h + band}'", 1,
    )
    header = (
        f"<rect x='0' y='-{band}' width='{cell_w * len(mols)}' height='{cell_h + band}' "
        f"fill='#ffffff'/>"
        f"<text x='14' y='-26' font-family='Helvetica,Arial,sans-serif' font-size='17' "
        f"font-weight='600' fill='#1a1a1a'>{title}</text>"
        f"<text x='14' y='-9' font-family='Helvetica,Arial,sans-serif' font-size='13' "
        f"fill='#555555'>{subtitle}</text>"
    )
    svg = svg.replace("<!-- END OF HEADER -->", "<!-- END OF HEADER -->" + header, 1)
    dest.write_text(svg, encoding="utf-8")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"{'set':<14}{'id':<12}{'QED':>6}{'SA':>7}{'MW':>8}{'cLogP':>8}{'TPSA':>8}")
    for slug, rel, title, population in DATASETS:
        rows = load(ROOT / rel)
        pool = [r for r in rows if r.get("smiles")]
        if slug == "reference":
            # The three non-peptide agonists are the only existing compounds
            # that do what this campaign set out to do: switch the receptor on.
            # Every other small-molecule reference is a blocker, built to stop
            # premature labor, so it is not the comparison that matters here.
            pool = [r for r in pool
                    if r.get("direction") == "agonist"
                    and r.get("modality") == "small_molecule"]
        chosen = sorted(pool, key=sort_key)[:PER_SET]
        draw(chosen, title, population, OUT / f"{slug}.svg")
        for row in chosen:
            print(
                f"{slug:<14}{row['candidate_id']:<12}{float(row['qed']):>6.2f}"
                f"{float(row['sascore']):>7.2f}{float(row['mw']):>8.0f}"
                f"{float(row['clogp']):>8.2f}{float(row['tpsa']):>8.1f}"
            )
    print(f"\nwrote {len(DATASETS)} SVG files to {OUT.relative_to(ROOT)}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
