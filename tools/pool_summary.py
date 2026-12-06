"""One table across the four sets of 50: the released 50 and the three control draws.

    python tools/pool_summary.py [--tpp tpps/tocolytic.yaml]

Prints two Markdown tables: where the four sets differ, then every ranking's
"tied at rank 1 (Spearman vs the recorded or reconstructed legacy order)" on each. The released-50 row needs data/shortlist/admet_ai_v2.csv
(local only: it carries shortlist identifiers); it is skipped, and said so, when
that file is absent. Every other row reads committed files only.

"Predicted safety" is the geometric mean over the six ADMET-AI endpoints that rank
(hERG, DILI, AMES, CYP3A4, CYP2D6, CYP2C9) of d = 1 - p, taken per molecule; the
table reports its median over the 50. ADMET-AI's probabilities are not calibrated
risks, so this orders molecules and is not an absolute risk. The p-value is a
two-sided Mann-Whitney test of each set against the generated draw, on 50 vs 50
molecules; it says whether a difference is larger than sampling noise, not that
either set is better.
"""
from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))          # run as a script without installing the package

from oxtr_design_bench.tpp import load_tpp  # noqa: E402
from oxtr_design_bench.triage import combos  # noqa: E402
SHORTLIST = ROOT / "data" / "shortlist"
CONTROL = ROOT / "data" / "control"


def _tables():
    out = []
    for k in ("generated", "pool", "selective229"):
        name = combos.POOLS[k]["csv"]
        t = combos.load_pool(CONTROL / name, CONTROL / f"admet_ai_v2_{name}", k)
        mw = [float(r["mw"]) for r in combos._read_commented(CONTROL / name)]
        out.append((k, t, mw))
    adm = SHORTLIST / "admet_ai_v2.csv"
    if adm.exists():
        t = combos.load_table(SHORTLIST, adm)
        with open(SHORTLIST / "candidates.csv", newline="", encoding="utf-8") as fh:
            mw = [float(r["mw"]) for r in csv.DictReader(fh)]
        out.append(("released50", t, mw))
    return out


def _safety(t, tpp):
    d = combos.desirabilities(t, tpp)
    return np.array([float(np.exp(np.mean([np.log(max(d[i][n], 1e-9))
                                           for n in combos.SAFETY_TERMS])))
                     for i in t.ids]), d


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tpp", default=str(ROOT / "tpps" / "tocolytic.yaml"))
    args = ap.parse_args(argv)
    tpp = load_tpp(args.tpp)
    rows = _tables()
    base = next(_safety(t, tpp)[0] for k, t, _ in rows if k == "generated")
    label = {"generated": "25,000 generated (draw)",
             "pool": "7,498 filtered pool (draw)",
             "selective229": "229 ranking input (draw)",
             "released50": "released 50 (top 50 of the 229)"}
    all_res = {}
    print("| set of 50 | median MW | tied at rank 1 by SAscore alone (C03) | tied at "
          "rank 1, main (C02) | median predicted safety | vs generated draw (p) | "
          "inside DrugBank domain |")
    print("|---|---|---|---|---|---|---|")
    tp = load_tpp(args.tpp)
    for k, t, mw in rows:
        s, d = _safety(t, tpp)
        res = {r.key: r for r in combos.run_all(t, tp)}
        all_res[k] = res
        if k == "generated":
            p = "reference"
        else:
            pv = stats.mannwhitneyu(s, base).pvalue
            p = "<0.001" if pv < 0.001 else f"{pv:.3f}"
        print(f"| {label[k]} | {st.median(mw):.0f} | {res['C03'].n_tied_top}/50 | "
              f"{res['C02'].n_tied_top}/50 | {np.median(s):.3f} | {p} | "
              f"{sum(t.in_domain.values())}/50 |")
    order = [k for k in ("generated", "pool", "selective229", "released50")
             if k in all_res]
    head = {"generated": "generated draw", "pool": "pool draw",
            "selective229": "229 draw", "released50": "released 50"}
    print()
    print("| ranking | " + " | ".join(head[k] for k in order) + " |")
    print("|---|" + "---|" * len(order))
    for c in combos.COMBOS:
        cells = []
        for k in order:
            r = all_res[k][c.key]
            if r.n_ranked == 0:
                cells.append("n/a")
                continue
            rho = ("ref." if c.key == "C01" else
                   "n/a" if r.spearman_vs_legacy is None
                   else f"{r.spearman_vs_legacy:+.2f}".replace("-", "\u2212"))
            cells.append(f"{r.n_tied_top} ({rho})")
        print(f"| {c.key} {c.label} | " + " | ".join(cells) + " |")
    if not any(k == "released50" for k, _, _ in rows):
        print("\n(released-50 row skipped: data/shortlist/admet_ai_v2.csv is not "
              "present)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
