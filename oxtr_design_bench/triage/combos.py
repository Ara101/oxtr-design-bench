"""Rank the same candidates many ways, to see which choices actually move the order.

Each "combo" is a declared choice of (a) which terms rank, (b) how they are
aggregated, and (c) whether a domain check removes molecules first. Nothing here
claims a combo is right. There is no measured OXTR activity for the 50 candidates,
so the output shows how much each choice changes the order, and how many
candidates a combo cannot tell apart.

Building blocks (each can be switched on in a combo):

  SA        synthetic accessibility (SAscore), the profile's desirability
  SAFETY    six ADMET-AI v2 probabilities: hERG, DILI, AMES and CYP3A4, CYP2D6 and
            CYP2C9 inhibition. d = 1 - p. ADMET-AI's probabilities are not
            calibrated risks, so this is a rank-preserving transform, not an
            absolute risk. Each endpoint's reported test AUROC ships with the model
            (data/admet_ai_endpoint_error.csv).
  ORAL      QED, ESOL solubility, TPSA shape: derived from oral small-molecule
            data. Combos that rank on them are "what if" cases; by default they
            are flags.
  CTRL      hepatocyte clearance percentile among DrugBank-approved drugs, higher
            = faster elimination = shorter half-life. This is an inference about
            what suits an infusion-titrated labor drug, not a sourced threshold, and
            ADMET-AI's reported R^2 for it is weak (see the error table).
  DOMAIN    a molecule whose mean distance to its 3 nearest DrugBank-approved
            drugs is unusually large is out of domain for the ADMET terms and
            ABSTAINS from that combo. This is a weaker check than comparing with
            each ADMET model's own training data, which was not available offline.
  SMAA      stochastic multicriteria acceptability analysis: instead of fixing
            weights, draw them uniformly from the simplex many times and report how
            often each molecule takes each rank.

The OXTR affinity model stays a flag in every combo, because 0 of 50 candidates are
inside its applicability domain.
"""
from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np
from scipy import stats

from ..tpp import load_tpp
from . import evidence, legacy

SAFETY_TERMS = ("hERG", "DILI", "AMES", "CYP3A4_Veith", "CYP2D6_Veith",
                "CYP2C9_Veith")
ORAL_TERMS = ("qed", "aqueous_solubility", "oral_absorption_shape")
CTRL_TERM = "Clearance_Hepatocyte_AZ"
FLOOR = 0.05                      # declared; same judgement as the profile's soft floor
SMAA_DRAWS = 5000
SMAA_SEED = 20261205
TIE_DECIMALS = 9


# --------------------------------------------------------------------- data
@dataclass
class Table:
    ids: list[str]
    sa: dict[str, float]
    oral_values: dict[str, dict[str, float]]      # id -> {qed, logs, tpsa}
    admet: dict[str, dict[str, float]]            # id -> endpoint -> value
    in_domain: dict[str, bool]
    legacy_inputs: dict[str, dict[str, Any]] = field(default_factory=dict)


def _f(x: str | None) -> float | None:
    if x is None or x == "":
        return None
    return float(x)


def load_table(shortlist_dir: str | Path, admet_csv: str | Path) -> Table:
    root = Path(shortlist_dir)
    with open(root / "candidates.csv", newline="", encoding="utf-8") as fh:
        cands = list(csv.DictReader(fh))
    with open(root / "predicted.csv", newline="", encoding="utf-8") as fh:
        pred = {r["candidate_id"]: r for r in csv.DictReader(fh)}
    with open(admet_csv, newline="", encoding="utf-8") as fh:
        adm = {r["candidate_id"]: r for r in csv.DictReader(fh)}

    ids = [c["candidate_id"] for c in cands]
    missing = [i for i in ids if i not in adm]
    if missing:
        raise ValueError(f"no ADMET-AI row for {len(missing)} candidates, "
                         f"e.g. {missing[:3]}")
    t = Table(ids=ids, sa={}, oral_values={}, admet={}, in_domain={})
    for c in cands:
        cid = c["candidate_id"]
        t.sa[cid] = float(c["sascore"])
        t.oral_values[cid] = {"qed": float(c["qed"]),
                              "aqueous_solubility": float(c["logs"]),
                              "oral_absorption_shape": float(c["tpsa"])}
        a = adm[cid]
        row = {k: _f(a.get(k)) for k in SAFETY_TERMS}
        row[CTRL_TERM] = _f(a.get(CTRL_TERM + "_drugbank_approved_percentile"))
        t.admet[cid] = row
        t.in_domain[cid] = a["drugbank_in_domain"] in ("True", "true", "1")
        p = pred.get(cid, {})
        t.legacy_inputs[cid] = {
            "qed": float(c["qed"]), "sascore": float(c["sascore"]),
            "pred_affinity": _f(p.get("pred_affinity")),
            "bias_score": _f(p.get("bias_score")),
            "pred_selectivity_min_counter": _f(p.get("pred_selectivity_min_counter")),
            "legacy_overall_rl_score": _f(p.get("legacy_overall_rl_score")),
        }
    return t


# --------------------------------------------------------- desirability maps
def desirabilities(table: Table, tpp) -> dict[str, dict[str, float]]:
    """id -> term -> d in [0, 1], for every term any combo may use."""
    des = {o.name: o.desirability for o in tpp.objectives if o.desirability}
    out: dict[str, dict[str, float]] = {}
    for cid in table.ids:
        d: dict[str, float] = {"sa": des["synthetic_accessibility"](table.sa[cid])}
        for n in ORAL_TERMS:
            d[n] = des[n](table.oral_values[cid][n])
        for n in SAFETY_TERMS:
            d[n] = 1.0 - table.admet[cid][n]
        pct = table.admet[cid][CTRL_TERM]
        d[CTRL_TERM] = None if pct is None else float(pct) / 100.0
        out[cid] = d
    return out


# ------------------------------------------------------------- aggregation
def group_weights(groups: Sequence[Sequence[str]]) -> dict[str, float]:
    """Equal weight per group, split equally inside it. Declared, not fitted."""
    w: dict[str, float] = {}
    for g in groups:
        for n in g:
            w[n] = 1.0 / (len(groups) * len(g))
    return w


def geometric(d: dict[str, float], w: dict[str, float]) -> float:
    floors = {n: FLOOR for n in w}
    return evidence.weighted_geometric_mean({n: d[n] for n in w}, w, floors)


def maximin(d: dict[str, float], w: dict[str, float]) -> float:
    return float(min(d[n] for n in w))


def smaa(dmat: np.ndarray, draws: int = SMAA_DRAWS, seed: int = SMAA_SEED,
         floor: float = FLOOR) -> dict[str, np.ndarray]:
    """Rank acceptability when the weights are unknown.

    ``dmat`` is molecules x terms, each in [0, 1]. Weights are drawn uniformly
    from the simplex (Dirichlet(1,...,1)), the classic SMAA assumption of no
    weight information. Each draw scores every molecule by the weighted geometric
    mean and ranks them; the acceptability index b[i, r] is the share of draws in
    which molecule i took rank r (1 = best).
    """
    n, m = dmat.shape
    rng = np.random.default_rng(seed)
    w = rng.dirichlet(np.ones(m), size=draws)                 # draws x m
    logd = np.log(np.maximum(dmat, floor))                    # n x m
    score = w @ logd.T                                        # draws x n
    # Competition ranks for acceptability (equal scores share the best rank) and
    # average ranks for the expected rank, so identical molecules are not split by
    # an arbitrary tie-break.
    comp = stats.rankdata(-score, axis=1, method="min")
    avg = stats.rankdata(-score, axis=1, method="average")
    b = np.zeros((n, n))
    for r in range(1, n + 1):
        b[:, r - 1] = (comp == r).mean(axis=0)
    return {"acceptability": b, "expected_rank": avg.mean(axis=0),
            "p_top5": (comp <= 5).mean(axis=0),
            "p_top10": (comp <= 10).mean(axis=0)}


# ------------------------------------------------------------------ combos
@dataclass(frozen=True)
class Combo:
    key: str
    label: str
    parts: tuple[str, ...]          # which building blocks: SA SAFETY ORAL CTRL DOMAIN SMAA PARETO MIN
    baseline: bool = False
    note: str = ""


COMBOS: tuple[Combo, ...] = (
    Combo("C01", "Legacy fixed-weight composite", ("LEGACY",), True,
          "Six predicted terms, weighted and summed (reconstructed)."),
    Combo("C02", "Evidence-tiered ranking (main)", ("SA", "ORAL"), True,
          "QED, SAscore, solubility, TPSA shape; profile weights."),
    Combo("C03", "SAscore only", ("SA",)),
    Combo("C04", "ADMET safety only", ("SAFETY",)),
    Combo("C05", "SAscore + ADMET safety", ("SA", "SAFETY")),
    Combo("C06", "SAscore + safety, domain gate", ("SA", "SAFETY", "DOMAIN")),
    Combo("C07", "SAscore + safety, Pareto fronts", ("SA", "SAFETY", "PARETO")),
    Combo("C08", "SAscore + safety, SMAA", ("SA", "SAFETY", "SMAA")),
    Combo("C09", "ADMET safety only, SMAA", ("SAFETY", "SMAA")),
    Combo("C10", "SAscore + safety, domain gate + SMAA",
          ("SA", "SAFETY", "DOMAIN", "SMAA")),
    Combo("C11", "SAscore + safety + oral terms (what-if)",
          ("SA", "SAFETY", "ORAL3")),
    Combo("C12", "SAscore + safety + clearance (inference)",
          ("SA", "SAFETY", "CTRL")),
    Combo("C13", "SAscore + safety, worst-term (maximin)",
          ("SA", "SAFETY", "MIN")),
    Combo("C14", "SAscore + safety, domain gate + Pareto",
          ("SA", "SAFETY", "DOMAIN", "PARETO")),
)


def _terms_and_weights(parts: Sequence[str]) -> dict[str, float]:
    groups: list[list[str]] = []
    if "SA" in parts:
        groups.append(["sa"])
    if "SAFETY" in parts:
        groups.append(list(SAFETY_TERMS))
    if "ORAL3" in parts:
        groups.append(list(ORAL_TERMS))
    if "CTRL" in parts:
        groups.append([CTRL_TERM])
    return group_weights(groups)


@dataclass
class ComboResult:
    key: str
    label: str
    parts: tuple[str, ...]
    baseline: bool
    note: str
    rank: dict[str, int | None]            # None = abstained
    score: dict[str, float | None]
    abstained: list[str]
    n_ranked: int
    n_tied_top: int
    n_distinct: int
    spearman_vs_legacy: float | None
    spearman_vs_main: float | None
    terms: dict[str, float]
    extra: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {k: getattr(self, k) for k in (
            "key", "label", "parts", "baseline", "note", "rank", "score",
            "abstained", "n_ranked", "n_tied_top", "n_distinct",
            "spearman_vs_legacy", "spearman_vs_main", "terms", "extra")}


def _rank_by_score(scores: dict[str, float]) -> dict[str, int]:
    """Competition ranking; equal (rounded) scores share the best rank."""
    vals = {i: round(s, TIE_DECIMALS) for i, s in scores.items()}
    out: dict[str, int] = {}
    ordered = sorted(vals, key=lambda i: (-vals[i], i))
    pos = 0
    prev = None
    rank = 0
    for i in ordered:
        pos += 1
        if prev is None or vals[i] != prev:
            rank = pos
            prev = vals[i]
        out[i] = rank
    return out


def _spearman(a: dict[str, int | None], b: dict[str, int | None]) -> float | None:
    shared = [i for i in a if a[i] is not None and b.get(i) is not None]
    if len(shared) < 3:
        return None
    x = stats.rankdata([a[i] for i in shared])
    y = stats.rankdata([b[i] for i in shared])
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def run_combo(c: Combo, table: Table, d: dict[str, dict[str, float]],
              tpp) -> ComboResult:
    ids = list(table.ids)
    extra: dict[str, Any] = {}
    abstained: list[str] = []
    terms: dict[str, float] = {}

    if "LEGACY" in c.parts:
        old = legacy.rank(table.legacy_inputs)
        score = dict(old.scores)
        rank: dict[str, int | None] = {i: old.ranks[i] for i in ids}
        terms = dict(old.weights)
    else:
        if c.parts == ("SA", "ORAL"):
            ws = {o.name: o.weight for o in tpp.objectives if o.weight > 0}
            keymap = {"synthetic_accessibility": "sa"}
            terms = {keymap.get(n, n): w for n, w in ws.items()}
            # The profile's four weights are the main-branch weights (0.30/0.25/0.20/0.25)
            # only if the profile still ranks on them; read them from the evidence
            # profile file shipped on main, declared here to stay independent of
            # later profile edits.
            terms = {"qed": 0.30, "sa": 0.25, "aqueous_solubility": 0.20,
                     "oral_absorption_shape": 0.25}
        else:
            terms = _terms_and_weights(c.parts)

        alive = ids
        if "DOMAIN" in c.parts:
            abstained = [i for i in ids if not table.in_domain[i]]
            alive = [i for i in ids if table.in_domain[i]]

        if "SMAA" in c.parts:
            names = list(terms)
            dm = np.array([[d[i][n] for n in names] for i in alive])
            res = smaa(dm)
            exp = {i: float(res["expected_rank"][k]) for k, i in enumerate(alive)}
            order = sorted(alive, key=lambda i: (exp[i], i))
            rank = {i: n for n, i in enumerate(order, 1)}
            score = {i: -exp[i] for i in alive}
            extra = {"expected_rank": exp,
                     "p_top5": {i: float(res["p_top5"][k])
                                for k, i in enumerate(alive)},
                     "p_top10": {i: float(res["p_top10"][k])
                                 for k, i in enumerate(alive)},
                     "draws": SMAA_DRAWS, "seed": SMAA_SEED,
                     "weights": "uniform on the simplex (no weight information)"}
        elif "PARETO" in c.parts:
            names = list(terms)
            pts = np.array([[d[i][n] for n in names] for i in alive])
            # round so numerically identical rows tie instead of splitting fronts
            fr = evidence.pareto_fronts(np.round(pts, TIE_DECIMALS))
            rank = {i: int(fr[k]) for k, i in enumerate(alive)}
            score = {i: -float(fr[k]) for k, i in enumerate(alive)}
            extra = {"rank_is": "Pareto front number (1 = non-dominated)"}
        else:
            agg = maximin if "MIN" in c.parts else geometric
            score = {i: agg(d[i], terms) for i in alive}
            rank = _rank_by_score(score)
        for i in abstained:
            rank[i] = None
            score[i] = None

    ranked = [i for i in ids if rank.get(i) is not None]
    top = min(rank[i] for i in ranked)
    n_tied_top = sum(1 for i in ranked if rank[i] == top)
    distinct = len({rank[i] for i in ranked})
    return ComboResult(
        key=c.key, label=c.label, parts=c.parts, baseline=c.baseline, note=c.note,
        rank=rank, score=score, abstained=abstained, n_ranked=len(ranked),
        n_tied_top=n_tied_top, n_distinct=distinct,
        spearman_vs_legacy=None, spearman_vs_main=None, terms=terms, extra=extra)


def run_all(table: Table, tpp, combos: Sequence[Combo] = COMBOS
            ) -> list[ComboResult]:
    d = desirabilities(table, tpp)
    results = [run_combo(c, table, d, tpp) for c in combos]
    by_key = {r.key: r for r in results}
    leg = by_key.get("C01")
    main = by_key.get("C02")
    for r in results:
        if leg is not None:
            r.spearman_vs_legacy = _spearman(r.rank, leg.rank)
        if main is not None:
            r.spearman_vs_main = _spearman(r.rank, main.rank)
    return results


def write(results: Sequence[ComboResult], out: str | Path, table: Table) -> None:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    doc = {"n_candidates": len(table.ids),
           "oxtr_affinity_in_domain": 0,
           "drugbank_domain_abstentions": [i for i in table.ids
                                           if not table.in_domain[i]],
           "combos": [r.as_dict() for r in results]}
    (out / "combos.json").write_text(json.dumps(doc, indent=1), encoding="utf-8")
    with open(out / "combos.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["candidate_id"] + [r.key for r in results])
        for i in table.ids:
            w.writerow([i] + ["" if r.rank[i] is None else r.rank[i]
                              for r in results])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--shortlist", default="data/shortlist")
    ap.add_argument("--admet", default="data/shortlist/admet_ai_v2.csv")
    ap.add_argument("--tpp", default="tpps/tocolytic.yaml")
    ap.add_argument("--out", default="out/combos")
    args = ap.parse_args(argv)
    table = load_table(args.shortlist, args.admet)
    results = run_all(table, load_tpp(args.tpp))
    write(results, args.out, table)
    print(f"{'key':4} {'combo':46} {'ranked':>6} {'tied@1':>6} {'distinct':>8} "
          f"{'rho_leg':>8} {'rho_main':>8}")
    for r in results:
        f = lambda x: "   n/a" if x is None else f"{x:+.3f}"
        print(f"{r.key:4} {r.label[:46]:46} {r.n_ranked:6d} {r.n_tied_top:6d} "
              f"{r.n_distinct:8d} {f(r.spearman_vs_legacy):>8} "
              f"{f(r.spearman_vs_main):>8}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
