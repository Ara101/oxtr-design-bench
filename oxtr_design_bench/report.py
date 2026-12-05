"""
Reports: Markdown that leads with what it cannot tell you.

Every report here opens with a LIMITS section, before any result. That ordering
is the point. A reader who stops after the first screen should already know
which checks did not run, what the benchmark cannot validate, and how often the
pipeline abstained -- not the best recovery number.

Reports are Markdown and are written beside the run manifest, carrying its run
id, so a number can always be traced to the run that produced it.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable

VERDICT_MARK = {
    "PASS": "PASS", "FAIL": "FAIL", "WARN": "WARN", "PARTIAL": "PARTIAL",
    "NOT_RUN": "NOT RUN", "CONFOUNDED": "CONFOUNDED",
    "UNAVAILABLE": "NOT VALIDATABLE", "ABSTAINED": "ABSTAINED",
    "CALIBRATED": "CALIBRATED", "APPROXIMATE": "APPROXIMATE",
    "MISCALIBRATED": "MISCALIBRATED", "UNQUANTIFIED": "NO INTERVALS",
    "BEATS_BASELINE": "BEATS BASELINE",
    "NO_BETTER_THAN_BASELINE": "NO BETTER THAN BASELINE",
    "MIXED": "MIXED", "INCONCLUSIVE": "INCONCLUSIVE",
}


def _h(text: str, level: int = 2) -> str:
    return f"{'#' * level} {text}\n"


def _table(headers: Iterable[str], rows: Iterable[Iterable[Any]]) -> str:
    headers = list(headers)
    out = ["| " + " | ".join(str(h) for h in headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        out.append("| " + " | ".join("" if c is None else str(c) for c in row) + " |")
    return "\n".join(out) + "\n"


def _fmt(v: Any, nd: int = 3) -> str:
    if v is None:
        return "--"
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return f"{v:.{nd}f}"
    return str(v)


def _pct(v: float | None) -> str:
    return "--" if v is None else f"{100 * v:.1f}%"


# ---------------------------------------------------------------------------
def limits_section(audit: dict[str, Any] | None = None,
                   bench: dict[str, Any] | None = None,
                   triage: dict[str, Any] | None = None,
                   manifest: dict[str, Any] | None = None) -> str:
    """What this run cannot tell you. Printed first, always."""
    lines = [_h("Limits: read this before any number below", 2)]
    bullets: list[str] = []

    if bench and not bench.get("rediscovery_validation_available", True):
        bullets.append(
            f"**No rediscovery number exists for this profile.** "
            f"{bench.get('unavailable_reason', '')} Every score below is a design "
            f"hypothesis awaiting assay, not a validated prediction.")
    if bench and bench.get("rediscovery_validation_available"):
        # Messages written in emphatic capitals are the ones that change how
        # every number below should be read, so they are lifted into Limits
        # rather than left at the bottom of the report.
        lifted = ("WHAT THIS", "THE SCORER HERE", "NOTE THAT")
        for m in bench.get("messages", []):
            if m.startswith(lifted):
                bullets.append(f"**{m}**")
        if bench.get("circular_folds_reported_separately"):
            n = len(bench["circular_folds_reported_separately"])
            bullets.append(
                f"**{n} fold(s) are structurally circular** and are excluded from "
                f"the headline: a receptor structure was solved with a member of "
                f"those series, so a good score there may be memorization.")

    if audit:
        not_run = [c for c in audit.get("checks", [])
                   if c.get("verdict") == "NOT_RUN"]
        failed = [c for c in audit.get("checks", [])
                  if c.get("verdict") in ("FAIL", "CONFOUNDED")]
        if not_run:
            bullets.append(
                "**Checks that did not run:** "
                + ", ".join(f"`{c.get('check', '?')}`" for c in not_run)
                + ". A check that did not run has not passed.")
        if failed:
            bullets.append(
                "**Checks that failed:** "
                + ", ".join(f"`{c.get('check', '?')}` ({c['verdict']})"
                            for c in failed)
                + ".")

    if triage and triage.get("abstention_rate"):
        bullets.append(
            f"**The pipeline abstained on {_pct(triage['abstention_rate'])} of the "
            f"input.** Those molecules have no score at all -- they are not ranked "
            f"low. Any aggregate below describes the "
            f"{triage.get('n_ranked', 0)} it would speak about.")
    if triage and triage.get("flag_objectives_not_used_for_ranking"):
        bullets.append(
            "**Unvalidated flags carry no ranking weight:** "
            + ", ".join(f"`{n}`" for n in
                        triage["flag_objectives_not_used_for_ranking"])
            + ". They are reported beside each molecule, never inside its score.")

    if manifest:
        if manifest.get("code", {}).get("dirty"):
            bullets.append(
                "**The working tree was dirty at run time**, so the recorded commit "
                "does not describe the code that produced these numbers.")
        if manifest.get("checks_not_run"):
            bullets.append(
                "**Manifest records skipped steps:** "
                + "; ".join(manifest["checks_not_run"][:5]) + ".")

    if not bullets:
        bullets.append(
            "Every configured check ran and nothing abstained. That is unusual -- "
            "confirm the input set was what you meant before trusting it.")
    lines.extend(f"- {b}" for b in bullets)
    return "\n".join(lines) + "\n"


def audit_report(checks: list[dict[str, Any]], tpp_name: str = "",
                 modality: str = "", run_id: str | None = None) -> str:
    """Render the audit as audit_report.md."""
    overall = "PASS"
    order = {"FAIL": 4, "CONFOUNDED": 4, "WARN": 3, "PARTIAL": 3,
             "NOT_RUN": 2, "PASS": 1}
    for c in checks:
        if order.get(c.get("verdict", "NOT_RUN"), 0) > order.get(overall, 0):
            overall = c["verdict"]

    out = [_h(f"Audit report{f': {tpp_name}' if tpp_name else ''}", 1)]
    out.append(f"- TPP: `{tpp_name or 'n/a'}`\n- modality: `{modality or 'n/a'}`\n"
               f"- run id: `{run_id or 'not recorded'}`\n"
               f"- overall: **{VERDICT_MARK.get(overall, overall)}**\n")
    out.append(limits_section(audit={"checks": checks}))

    out.append(_h("Checks", 2))
    out.append(_table(
        ["check", "verdict", "summary"],
        [(f"`{c.get('check', '?')}`", VERDICT_MARK.get(c.get("verdict", ""),
                                                       c.get("verdict", "")),
          (c.get("messages") or [""])[0][:160] if c.get("messages")
          else c.get("detail", "")[:160])
         for c in checks]))

    for c in checks:
        name = c.get("check", "check")
        out.append(_h(f"`{name}` -- {VERDICT_MARK.get(c.get('verdict',''), '')}", 3))
        if name == "box_on_pocket":
            near = c.get("nearest_receptor_atom_angstrom", {})
            out.append(_table(
                ["state", "nearest receptor atom (A)", "atoms in box"],
                [(s, _fmt(near.get(s), 2),
                  c.get("receptor_atoms_in_box", {}).get(s))
                 for s in sorted(near)]))
            if c.get("nearest_non_receptor_chain_angstrom"):
                out.append("\nOther chains in the active file, by distance to the "
                           "box centre -- if one of these is closer than the "
                           "receptor, that is what was scored:\n\n")
                out.append(_table(
                    ["chain", "nearest atom (A)"],
                    sorted(c["nearest_non_receptor_chain_angstrom"].items(),
                           key=lambda kv: kv[1])))
        elif name == "controls":
            out.append(f"\nThe verdict rests only on controls whose "
                       f"`structure_conflict` is `none`: "
                       f"{', '.join(c.get('gate_controls') or ['(none declared)'])}.\n\n")
            for conflict, group in (c.get("outcomes_by_structure_conflict")
                                    or {}).items():
                from .audit.controls import CONFLICT_LABEL
                out.append(f"\n**{conflict}** -- {CONFLICT_LABEL.get(conflict, '')}\n\n")
                out.append(_table(
                    ["control", "MW", "active", "inactive", "delta", "prefers",
                     "expected", "agrees"],
                    [(o["name"], _fmt(o["mw"], 1), _fmt(o["active"], 2),
                      _fmt(o["inactive"], 2), _fmt(o["delta"], 2),
                      o["observed_state"] or "--", o["expected_state"] or "--",
                      _fmt(o["concordant"])) for o in group]))
            if c.get("self_docking_redock"):
                out.append("\n**Self-docking, reported separately and never "
                           "pooled with the above**\n\n")
                out.append(_table(
                    ["ligand", "conflict", "pose RMSD (A)"],
                    [(o["name"], o["structure_conflict"], _fmt(o["redock_rmsd"], 2))
                     for o in c["self_docking_redock"]]))
            mwc, mwq = c.get("mw_range_controls"), c.get("mw_range_queries")
            if mwc or mwq:
                out.append(_table(
                    ["set", "MW range (Da)"],
                    [("controls", f"{mwc[0]:.0f}-{mwc[1]:.0f}" if mwc else "--"),
                     ("queries", f"{mwq[0]:.0f}-{mwq[1]:.0f}" if mwq else "--"),
                     ("overlap", _fmt(c.get("mw_ranges_overlap")))]))
        elif name == "applicability_domain":
            out.append(_table(
                ["model", "n train", "domain floor", "query nn median",
                 "in domain", "abstention"],
                [(s["target"], s["n_train"], _fmt(s["self_calibrated_floor"]),
                  _fmt(s["query_nn_median"]),
                  f"{s['n_in_domain']}/{s['n_queries']}",
                  _pct(s["abstention_rate"]))
                 for s in c.get("per_target", [])]))
            out.append(f"\nInside **every** model's domain: "
                       f"{c.get('joint_in_domain')}/{c.get('n_queries')} "
                       f"(joint abstention {_pct(c.get('joint_abstention_rate'))}).\n")
        elif name == "replicates":
            out.append(f"\nMeasured conformer noise floor: "
                       f"**{_fmt(c.get('measured_noise_floor'))}**. An effect below "
                       f"this is not an effect.\n\n")
            if c.get("paired_deltas"):
                out.append(_table(
                    ["entity", "delta", "sd", "n", "verdict"],
                    [(d["name"], _fmt(d["delta_mean"]), _fmt(d["delta_sd"]),
                      d["n"], d["verdict"]) for d in c["paired_deltas"]]))
        elif name == "null_model":
            nm = c.get("null_model") or {}
            out.append(_table(
                ["quantity", "value"],
                [("same-sequence structure pairs", nm.get("n_pairs")),
                 ("mean |delta| with no cause", _fmt(nm.get("mean_abs_delta"))),
                 ("max |delta| with no cause", _fmt(nm.get("max_abs_delta"))),
                 ("conformer noise floor", _fmt(c.get("conformer_noise_floor")))]))
            if c.get("group_effects"):
                out.append(_table(
                    ["group", "n", "mean delta", "p", "verdict"],
                    [(e["group"], e["n_entities"], _fmt(e["mean_delta"]),
                      _fmt(e["p_value"], 4), e["verdict"])
                     for e in c["group_effects"]]))
        elif name == "size_confound":
            lab = c.get("labels", {})
            a, b, s = lab.get("a", "a"), lab.get("b", "b"), lab.get("size", "size")
            rows = []
            for key, label in ((f"{s}_vs_{a}", f"{s} vs {a}"),
                               (f"{s}_vs_{b}", f"{s} vs {b}"),
                               ("raw", f"{a} vs {b} (raw)"),
                               (f"partialling_{s}", f"{a} vs {b}, {s} partialled"),
                               (f"within_{s}_bins", f"{a} vs {b}, within {s} bins")):
                st = c.get(key) or {}
                ci = st.get("ci_95")
                rows.append((label, _fmt(st.get("r")),
                             f"[{ci[0]:+.3f}, {ci[1]:+.3f}]" if ci else "--",
                             _fmt(st.get("p"), 4), st.get("n")))
            out.append(_table(["comparison", "r", "95% CI", "p", "n"], rows))
            out.append(f"\nConsensus claim permitted: "
                       f"**{_fmt(c.get('consensus_claim_permitted'))}**. "
                       f"The within-bin estimate decides, because it is the only "
                       f"one that cannot contain a size effect.\n")
        elif name == "receptor_hygiene":
            out.append(_table(
                ["check", "verdict", "detail"],
                [(x["name"], VERDICT_MARK.get(x["verdict"], x["verdict"]),
                  x["detail"][:140]) for x in c.get("checks", [])]))

        for m in c.get("messages", []):
            out.append(f"\n> {m}\n")
    return "\n".join(out)


def bench_report(bench: dict[str, Any], run_id: str | None = None) -> str:
    """Render the rediscovery benchmark as bench_report.md."""
    out = [_h(f"Rediscovery benchmark: {bench.get('tpp', '')}", 1)]
    out.append(f"- modality: `{bench.get('modality')}`\n"
               f"- split: `{(bench.get('split') or {}).get('n_folds', '')} folds, "
               f"{bench.get('modality')}`\n"
               f"- run id: `{run_id or 'not recorded'}`\n"
               f"- verdict: **{VERDICT_MARK.get(bench.get('verdict',''), bench.get('verdict'))}**\n")
    out.append(limits_section(bench=bench))

    if not bench.get("rediscovery_validation_available", True):
        out.append(_h("No benchmark was run", 2))
        out.append(f"{bench.get('unavailable_reason', '')}\n")
        for m in bench.get("messages", []):
            out.append(f"\n> {m}\n")
        return "\n".join(out)

    ds = bench.get("dataset", {})
    out.append(_h("Dataset", 2))
    out.append(_table(["quantity", "value"], [
        ("compounds", ds.get("n_compounds")),
        ("active threshold", _fmt(ds.get("active_threshold"), 2)),
        ("threshold basis", ds.get("active_threshold_basis")),
        ("compounds above it", ds.get("n_active")),
        ("pActivity range", ds.get("activity_range")),
    ]))

    sp = bench.get("split", {})
    out.append(_h("Split", 2))
    out.append(_table(["quantity", "value"], [
        ("distinct Murcko scaffolds", sp.get("n_distinct_scaffolds")),
        ("singleton scaffolds", sp.get("n_singleton_scaffolds")),
        ("usable folds", sp.get("n_usable_folds")),
        ("circular folds", sp.get("n_circular_folds")),
        ("share in 10 largest scaffolds", _pct(sp.get("share_in_10_largest"))),
    ]))

    out.append(_h("Per-fold results", 2))
    out.append("Reported per fold, never averaged into one number: fold sizes "
               "differ by an order of magnitude, so a single figure would imply a "
               "precision this dataset does not have.\n\n")
    ks = bench.get("k_values", [10])
    kref = str(ks[1] if len(ks) > 1 else ks[0])
    out.append(_table(
        ["fold", "n test", "n actives", f"recovery@{kref}", f"EF@{kref}",
         f"baseline@{kref}", "beats it", "abstention", "calibration", "note"],
        [(f["fold"], f["n_test"], f["n_actives"],
          _fmt((f.get("recovery_at_k") or {}).get(kref)),
          _fmt((f.get("enrichment_at_k") or {}).get(kref), 2),
          _fmt((f.get("baseline_similarity_at_k") or {}).get(kref)),
          _fmt(f.get("beats_similarity_baseline")),
          _pct(f.get("abstention_rate")),
          (f.get("calibration") or {}).get("verdict", "--"),
          ("k covers "
           f"{100 * f['k_covers_fraction_of_fold']:.0f}% of this fold -- read EF"
           if (f.get("k_covers_fraction_of_fold") or 0) >= 0.5 else ""))
         for f in bench.get("folds", [])]))
    out.append("\nThe enrichment factor (EF) is recovery divided by what a random "
               "ranking would recover, so it stays meaningful when a fold is small "
               "enough that the top-k covers much of it. Where the note column "
               "fires, recovery is high by arithmetic and EF is the figure to "
               "read.\n")

    if bench.get("circular_folds_reported_separately"):
        out.append(_h("Circular folds, reported separately", 2))
        out.append("A receptor structure used for docking was solved with a member "
                   "of these series. A good score here may be the pocket "
                   "recognising the molecule it was built around, so these folds "
                   "are excluded from the headline.\n\n")
        out.append(_table(
            ["fold", "n test", f"recovery@{kref}", "why circular"],
            [(f["fold"], f["n_test"],
              _fmt((f.get("recovery_at_k") or {}).get(kref)),
              f.get("circular_reason", "")[:120])
             for f in bench["circular_folds_reported_separately"]]))

    out.append(_h("Headline", 2))
    head = bench.get("headline", {})
    out.append(_table(["quantity", "value"],
                      [(k, v) for k, v in head.items() if k != "note"]))
    if head.get("note"):
        out.append(f"\n> {head['note']}\n")
    for m in bench.get("messages", []):
        out.append(f"\n> {m}\n")
    return "\n".join(out)


def triage_report(triage: dict[str, Any], top: int = 25,
                  run_id: str | None = None) -> str:
    out = [_h(f"Triage: {triage.get('tpp', '')}", 1)]
    out.append(f"- modality: `{triage.get('modality')}`\n"
               f"- run id: `{triage.get('run_id') or run_id or 'not recorded'}`\n")
    out.append(limits_section(triage=triage))

    out.append(_h("Objective weights", 2))
    out.append(_table(["objective", "weight"],
                      sorted((triage.get("rank_weights") or {}).items())))

    out.append(_h("Counts", 2))
    out.append(_table(["outcome", "n"], [
        ("input", triage.get("n_input")),
        ("ranked", triage.get("n_ranked")),
        ("abstained (no number produced)", triage.get("n_abstained")),
        ("removed by a hard gate", triage.get("n_gated_out")),
    ]))

    ranked = [r for r in triage.get("rows", []) if r.get("status") == "ranked"]
    if ranked:
        objs = sorted((triage.get("rank_weights") or {}).keys())
        out.append(_h(f"Ranked (top {min(top, len(ranked))})", 2))
        out.append(_table(
            ["rank", "identifier", "score", *objs, "cost"],
            [(r["rank"], f"`{r['identifier']}`", _fmt(r["score"]),
              *[_interval(r["predictions"].get(o)) for o in objs],
              _fmt(r.get("cost_proxy"), 2))
             for r in ranked[:top]]))
        out.append("\nEvery value is shown with its 90% interval. A molecule "
                   "without one is not listed here; it abstained.\n")
    else:
        out.append(_h("Nothing was ranked", 2))

    abst = [r for r in triage.get("rows", []) if r.get("status") == "abstained"]
    if abst:
        out.append(_h(f"Abstentions ({len(abst)})", 2))
        out.append(_table(["identifier", "why"],
                          [(f"`{r['identifier']}`", "; ".join(r.get("reasons", []))[:140])
                           for r in abst[:top]]))
    for m in triage.get("messages", []):
        out.append(f"\n> {m}\n")
    return "\n".join(out)


def _interval(p: dict[str, Any] | None) -> str:
    if not p or p.get("abstained"):
        return "abstain"
    lo, hi = p.get("lower"), p.get("upper")
    if lo is None or hi is None:
        return f"{_fmt(p.get('value'), 2)} (no interval)"
    return f"{_fmt(p.get('value'), 2)} [{lo:.2f}, {hi:.2f}]"


def write(path: str | Path, text: str) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8", newline="\n")
    return p


def write_json(path: str | Path, obj: dict[str, Any],
               run_id: str | None = None) -> Path:
    """Write a machine-readable artifact that names its run."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    doc = dict(obj)
    if run_id:
        doc["run_id"] = run_id
    p.write_text(json.dumps(doc, indent=2, default=str) + "\n",
                 encoding="utf-8", newline="\n")
    return p


# ---------------------------------------------------------------------------
def evidence_report(rank: dict[str, Any], domain: dict[str, Any] | None = None,
                    run_id: str | None = None) -> str:
    """Render the evidence-tiered ranking."""
    out = [_h(f"Evidence-tiered triage: {rank.get('tpp', '')}", 1)]
    out.append(f"- run id: `{run_id or 'not recorded'}`\n")
    out.append(limits_section(triage={
        "abstention_rate": rank.get("abstention_rate"),
        "n_ranked": rank.get("n_ranked"),
        "n_input": rank.get("n_input"),
        "flag_objectives_not_used_for_ranking":
            rank.get("tier_c_excluded_from_ranking", []),
    }))

    out.append(_h("Counts", 2))
    out.append(_table(["outcome", "n"], [
        ("input", rank.get("n_input")),
        ("ranked", rank.get("n_ranked")),
        ("abstained (no Tier A/B evidence)", rank.get("n_abstained")),
        ("removed by a hard gate", rank.get("n_gated_out")),
    ]))

    if domain:
        out.append(_h("Applicability domain", 2))
        out.append(_table(
            ["model", "n train", "domain floor", "query nn median", "in domain"],
            [(s["target"], s["n_train"], _fmt(s["self_calibrated_floor"]),
              _fmt(s["query_nn_median"]),
              f"{s['n_in_domain']}/{s['n_queries']}")
             for s in domain.get("per_target", [])]))
        for m in domain.get("messages", []):
            out.append(f"\n> {m}\n")

    out.append(_h("Ranking objectives", 2))
    out.append(_table(["used for ranking (Tier A/B)", "excluded (Tier C)"],
                      [(", ".join(rank.get("ranking_objectives", [])) or "--",
                        ", ".join(rank.get("tier_c_excluded_from_ranking", []))
                        or "--")]))

    ranked = [m for m in rank.get("molecules", []) if m.get("status") == "ranked"]
    if ranked:
        out.append(_h(f"Ranked ({len(ranked)})", 2))
        ks = sorted({int(k) for m in ranked for k in (m.get("p_top_k") or {})})
        out.append(_table(
            ["desirability rank", "molecule", "desirability", "Pareto front",
             *[f"P(top-{k})" for k in ks], "rank 5-95%", "objectives used"],
            [(m["desirability_rank"], f"`{m['identifier']}`",
              _fmt(m["desirability"], 4), m["pareto_front"],
              *[_fmt((m.get("p_top_k") or {}).get(str(k)), 2) for k in ks],
              (f"{m['rank_interval'][0]}-{m['rank_interval'][1]}"
               if m.get("rank_interval") else "--"),
              m["n_objectives_used"])
             for m in sorted(ranked, key=lambda x: x["desirability_rank"] or 999)]))

    abst = [m for m in rank.get("molecules", []) if m.get("status") == "abstained"]
    if abst:
        out.append(_h(f"Abstentions ({len(abst)})", 2))
        out.append("These have no score at all. They are not ranked low.\n\n")
        out.append(_table(
            ["molecule", "why"],
            [(f"`{m['identifier']}`", "; ".join(m.get("reasons", []))[:150])
             for m in abst[:25]]))
        if len(abst) > 25:
            out.append(f"\n... and {len(abst) - 25} more.\n")

    gated = [m for m in rank.get("molecules", []) if m.get("status") == "gated_out"]
    if gated:
        out.append(_h(f"Removed by a hard gate ({len(gated)})", 2))
        out.append(_table(["molecule", "gate"],
                          [(f"`{m['identifier']}`",
                            "; ".join(m.get("reasons", []))[:120])
                           for m in gated]))

    for m in rank.get("messages", []):
        out.append(f"\n> {m}\n")
    return "\n".join(out)


def verdict_report(cmp: dict[str, Any], new: dict[str, Any],
                   old: dict[str, Any], domain: dict[str, Any] | None = None,
                   data_notes: list[str] | None = None,
                   run_id: str | None = None) -> str:
    """Render the released-score comparison and its evaluation limits."""
    out = [_h("Verdict: evidence-tiered ranking versus the legacy composite", 1)]
    out.append(
        f"- run id: `{run_id or 'not recorded'}`\n"
        f"- evaluation: retrospective, with an exploratory top-k ablation\n"
        f"- molecules: {new.get('n_input')}\n")

    out.append(_h("Limits: read this before any number below", 2))
    bullets = [
        "**Nothing here is assayed.** There is no measured OXTR activity for any "
        "of these molecules, so this cannot show the redesigned ranking finds "
        "better compounds. It shows whether the ordering depended on evidence "
        "that does not support an ordering.",
        "The manifest verifies this analysis of the released score tables. "
        "The historical selectivity, ranking, and docking run remains unverified.",
    ]
    for n in (data_notes or []):
        bullets.append(f"**{n}**")
    if new.get("abstention_rate"):
        bullets.append(
            f"**The redesigned procedure abstained on "
            f"{_pct(new['abstention_rate'])} of the input.** The legacy composite "
            f"abstained on nothing, by construction. That asymmetry is the "
            f"result, not a flaw in the comparison.")
    out.extend(f"- {b}" for b in bullets)
    out.append("")

    out.append(_h("1-4. Agreement, overlap, survivors, abstention", 2))
    bounds = cmp.get("top_k_overlap_bounds") or {}
    out.append(_table(["metric", "value"], [
        ("Spearman rho with tied scores (both-ranked molecules)",
         f"{_fmt(cmp.get('spearman_rho'))} over n={cmp.get('spearman_n')}"),
        *[(f"top-{k} overlap with reconstructed legacy",
           f"{low}–{high} of {k}") for k, (low, high) in bounds.items()],
        ("top-10 overlap with stored legacy, using identifier order for ties",
         cmp.get("stored_legacy_top10_overlap_id_order")),
        ("legacy top-50 still rankable", cmp.get("survivors_rankable")),
        ("legacy top-50 in the redesigned top-10", cmp.get("survivors_in_new_top10")),
        ("abstention, legacy", _pct(cmp.get("abstention_rate_legacy"))),
        ("abstention, redesigned", _pct(cmp.get("abstention_rate_redesigned"))),
    ]))

    out.append(_h("5. Exploratory ablation", 2))
    k_abl = cmp.get("ablation_k", 10)
    out.append(f"Leave one objective out and count how many of the top {k_abl} "
               f"are replaced. k is well below the set size on purpose: at k = n "
               f"the top k is the whole set, membership cannot change, and the "
               f"count is a structural zero. The original plan specified top 50. "
               f"These counts use identifier order for ties.\n\n"
               f"**Reconstructed legacy**\n\n")
    out.append(_table(["objective dropped", f"top-{k_abl} replaced", "Spearman rho"],
                      [(r["objective_dropped"], r["members_replaced"],
                        _fmt(r.get("spearman_rho")))
                       for r in cmp.get("ablation_legacy", [])]))
    out.append("\n**Redesigned** - the same ablation. A Tier C objective must "
               "replace zero members, because Tier C has no ranking "
               "authority:\n\n")
    out.append(_table(["objective dropped", "tier", "role", f"top-{k_abl} replaced"],
                      [(r["objective_dropped"], r["tier"], r["role"],
                        r["members_replaced"])
                       for r in cmp.get("ablation_redesigned", [])]))

    out.append(_h("6. Threshold arithmetic", 2))
    th = cmp.get("threshold_arithmetic") or {}
    out.append(_table(["quantity", "value"], [
        ("candidates with a margin", th.get("n_with_a_margin")),
        ("propagated sigma (log units)", th.get("sigma_log_units")),
        ("nominal 10-fold cut, in sigma", th.get("nominal_threshold_in_sigma")),
        ("passing the nominal cut", th.get("n_passing_nominal")),
        ("2-sigma cut (log units)", th.get("two_sigma_threshold_log_units")),
        ("**passing 2 sigma**", f"**{th.get('n_passing_two_sigma')}**"),
    ]))
    if th.get("note"):
        out.append(f"\n> {th['note']}\n")

    out.append(_h("Checks against the original plan", 2))
    out.append("P4 and P7 use retrospective thresholds. P5 and P6 revisit "
               "docking results already cited in the plan and use the "
               "two-standard-error heuristic.\n")
    out.append(_table(
        ["id", "kind", "prediction", "observed", "holds"],
        [(p["id"], p["kind"], p["claim"], p["observed"],
          "NOT RUN" if p["holds"] is None else ("YES" if p["holds"] else "**NO**"))
         for p in cmp.get("predictions", [])]))
    failed = [p for p in cmp.get("predictions", []) if p["holds"] is False]
    if failed:
        out.append(
            "\n> The comparison did not support every check.\n")
        impl = [p for p in failed if p["kind"] == "implementation correctness"]
        if impl:
            out.append(
                f"\n> **{', '.join(p['id'] for p in impl)} is an implementation "
                f"check, not a finding. Its failure means the code is wrong and "
                f"the rest of this report should not be trusted until it is "
                f"fixed.**\n")

    out.append(_h("The redesigned ranking", 2))
    ranked = [m for m in new.get("molecules", []) if m.get("status") == "ranked"]
    if ranked:
        # Include the full tie at the display boundary.
        last_rank = ranked[min(24, len(ranked) - 1)]["desirability_rank"]
        visible = [m for m in ranked if m["desirability_rank"] <= last_rank]
        out.append(_table(
            ["shared rank", "molecule", "desirability", "Pareto front",
             "reconstructed legacy rank"],
            [(m["desirability_rank"], f"`{m['identifier']}`",
              _fmt(m["desirability"], 4), m["pareto_front"],
              (old.get("order", []).index(m["identifier"]) + 1
               if m["identifier"] in old.get("order", []) else "--"))
             for m in visible]))
    else:
        out.append("**Nothing was ranked.**\n")

    for m in new.get("messages", []):
        out.append(f"\n> {m}\n")
    for m in cmp.get("messages", []):
        out.append(f"\n> {m}\n")
    return "\n".join(out)
