"""
oxtr-bench: the command line.

    oxtr-bench tpp validate tpps/tocolytic.yaml
    oxtr-bench tpp list
    oxtr-bench controls list [--modality small_molecule]
    oxtr-bench backends
    oxtr-bench dataset build --target OXTR --out out/data
    oxtr-bench audit --tpp tpps/tocolytic.yaml --modality small_molecule --out out/audit
    oxtr-bench bench rediscovery --tpp tpps/tocolytic.yaml --modality small_molecule \
                                 --split scaffold --out out/bench
    oxtr-bench triage --tpp tpps/tocolytic.yaml --in scored.csv --out out/triage
    oxtr-bench manifest verify out/bench

Every subcommand that produces numbers writes a run manifest beside them and
reports which checks did not run. Nothing fabricates a score when a tool is
missing: it says so and exits non-zero where that matters.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from . import __version__

REPO_ROOT = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
def _tpp_dir() -> Path:
    return REPO_ROOT / "tpps"


def cmd_tpp(args: argparse.Namespace) -> int:
    from .tpp import load_tpp, validate_file

    if args.tpp_action == "list":
        found = sorted(_tpp_dir().glob("*.yaml"))
        if not found:
            print(f"no TPPs under {_tpp_dir()}")
            return 1
        print(f"{'profile':<20s}{'status':<16s}{'direction':<12s}benchmarkable")
        for path in found:
            try:
                t = load_tpp(path)
            except Exception as exc:
                print(f"{path.stem:<20s}INVALID  {exc}")
                continue
            print(f"{t.name:<20s}{t.status:<16s}{t.direction:<12s}"
                  f"{'yes' if t.rediscovery_validation.available else 'NO'}")
        print("\nA profile marked NO still runs end to end. What it does not get "
              "is a rediscovery number.")
        return 0

    ok, message = validate_file(args.path)
    print(message)
    if not ok:
        return 1
    t = load_tpp(args.path)
    if not t.rediscovery_validation.available:
        print(f"\nNOTE: {t.name} cannot be validated by rediscovery.")
        print(f"      {t.rediscovery_validation.reason}")
        if t.rediscovery_validation.notes:
            print(f"      To change that: {t.rediscovery_validation.notes}")
    return 0


def cmd_controls(args: argparse.Namespace) -> int:
    from .audit.controls import CONFLICT_LABEL, load_controls

    doc = load_controls(args.file)
    rows = doc["controls"]
    if args.modality:
        rows = [r for r in rows if r["modality"] == args.modality]
    if args.conflict:
        rows = [r for r in rows if r["structure_conflict"] == args.conflict]

    print("Receptor structures these controls are judged against:")
    for state, rec in doc.get("receptor_structures", {}).items():
        print(f"  {state:<9s} {rec['pdb']}  {rec['description']}")
        print(f"            {rec['method']} {rec.get('resolution_angstrom')} A; "
              f"{rec['contents']}")
    print()
    print(f"{'control':<13s}{'modality':<16s}{'direction':<11s}{'MW':>8s}  "
          f"structure_conflict")
    for r in rows:
        print(f"{r['name']:<13s}{r['modality']:<16s}{r['direction']:<11s}"
              f"{r['mw']:8.1f}  {r['structure_conflict']}")
    print()
    for conflict in sorted({r["structure_conflict"] for r in rows}):
        print(f"  {conflict}: {CONFLICT_LABEL.get(conflict, '')}")
    if args.verbose:
        print()
        for r in rows:
            print(f"--- {r['name']} (PubChem CID {r['pubchem_cid']}, "
                  f"{r['inchikey']})")
            print(f"    conflict basis : {r['structure_conflict_basis']}")
            print(f"    expected       : {r['expected_behavior']}")
            print(f"    counter-target : {r['counter_target_activity']}")
            print(f"    citation       : {r['citation']}")
    return 0


def cmd_backends(args: argparse.Namespace) -> int:
    from .docking.runners import available

    print(f"{'backend':<20s}{'tool present':<14s}description")
    for name, rec in available().items():
        print(f"{name:<20s}{'yes' if rec['tool_present'] else 'NO':<14s}"
              f"{rec['description']}")
        print(f"{'':<34s}{rec['tool_detail']}")
    print("\nA backend whose tool is absent reports 'not run'. No score is ever "
          "substituted from another backend.")
    return 0


def cmd_dataset(args: argparse.Namespace) -> int:
    from .datasets import public
    from .provenance import RunRecorder

    out = Path(args.out)
    rec = RunRecorder(out, modality="", config={"target": args.target},
                      repo_root=REPO_ROOT)
    try:
        ds = public.build(args.target, cache_dir=out / "cache",
                          refresh=args.refresh)
    except Exception as exc:
        print(f"could not build the {args.target} dataset: {exc}")
        print("The public API was unreachable or changed shape. Nothing was "
              "written; no cached or synthetic data was substituted.")
        return 1

    path = ds.write(out / f"{args.target}.json")
    stats = ds.stats()
    rec.dataset(args.target, path=path, role="public bioactivity",
                n_compounds=stats["n_compounds"])
    rec.output(path, role="dataset")
    manifest = rec.write()

    print(f"{args.target}: {len(ds)} compounds -> {path}")
    print(f"  pActivity median {stats['pactivity_median']}  "
          f"range {stats['pactivity_range']}")
    print(f"  assay types      {stats['assay_type_mix']}")
    print(f"  direction label  {stats['direction_label_coverage']} "
          f"({stats['n_with_direction_label']}/{len(ds)})")
    print(f"  mixing binding and functional assays: "
          f"{stats['n_compounds_mixing_assay_types']} compound(s)")
    for m in ds.messages:
        print(f"  > {m}")
    print(f"  manifest         {manifest}")
    return 0


def cmd_audit(args: argparse.Namespace) -> int:
    """Run every audit check that the supplied inputs allow, and name the rest."""
    from . import report
    from .audit import alignment, applicability, receptor_checks
    from .modality import get as get_modality
    from .provenance import RunRecorder
    from .tpp import load_tpp

    tpp = load_tpp(args.tpp)
    modality = get_modality(args.modality)
    out = Path(args.out)
    rec = RunRecorder(out, tpp=tpp, modality=args.modality,
                      config={"command": "audit"}, repo_root=REPO_ROOT)
    checks: list[dict[str, Any]] = []
    dock_cfg = tpp.docking.get(args.modality, {})

    # -- box on pocket ----------------------------------------------------
    if args.active_pdb and args.inactive_pdb:
        box = None
        if args.box:
            box = alignment.Box.from_dict(
                json.loads(Path(args.box).read_text()), source=str(args.box))
            rec.dataset("docking_box", path=args.box, role="search box")
        rep = alignment.audit_alignment(
            args.active_pdb, args.inactive_pdb,
            active_chain=args.active_chain, inactive_chain=args.inactive_chain,
            box=box,
            threshold=float((tpp.raw.get("audit") or {}).get(
                "box_on_pocket_max_angstrom", 5.0)),
            box_padding=float(dock_cfg.get("box_padding_angstrom", 4.0)),
            box_min_size=float(dock_cfg.get("box_min_size_angstrom", 22.0)))
        checks.append(rep.as_dict())
        rec.dataset("receptor_active", path=args.active_pdb, role="structure")
        rec.dataset("receptor_inactive", path=args.inactive_pdb, role="structure")
        if args.receptor_pdb:
            box_obj = (box or alignment.box_from_cocrystal(
                alignment.read_pdb(args.inactive_pdb)))
            if box_obj is not None:
                rrep = receptor_checks.audit_receptor(
                    args.receptor_pdb, box_obj, chain=args.receptor_chain,
                    substitutions=args.substitution or (),
                    reference_pdb=args.inactive_pdb,
                    reference_chain=args.inactive_chain)
                checks.append(rrep.as_dict())
                rec.dataset("receptor_model", path=args.receptor_pdb, role="structure")
    else:
        checks.append({"check": "box_on_pocket", "verdict": "NOT_RUN",
                       "messages": [
                           "no receptor structures supplied (--active-pdb / "
                           "--inactive-pdb), so it is unknown whether the search "
                           "box lands on the pocket. Any docking score from this "
                           "setup is of unverified provenance."]})
        rec.not_run("box_on_pocket", "no receptor structures supplied")

    # -- applicability domain --------------------------------------------
    if args.train and args.query:
        train = _read_entities(modality, args.train)
        query = _read_entities(modality, args.query)
        arep = applicability.audit_applicability(
            modality, query, {"train": train})
        checks.append(arep.as_dict())
        rec.dataset("train", path=args.train, role="training set")
        rec.dataset("query", path=args.query, role="query set")
    else:
        checks.append({"check": "applicability_domain", "verdict": "NOT_RUN",
                       "messages": [
                           "no --train and --query supplied, so no applicability "
                           "domain was measured. Without it every prediction "
                           "downstream is of unknown support."]})
        rec.not_run("applicability_domain", "no --train/--query supplied")

    # -- checks that need docking output ---------------------------------
    backend = tpp.docking_backend(args.modality)
    if args.scores:
        from .audit import controls as controls_mod
        from .audit import null_models, replicates, size_confound
        from .ingest import load as load_scores

        sl = load_scores(args.scores)
        for path in sl.source_files:
            rec.dataset(path.stem, path=path, role="released score bundle")
        for note in sl.notes:
            rec.note(note)

        from .ingest.shortlist import (to_control_scores, to_null_inputs,
                                       to_replicate_scores,
                                       to_size_confound_inputs)

        # controls -- the gate rests only on structure_conflict == "none"
        cscores = to_control_scores(sl.controls)
        qmw = [c["mw"] for c in sl.candidates if c["mw"] is not None]
        crep = controls_mod.score_controls(
            tpp, "peptide", cscores, query_mw=qmw,
            rmsd_pass=float((tpp.raw.get("audit") or {}).get(
                "redock_rmsd_pass_angstrom", 2.0)))
        checks.append(crep.as_dict())

        # replicates -- conditions ordered so delta reads active minus inactive
        rscores = to_replicate_scores(sl.replicates)
        rrep = replicates.audit_replicates(
            rscores,
            requested=int((tpp.raw.get("audit") or {}).get(
                "conformer_replicates", 5)),
            # ("active", "inactive"), in that order: paired_delta computes
            # first MINUS second, so this gives the active-minus-inactive
            # convention in which a NEGATIVE delta means the ligand
            # prefers the active state. Reversing the pair inverts every
            # dual-state conclusion in the report while still producing
            # plausible numbers, so the order is spelled out rather than
            # left to memory. Checked against the source project's own
            # summary: carbetocin is -0.76 and prefers ACTIVE.
            conditions=("active", "inactive"))
        checks.append(rrep.as_dict())

        # null model -- wild-type model pairs build the null
        reference, groups, nnotes = to_null_inputs(sl.genotypes)
        nrep = null_models.audit_null(
            reference, groups, conformer_floor=rrep.noise_floor,
            basis="paired per-candidate mean difference between two independent "
                  "structure predictions of the identical wild-type sequence")
        nrep.messages.extend(nnotes)
        checks.append(nrep.as_dict())

        # size confound -- predicted affinity vs replicate-mean docking vs MW
        a, b, size, sids = to_size_confound_inputs(sl)
        srep = size_confound.report(
            a, b, size, labels=("pred_affinity", "dock_affinity", "mw"))
        srep.messages.append(
            f"computed over the {len(sids)} candidate(s) carrying both a "
            f"prediction and replicate docking.")
        checks.append(srep.as_dict())
    else:
        for name, why in (
                ("controls", "needs dual-state docking scores for the control set"),
                ("replicates", "needs replicate docking scores"),
                ("null_model", "needs several structures of one identical sequence"),
                ("size_confound", "needs paired predictions and docking scores")):
            checks.append({"check": name, "verdict": "NOT_RUN", "messages": [
                f"{why}. Backend for {args.modality} is '{backend}'"
                + (f": {dock_cfg.get('reason', '')}" if backend == "none" else "")
                + ". Pass --scores <dir> to run it."]})
            rec.not_run(name, why)

    text = report.audit_report(checks, tpp.name, args.modality, rec.run_id)
    md = report.write(out / "audit_report.md", text)
    js = report.write_json(out / "audit_report.json",
                           {"tpp": tpp.name, "modality": args.modality,
                            "checks": checks}, rec.run_id)
    rec.output(md, role="report")
    rec.output(js, role="report-json")
    manifest = rec.write()

    print(text)
    print(f"\nwrote {md}\n      {js}\n      {manifest}")
    worst = {c["verdict"] for c in checks}
    return 1 if ("FAIL" in worst or "CONFOUNDED" in worst) else 0


def cmd_bench(args: argparse.Namespace) -> int:
    from . import report
    from .bench import rediscovery
    from .datasets import public
    from .modality import get as get_modality
    from .provenance import RunRecorder
    from .tpp import load_tpp

    tpp = load_tpp(args.tpp)
    modality = get_modality(args.modality)
    out = Path(args.out)
    rec = RunRecorder(out, tpp=tpp, modality=args.modality,
                      config={"command": "bench", "split": args.split,
                              "k": list(args.k), "min_fold_size": args.min_fold_size},
                      repo_root=REPO_ROOT)
    rec.seed("split", args.seed)

    # A profile that cannot be validated is refused before any data is fetched.
    if not tpp.rediscovery_validation.available:
        rep = rediscovery.run(tpp, modality, [], [], lambda *a: ([], {}))
        text = report.bench_report(rep.as_dict(), rec.run_id)
        md = report.write(out / "bench_report.md", text)
        report.write_json(out / "bench_report.json", rep.as_dict(), rec.run_id)
        rec.output(md, role="report")
        rec.not_run("rediscovery", tpp.rediscovery_validation.reason)
        rec.write()
        print(text)
        print(f"\nwrote {md}")
        return 0

    if args.dataset:
        ds = public.Dataset.read(args.dataset)
        rec.dataset(ds.target, path=args.dataset, role="public bioactivity")
    else:
        try:
            ds = public.build("OXTR", cache_dir=out / "cache", refresh=args.refresh)
        except Exception as exc:
            print(f"could not build the public dataset: {exc}")
            print("Nothing was substituted. Pass --dataset with a previously built "
                  "file, or retry when the API is reachable.")
            return 1
        path = ds.write(out / "OXTR.json")
        rec.dataset("OXTR", path=path, role="public bioactivity")

    entities = ds.to_entities(modality)
    activity = [e.properties.get("pactivity") for e in entities]
    keep = [i for i, a in enumerate(activity) if a is not None]
    entities = [entities[i] for i in keep]
    activity = [float(activity[i]) for i in keep]
    if len(entities) < 20:
        print(f"only {len(entities)} usable compounds; too few to benchmark")
        return 1

    scorer, info = _similarity_scorer(modality)
    rec.model("baseline_nearest_neighbour", spec=info)

    circular = _circular_reference(tpp)
    rep = rediscovery.run(
        tpp, modality, entities, activity, scorer,
        ks=tuple(args.k), min_fold_size=args.min_fold_size,
        circular_reference=circular, split=args.split, random_seed=args.seed)

    # The CLI ships no trained model, so the scorer IS the similarity baseline.
    # Without saying so, "no fold beats similarity-to-training" reads as a model
    # that failed rather than as a tie with itself. The caveat goes into the
    # report, not just the manifest, because the report is what gets read.
    self_comparison = (
        "THE SCORER HERE IS THE SIMILARITY BASELINE ITSELF. This CLI ships no "
        "trained model, so every 'beats baseline' answer is a comparison of the "
        "baseline with itself and resolves to a tie, which counts as not "
        "beating it. The per-fold recovery numbers are real -- they show what "
        "nearest-neighbour recall achieves on each held-out series, which is the "
        "bar a model has to clear. Inject a model through the library API to "
        "measure one.")
    rep.messages.insert(0, self_comparison)

    text = report.bench_report(rep.as_dict(), rec.run_id)
    md = report.write(out / "bench_report.md", text)
    js = report.write_json(out / "bench_report.json", rep.as_dict(), rec.run_id)
    rec.output(md, role="report")
    rec.output(js, role="report-json")
    rec.note(self_comparison)
    manifest = rec.write()

    print(text)
    print(f"\nwrote {md}\n      {js}\n      {manifest}")
    return 0


def cmd_triage(args: argparse.Namespace) -> int:
    """Rank a released score directory under the evidence tiers."""
    from . import compare as compare_mod
    from . import report
    from .ingest import load as load_scores
    from .provenance import RunRecorder
    from .tpp import load_tpp

    if not args.scores:
        print("triage needs real values to rank. Pass --scores <dir> (see "
              "data/shortlist/), or use the library API:")
        print("  oxtr_design_bench.triage.evidence.run(tpp, evidence_list)")
        print("A molecule with a number but no domain support abstains, by "
              "design, so there is no way to triage from a bare score column.")
        return 2

    tpp = load_tpp(args.tpp)
    sl = load_scores(args.scores)
    out = Path(args.out)
    rec = RunRecorder(out, tpp=tpp, modality="small_molecule",
                      config={"command": "triage", "scores": str(args.scores)},
                      repo_root=REPO_ROOT)
    for path in sl.source_files:
        rec.dataset(path.stem, path=path, role="released score bundle")
    rec.seed("monte_carlo", int(args.seed))

    domain, domain_report = compare_mod.measure_domain(sl)
    ev = compare_mod.build_evidence(tpp, sl, domain)
    rep = evidence_run = __import__(
        "oxtr_design_bench.triage.evidence", fromlist=["run"]).run(
        tpp, ev, draws=int(args.draws), seeds=[int(args.seed)])

    text = report.evidence_report(rep.as_dict(), domain_report, rec.run_id)
    md = report.write(out / "triage_report.md", text)
    js = report.write_json(out / "triage_report.json", rep.as_dict(), rec.run_id)
    rec.output(md, role="report")
    rec.output(js, role="report-json")
    rec.write()

    print(text)
    print("\nwrote " + str(md))
    print(f"ABSTENTION RATE: "
          f"{'n/a' if rep.abstention_rate is None else f'{100 * rep.abstention_rate:.1f}%'} "
          f"({len(rep.abstained)} of {rep.n_input})")
    return 0


def cmd_compare(args: argparse.Namespace) -> int:
    """Run both ranking procedures and write verdict.md."""
    from . import compare as compare_mod
    from . import report
    from .ingest import load as load_scores
    from .provenance import RunRecorder
    from .tpp import load_tpp

    tpp = load_tpp(args.tpp)
    sl = load_scores(args.scores)
    out = Path(args.out)
    rec = RunRecorder(out, tpp=tpp, modality="small_molecule",
                      config={"command": "compare", "draws": args.draws},
                      repo_root=REPO_ROOT)
    for path in sl.source_files:
        rec.dataset(path.stem, path=path, role="released score bundle")
    for s in (tpp.raw.get("ranking") or {}).get("stability", {}).get(
            "seeds", [20261205]):
        rec.seed(f"monte_carlo_{s}", int(s))

    cmp, new, old, domain_report = compare_mod.run(tpp, sl, draws=int(args.draws))
    for n in sl.notes:
        rec.note(n)

    text = report.verdict_report(cmp.as_dict(), new.as_dict(), old.as_dict(),
                                 domain_report, sl.notes, rec.run_id)
    verdict = report.write(args.verdict or out / "verdict.md", text)
    js = report.write_json(out / "comparison.json",
                           {"comparison": cmp.as_dict(),
                            "redesigned": new.as_dict(),
                            "legacy": old.as_dict(),
                            "applicability": domain_report}, rec.run_id)
    rec.output(js, role="comparison-json")
    rec.output(verdict, role="comparison-report")
    manifest = rec.write()

    print(text)
    print("\nwrote " + str(verdict))
    print("      " + str(js))
    print("      " + str(manifest))
    failed = [p for p in cmp.predictions
              if p["kind"] == "implementation correctness" and p["holds"] is False]
    if failed:
        print("\nIMPLEMENTATION CHECK FAILED: "
              + ", ".join(p["id"] for p in failed))
        return 1
    return 0


def cmd_manifest(args: argparse.Namespace) -> int:
    from .provenance import verify as verifier

    reports = (verifier.verify_many(args.path, strict_libraries=args.strict) if args.recursive
               else [verifier.verify(args.path, strict_libraries=args.strict)])
    failed = 0
    for rep in reports:
        print(rep.summary())
        print()
        if not rep.ok:
            failed += 1
    if failed:
        print(f"{failed} of {len(reports)} run(s) could not be verified.")
    return 1 if failed else 0


# ---------------------------------------------------------------------------
def _read_entities(modality, path: str | Path) -> list:
    """Read a CSV of name,smiles (or sequence) into entities."""
    import csv

    rows: list[dict[str, Any]] = []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            rows.append({k.strip(): v for k, v in row.items() if k})
    ents = modality.represent_many(rows)
    dropped = getattr(modality, "last_dropped", 0)
    if dropped:
        print(f"  {path}: {dropped} record(s) could not be represented and were "
              f"dropped")
    return ents


def _similarity_scorer(modality):
    """The nearest-neighbour baseline, as a scorer.

    Shipped as the default so the CLI runs end to end without a trained model,
    and labelled in the manifest as a self-comparison so the output cannot be
    mistaken for a model's result.
    """
    def scorer(train, train_activity, test):
        from .bench.rediscovery import similarity_baseline
        scores = similarity_baseline(modality, train, test)
        return scores, {"sigma": None}

    return scorer, {"kind": "nearest_neighbour_similarity",
                    "note": "baseline, not a model"}


def _circular_reference(tpp) -> dict[str, str]:
    """Co-crystal ligands of the structures this TPP docks into."""
    from .audit.controls import load_controls

    doc = load_controls()
    out: dict[str, str] = {}
    for c in doc["controls"]:
        if c["structure_conflict"] in ("cocrystal_active", "cocrystal_inactive"):
            out[c["name"]] = c["smiles"]
    return out


# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="oxtr-bench", description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    p = sub.add_parser("tpp", help="validate or list target product profiles")
    psub = p.add_subparsers(dest="tpp_action", required=True)
    pv = psub.add_parser("validate")
    pv.add_argument("path", type=Path)
    psub.add_parser("list")
    p.set_defaults(func=cmd_tpp)

    p = sub.add_parser("controls", help="list the public control ligands")
    p.add_argument("subcommand", nargs="?", default="list", choices=["list"])
    p.add_argument("--modality", choices=["small_molecule", "peptide"])
    p.add_argument("--conflict", choices=["none", "cocrystal_active",
                                          "cocrystal_inactive",
                                          "scaffold_analog_of_cocrystal"])
    p.add_argument("--file", type=Path, help="alternative controls JSON")
    p.add_argument("-v", "--verbose", action="store_true")
    p.set_defaults(func=cmd_controls)

    p = sub.add_parser("backends", help="which docking backends exist and are present")
    p.set_defaults(func=cmd_backends)

    p = sub.add_parser("dataset", help="build a public bioactivity dataset")
    p.add_argument("subcommand", nargs="?", default="build", choices=["build"])
    p.add_argument("--target", default="OXTR")
    p.add_argument("--out", type=Path, default=Path("out/data"))
    p.add_argument("--refresh", action="store_true")
    p.set_defaults(func=cmd_dataset)

    p = sub.add_parser("audit", help="run the audit checks")
    p.add_argument("--tpp", type=Path, required=True)
    p.add_argument("--modality", default="small_molecule",
                   choices=["small_molecule", "peptide"])
    p.add_argument("--out", type=Path, default=Path("out/audit"))
    p.add_argument("--active-pdb", type=Path)
    p.add_argument("--inactive-pdb", type=Path)
    p.add_argument("--active-chain", default="R")
    p.add_argument("--inactive-chain", default="A")
    p.add_argument("--receptor-pdb", type=Path,
                   help="a model to check for hygiene (terminus, substitutions)")
    p.add_argument("--receptor-chain")
    p.add_argument("--substitution", action="append",
                   help="assert a substitution is present, e.g. L206V (repeatable)")
    p.add_argument("--box", type=Path, help="box JSON; derived from the inactive "
                                            "co-crystal ligand when omitted")
    p.add_argument("--train", type=Path, help="CSV of training molecules")
    p.add_argument("--query", type=Path, help="CSV of query molecules")
    p.add_argument("--scores", type=Path,
                   help="directory of real score files (see data/shortlist/). "
                        "Without it, the checks that need scores report NOT_RUN.")
    p.set_defaults(func=cmd_audit)

    p = sub.add_parser("bench", help="run a benchmark")
    bsub = p.add_subparsers(dest="bench_action", required=True)
    pb = bsub.add_parser("rediscovery")
    pb.add_argument("--tpp", type=Path, required=True)
    pb.add_argument("--modality", default="small_molecule",
                    choices=["small_molecule", "peptide"])
    pb.add_argument("--split", default="scaffold",
                    choices=["scaffold", "leave-one-analog-out", "random"])
    pb.add_argument("--out", type=Path, default=Path("out/bench"))
    pb.add_argument("--dataset", type=Path, help="a previously built dataset JSON")
    pb.add_argument("--refresh", action="store_true")
    pb.add_argument("--k", type=int, nargs="+", default=[5, 10, 25])
    pb.add_argument("--min-fold-size", type=int, default=10)
    pb.add_argument("--seed", type=int, default=42)
    pb.set_defaults(func=cmd_bench)

    p = sub.add_parser("triage", help="rank a scored set under the evidence tiers")
    p.add_argument("--tpp", type=Path, default=Path("tpps/tocolytic.yaml"))
    p.add_argument("--scores", type=Path, help="directory of real score files")
    p.add_argument("--in", dest="input", type=Path)
    p.add_argument("--out", type=Path, default=Path("out/triage"))
    p.add_argument("--draws", type=int, default=2000)
    p.add_argument("--seed", type=int, default=20261205)
    p.set_defaults(func=cmd_triage)

    p = sub.add_parser("compare",
                       help="run the legacy and redesigned rankings and write verdict.md")
    p.add_argument("--tpp", type=Path, default=Path("tpps/tocolytic.yaml"))
    p.add_argument("--scores", type=Path, default=Path("data/shortlist"))
    p.add_argument("--out", type=Path, default=Path("out/compare"))
    p.add_argument("--verdict", type=Path, help="report path (default: <out>/verdict.md)")
    p.add_argument("--draws", type=int, default=2000)
    p.set_defaults(func=cmd_compare)

    p = sub.add_parser("manifest", help="verify a run's provenance")
    msub = p.add_subparsers(dest="manifest_action", required=True)
    pm = msub.add_parser("verify")
    pm.add_argument("path", type=Path)
    pm.add_argument("--recursive", action="store_true")
    pm.add_argument("--strict", action="store_true",
                    help="fail, not warn, when library versions have moved")
    pm.set_defaults(func=cmd_manifest)

    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    try:
        return int(args.func(args))
    except KeyboardInterrupt:
        return 130
    except Exception as exc:
        print(f"{type(exc).__name__}: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
