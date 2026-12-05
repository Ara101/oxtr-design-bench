# OXTR Design Bench handoff

## High-level summary

- The hackathon MVP is an offline audit and ranking comparison using the 50 released OXTR candidates. It tests whether the available evidence can support a shortlist decision.
- The current comparison records hashes for its profile, all six score tables, and both outputs. A modified verdict or prediction table fails manifest verification.
- The corrected result is **0 of 50 candidates inside the affinity applicability domain** and **33 tied at the highest drug-likeness desirability**. The tie-aware Spearman correlation with the reconstructed legacy composite is **−0.035**.
- This is a retrospective evaluation. The original ranking and docking run remains unverified, and the released tables contain no measured OXTR activity for these candidates.
- **The 33-way tie is about half method and half input set**, and the 50 are the end of a three-stage selection cascade rather than the top 50 of the 7,498-molecule pool. See [the control](#the-selection-effect-control-2026-12-05) before quoting the tie or the provenance chain.
- The judge workflow starts in the [README](README.md#for-judges-the-five-minute-path). The [verdict](verdict.md) records the results, deviations from the original plan, and a reproducible failure case.

## What changed

The hackathon audit updates are in commits `b9df052`, `32b8f2b`, and `f91f74b`.

| Area | Change | Where |
| --- | --- | --- |
| Run provenance | The CLI records the score files it reads and the target product profile. The comparison hashes its Markdown and JSON outputs. The verifier fails on missing recorded files or unhashed outputs. Recursive verification honors `--strict`. | [CLI](oxtr_design_bench/cli.py), [manifest writer](oxtr_design_bench/provenance/manifest.py), [verifier](oxtr_design_bench/provenance/verify.py) |
| Ranking and reporting | Spearman uses tied scores. Candidates with equal desirability share a rank, overlap is reported as a range where a tie crosses a cutoff, and top-k probabilities are omitted when no ranking interval is available. The report distinguishes the stored legacy rank from the reconstructed composite. | [Comparison](oxtr_design_bench/compare.py), [evidence ranking](oxtr_design_bench/triage/evidence.py), [report renderer](oxtr_design_bench/report.py) |
| Evaluation | Top-10 membership ablation is marked exploratory. The original top-50 protocol remains in Git and in `VALIDATION_PLAN.md`. Tier C ablation checks shared ranks. The selectivity counts use cutoffs on inherited predictions and carry no calibrated confidence claim. | [Original plan](VALIDATION_PLAN.md), [verdict](verdict.md), [comparison](oxtr_design_bench/compare.py) |
| Docking and genotype | Replicates pair by conformer ID and duplicate replicate keys raise an error. Missing or insufficient pairs are reported as `NOT RUN` in the candidate checks. Active-state preference in the report is a docking-score heuristic. The genotype audit consumes the released wild-type flags. | [Shortlist ingest](oxtr_design_bench/ingest/shortlist.py), [comparison](oxtr_design_bench/compare.py) |
| BiasNet and profile roles | All three profiles state that the source validation could not resolve carbetocin from oxytocin. Pathway bias is a Tier C flag. Affinity stays a zero-weight flag in the shipped tocolytic profile, with evidence tier recorded per candidate. | [Profiles](tpps/), [README](README.md) |
| Environment and optional tooling | The conda spec already pins PyYAML and pytest. The optional GNINA setup requires a trusted `GNINA_SHA256` and checks it before execution. The offline demo uses neither GNINA nor a cluster. | [Environment](environment/environment.yml), [GNINA setup](slurm/setup_gnina.sbatch) |
| Release documentation | The README, notice, and data notes now describe the committed score bundle, the limits of the historical provenance, and pending licensing. Release scope and outstanding approvals are recorded in the allow-list. | [Notice](NOTICE_TODO.md), [data notes](data/shortlist/README.md), [release record](data/shortlist/RELEASED.txt) |

## How to verify

Use the environment in [environment/environment.yml](environment/environment.yml) and run from the repository root. Use a clean Git checkout for the manifest check. The default comparison writes to `out/compare/`.

```bash
python -m pytest -m "not network"
oxtr-bench compare --out out/compare
oxtr-bench manifest verify out/compare --strict
```

- The handoff run passed **183 offline tests** and deselected one network test. It used the available local environment, which differs from the pinned spec.
- In a clean disposable checkout, the comparison and audit manifests passed strict verification. Separate edits to `out/compare/verdict.md` and `data/shortlist/predicted.csv` each caused verification to fail.
- The offline scientific audit reported `FAIL` for applicability and the size confound, `PARTIAL` for replicates, `WARN` for the genotype null, and `NOT_RUN` for alignment and controls. Those are scientific check outcomes. The manifest checks file integrity.
- The optional GNINA installer still needs a Linux or cluster test.

## The selection-effect control (2026-12-05)

The 33-way tie is the headline number, so it needed a control: is it a property
of the **method** or of the **input set**? Pre-registered in
[VALIDATION_PLAN_control.md](VALIDATION_PLAN_control.md) and committed before any
molecule was drawn; results in [control_verdict.md](control_verdict.md).

**The answer is "about half each", and the stage everyone suspected contributed
nothing.** The share tied at desirability 1.0 runs 34% (unselected 25,000) → 41%
(7,498 pool) → 71% (the 229 that were ranked) → 66% (released 50). Selection
roughly doubles the tie, so the caveat is real — but a third of the *unselected*
library already maxes out every Tier A objective, and the composite ranking step
reduced the tie share rather than raising it.

**Correct the provenance story when you repeat it.** The released 50 are *not*
the top 50 of the 7,498-molecule pool, which is what the repo's own notes
implied. The real cascade is 25,000 generated → 7,498 (drug-likeness filter) →
**229** (an affinity + `Overall_Score` cut) → top 50 by legacy composite. Checked
by exact reproduction of all 50 recorded composite scores against the
229-molecule ranking output in the campaign store — named in
[control_verdict.md](control_verdict.md), which is allow-listed for that purpose
— and 0/50 against the run that ranked the whole pool.

Two things to know before quoting that chain:

- The 229-stage file is named `selective_molecules.csv` but **is not a
  selectivity filter** — only 2 of the 229 are flagged `is_selective`. The exact
  rule is **not recoverable**: 1,871 pool molecules satisfy the same bounds and
  the 229 are a strict subset. The file that recorded it was overwritten four
  hours after the run.
- The **legacy composite is min–max normalised per set**, so it is not a
  per-molecule property. The same molecule scores 0.7888 in the 229 run and
  0.8418 in the 7,498 run, and the two runs used different objective sets (six
  vs five). Never carry a composite score between populations; the control keeps
  the `legacy_*` columns blank wherever the scale is not the one that did the
  selecting.

### If you are replacing the ranking or the metrics

A new ranking method, ADMET-AI endpoints, or a different treatment of SAScore
will all move these numbers. Two things carry over:

- **Re-measure the 34% baseline**, not this shortlist. It is the share of the
  *unselected* 25,000 that maxes out every ranking objective at once, and it is
  the only honest measure of whether a scoring scheme has usable dynamic range.
  A scheme that still ties a third of a generic generated library has not fixed
  the saturation problem. The census is cheap: stored columns reproduce the
  fresh-RDKit answer exactly on the released 50 (33 / 49 / 39).
- **A model prediction does not become Tier A by being better calibrated.** An
  ADMET-AI endpoint is still a prediction, so under this repo's own tier rules it
  is Tier B *at best* and only inside a stated applicability domain. The thing
  that demoted all 50 affinity predictions to Tier C was domain coverage, not
  accuracy, and a new model with no domain check inherits that problem.

### Re-running it

The 150 drawn molecules **are** in the repo, in [data/control/](data/control/),
released under the second sign-off in
[data/shortlist/RELEASED.txt](data/shortlist/RELEASED.txt) — read that note
before reusing them, because it records what was not settled at release. Seed
`20261205`, uniform draws without replacement, released 50 excluded first. The
populations they were drawn from are **not** here: they live in the source
campaign store (`oxtr_biased_agonists/results/production/`), which this
clean-room repo does not contain.

These 150 are not candidates. Nothing in `data/control/` was triaged, docked or
assayed, and no molecule there is proposed for synthesis — they measure what the
library looks like *before* selection.

The leak check needs a deny-list built outside both repos — it does not ship with
one:

```bash
python tools/build_denylist.py --source /path/to/oxtr_biased_agonists \
    --out /path/outside/both/oxtr_denylist.txt
python tools/leak_check.py --denylist /path/outside/both/oxtr_denylist.txt --deep
```

Last run: 25,125 generated molecules on the deny-list; **PASS**, 0 hits across 75
working-tree files and all 32 commits of history.

## Scope of this repository

This repository contains the audit, the evidence-tiered ranking and the released
score tables. It does not contain the generator, the model training code, any
model weights, or the receptor coordinates. Verifying the construct-level claims
about the docked models requires those source files, which are not published here.
