# OXTR Design Bench handoff

## High-level summary

- The hackathon MVP is an offline audit and ranking comparison using the 50 released OXTR candidates. It tests whether the available evidence can support a shortlist decision.
- The current comparison records hashes for its profile, all six score tables, and both outputs. A modified verdict or prediction table fails manifest verification.
- The corrected result is **0 of 50 candidates inside the affinity applicability domain** and **33 tied at the highest drug-likeness desirability**. The tie-aware Spearman correlation with the reconstructed legacy composite is **−0.035**.
- This is a retrospective evaluation. The original ranking and docking run remains unverified, and the released tables contain no measured OXTR activity for these candidates.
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

## Original repo work still open

- Trace the historical shortlist with one reproducible run of counter-screening, ranking, and docking using the same pinned model set. The bench manifest covers the new analysis of the released tables. Source receptor files are needed to verify the five-model and E339K construct claims.
- Update the original BiasNet wording and regenerate Figures 8–10, the manuscript, captions, and deck in the source repository. The bench has no figure builders or manuscript generators.
- In the source repo, pin the test environment, fix the verifier’s accidental failures, and gate image publishing on tests and provenance checks. Pin workflow actions and container bases, and verify installer checksums.
- Confirm licensing and distribution terms with the responsible parties. Preserve and review any Git history of interest before cleanup. History cleanup and branch protection belong in the original repository workflow.
