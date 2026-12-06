# ALTERNATIVE implementation: category rules, soft floor, SAscore-only profile

> **This is an alternative, not this repo's pipeline.** Nothing in `oxtr_design_bench/`,
> `tpps/`, `tests/` or `tools/` imports it, and `python -m pytest` does not collect it. The
> pipeline in this repo is main's evidence-tiered ranking, unchanged. This folder holds a
> different way of coding the ranking, kept so the two can be compared and so the work is
> not lost. Every file in it says so in its first lines.

Origin: it was built on this branch, removed from the pipeline at the owner's request to
keep the branch tied to the control figures, and restored here as a separate, labelled
folder. The files are byte-for-byte what was tested at commit `a24b9b4`, plus a five-line
`ALTERNATIVE` banner. One file, `compare.py`, is not copied: see "Why compare.py is an edit" below.

## What differs from the pipeline

| | Pipeline (this repo, main) | This alternative |
|---|---|---|
| Thresholds and modality | Every threshold applies to every molecule | An objective can declare `applies_to` (the modalities its thresholds were derived for). Outside that list the molecule gets tier `NA` on it: not a demotion, not a score of 0, nothing borrowed |
| A molecule with nothing applicable | Not possible | Abstains, and says why |
| A desirability of 0 | Always eliminates the molecule | A **hard** objective still eliminates. A **soft** one (`hard: false`) is lifted to `ranking.soft_floor` (0.05, a judgement), in the score and in the Monte-Carlo stability draws |
| What ranks | QED 0.30, SAscore 0.25, solubility 0.20, TPSA shape 0.25 | **SAscore only**. QED, solubility and TPSA shape (derived from oral small-molecule data) are flags with weight 0 |
| Peptides and other non-oral drugs | Scored on the oral terms (the five peptide controls get 0) | `NA` on the oral terms, so they abstain |
| Candidate category | Not declared | `compare` tells the ranker the 50 are `small_molecule` |
| Hard gates (`mw_max`, `tpsa_max`, `qed_min`, ...) | As shipped | Unchanged. They are rule-of-five-style limits of the same oral origin; whether to keep them is undecided |

The exact difference, line by line, is [diff-from-main.patch](diff-from-main.patch).

## What it measured (from a real run, not from the pipeline)

On the 50 released candidates, run with `run_alt.py compare` and set beside main's run:

| | Evidence-tiered (main) | This alternative |
|---|---|---|
| Ranking terms | 4 | 1 (SAscore) |
| Tied at rank 1 | 33 | 39 |
| Ranked below the tie | 17 | 11 |
| Distinct scores | 17 | 12 |
| Inside the affinity domain | 0 of 50 | 0 of 50 |
| Spearman vs legacy | -0.035 | -0.267 |

![The same 50 candidates under the legacy composite, main's evidence-tiered ranking, and the category-rules alternative](figures/ranking-comparison-three-way-pipeline.svg)

- It separates the candidates less than main does. That is the cost of not ranking on terms
  the project cannot defend for these molecules, not a finding that it is better or worse.
  No measured OXTR activity exists for the 50, so no ranking here is shown to be better.
- **Cross-check.** The pipeline repo computes the same SAscore-only ranking independently as
  row C03 of the 14-way comparison (`oxtr_design_bench/triage/combos.py`). The two agree
  exactly: 39 tied, 12 distinct scores, rho -0.267. That is why the README can show the
  SAscore-only column without this code.
- **Controls** (`run_alt.py controls`, 16 named controls): the 11 small molecules are
  ranked; the 5 peptides (oxytocin, carbetocin, atosiban, barusiban, vasopressin) abstain
  as not applicable. Its tests show what the rule prevents: with `applies_to` removed, the
  peptides get SAscore desirabilities of 0.24 to 0.33, a plausible-looking number that
  means nothing for a peptide.
- **The 0.05 floor never fires** on these controls or the 50 under SAscore-only ranking, so
  it is inert here and exists for when a second soft term is added.

## How to run it

All commands run from the repo root. Each copies the repo to a scratch directory, lays
`overlay/` over the copy, and runs there. The working tree is never modified.

```bash
python alternatives/category_rules/run_alt.py check      # is the overlay current with the repo?
python alternatives/category_rules/run_alt.py test       # main's tests plus the alternative's (252 pass; 240 pass and 12 skip without the local released-50 ADMET table)
python alternatives/category_rules/run_alt.py compare    # -> out/alt_category_rules/compare/
python alternatives/category_rules/run_alt.py controls   # the 16 named controls under the alternative
python alternatives/category_rules/run_alt.py figure     # rebuilds figures/ranking-comparison-three-way-pipeline.svg
python alternatives/category_rules/run_alt.py patch      # rewrites diff-from-main.patch
```

The scratch copy has no git state, so a `compare` run here writes a manifest that
`oxtr-bench manifest verify` cannot vouch for. This is an exploration, not a reportable run.

## Files

| Path | What it is |
|---|---|
| `overlay/oxtr_design_bench/tpp.py` | Adds `applies_to`, `hard`, `ranking.soft_floor` and their validation |
| `overlay/oxtr_design_bench/triage/evidence.py` | The `NA` tier, abstention reason, floors in the score and the stability draws |
| `edits.json` | Two exact text replacements to main's `compare.py` that pass the candidate category (applied in the scratch copy; the file itself is not copied here) |
| `overlay/oxtr_design_bench/triage/control_check.py` | New: ranks the named controls under a profile |
| `overlay/tpps/*.yaml` | The three profiles with the oral terms as flags and SAscore as the only ranking term |
| `overlay/tests/` | `test_tpp.py` and `test_evidence_ranking.py` (main's tests plus the alternative's) and the new `test_soft_floor.py` |
| `run_alt.py`, `BASE.json`, `diff-from-main.patch` | The runner, the hashes of the main files it replaces, and the exact difference |
| `make_three_way_figure.py`, `figures/` | The two-run figure above |

## Keeping it honest

- **Stale-base guard.** The overlay replaces seven of main's files wholesale and edits an
  eighth (`compare.py`). `BASE.json` records the sha256 of all eight. If main changes any of
  them, `run_alt.py` refuses to run (and
  `check` exits non-zero) rather than silently undoing main's change in the scratch copy.
  To refresh: port main's change into the overlay file (or into `edits.json`) by hand,
  update `BASE.json`, then run `run_alt.py patch`.
- **Why compare.py is an edit.** Main's `compare.py` names two released candidates, because
  predictions about them were pre-registered, and the repo's leak check allows those names
  only in `compare.py` itself. A copy of the file anywhere else would repeat them outside
  the allow-list. So the alternative stores only the lines it changes, and the runner
  applies them to main's file in the scratch copy.
- **Not a recommendation.** Adopting it would change how the pipeline ranks and would drop
  three terms that main ranks on. That is a decision for the project, not something this
  folder makes.
- **Known gaps.** Peptides and other non-oral drugs abstain and have nothing to be ranked
  on instead, because no sourced thresholds exist for them (see `notes.md` section K).
  SAscore ties 39 of the 50. The hard gates are still oral in origin.
