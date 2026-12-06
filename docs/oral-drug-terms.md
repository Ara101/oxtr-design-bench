# Oral-drug terms: what they are, where they came from, and what they do not cover

Kept apart from the README on purpose. The project is not focused on oral drugs, so
three of the four terms that ranked on main, which were built on oral small-molecule
data, no longer rank on this branch. They are still computed and reported as flags
with zero weight. Only `synthetic_accessibility` ranks.

## The four terms (on this branch: SAscore ranks, the other three are flags)

| Term | Weight | Derived from | Source (see notes.md section A) |
|---|---|---|---|
| `qed` | 0 (was 0.30) | 771 oral small-molecule drugs | Bickerton et al., Nat Chem 2012 |
| `synthetic_accessibility` | 1.0 (was 0.25) | Fragment-frequency score | SAscore (Ertl & Schuffenhauer) |
| `aqueous_solubility` | 0 (was 0.20) | Small-molecule solubility data (ESOL) | Delaney 2004, not read (paywalled) |
| `oral_absorption_shape` | 0 (was 0.25) | Rat oral bioavailability, small molecules | TPSA rule, Veber 2002, not read (paywalled) |

QED's authors say other routes need their own reference sets. SAscore does not depend on
route; the other three do. SAscore was fitted on drug-like small-molecule fragments, so
it is not meaningful for peptides either.

## Caveat that matters for the 50 candidates

The ranker is told the 50 candidates are `small_molecule`. **Small molecule is not the
same as oral.** Nobody has shown the 50 are meant to be taken by mouth, so the three
oral-derived terms describe "looks like an oral small-molecule drug", which is a weaker
statement than "is a good candidate". That is why they no longer rank.

## Effect of dropping them, measured on the 50

| | Evidence-tiered (main) | Domain-aware (this branch) |
|---|---|---|
| Ranking terms | 4 | 1 (SAscore) |
| Tied at rank 1 | 33 | 39 |
| Distinct scores | 17 | 12 |
| Spearman vs legacy | -0.035 | -0.267 |

The ranking separates the candidates less than before. That is the honest cost of not
ranking on terms the project cannot defend for these molecules.

The hard gates (`mw_max`, `clogp_max`, `hbd_max`, `hba_max`, `tpsa_max`, `qed_min` and
the like) are rule-of-five-style limits of the same oral origin. They were **not**
changed and still gate the small-molecule class; whether to keep them is a separate
decision.

## Category rules on this branch

- `applies_to` on an objective lists the modalities its thresholds were derived for.
  Outside that list the objective is NOT APPLICABLE: not scored 0, not scored on a
  borrowed threshold. A molecule with nothing applicable abstains and says why.
- `hard: false` plus `ranking.soft_floor` (0.05) stops one poor soft term from
  eliminating a molecule. The floor is a judgement, not a measurement.
- Reproduce on every named control (16 in the controls file: 5 peptides and 11 small molecules):
  `python3 -m oxtr_design_bench.triage.control_check --tpp tpps/labor_induction.yaml`

## What happens to peptides

With the category rule removed, oxytocin, carbetocin, atosiban, barusiban and vasopressin
get SAscores of about 5.7 to 6.0 and desirabilities of 0.24 to 0.33, a plausible-looking
number that means nothing for a peptide. (Under main's four oral terms, the same five
scored 0 each.) With the rule they abstain.
That is a gap: no sourced thresholds exist for peptides or other non-oral drugs
(notes.md section K), so there is currently nothing to rank them on instead.
`tests/test_soft_floor.py` checks both behaviours.

## Floor sensitivity

With SAscore as the only ranking term, no control and none of the 50 candidates reaches a
zero, so the 0.05 floor never fires. It is inert on this data and is kept for when a
second soft term is added.
