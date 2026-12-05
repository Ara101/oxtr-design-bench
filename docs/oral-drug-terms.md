# Oral-drug terms: what they are, where they came from, and what they do not cover

Kept apart from the README on purpose. The project is not focused on oral drugs, so
this material is reference for the four ranking terms that were built on oral
small-molecule data. Nothing here was deleted from the ranking; it was moved out of
the main comparison so the comparison can stay short.

## The four terms

| Term | Weight | Derived from | Source (see notes.md section A) |
|---|---|---|---|
| `qed` | 0.30 | 771 oral small-molecule drugs | Bickerton et al., Nat Chem 2012 |
| `synthetic_accessibility` | 0.25 | Fragment-frequency score | SAscore (Ertl & Schuffenhauer) |
| `aqueous_solubility` | 0.20 | Small-molecule solubility data (ESOL) | Delaney 2004, not read (paywalled) |
| `oral_absorption_shape` | 0.25 | Rat oral bioavailability, small molecules | TPSA rule, Veber 2002, not read (paywalled) |

QED's authors say other routes need their own reference sets. SAscore does not depend on
route; the other three do.

## Caveat that matters for the 50 candidates

The ranker is told the 50 candidates are `small_molecule`, and the four terms apply to
that class. **Small molecule is not the same as oral.** Nobody has shown the 50 are meant
to be taken by mouth, so these four terms describe "looks like an oral small-molecule
drug", which is a weaker statement than "is a good candidate".

## Category rules on this branch

- `applies_to` on an objective lists the modalities its thresholds were derived for.
  Outside that list the objective is NOT APPLICABLE: not scored 0, not scored on a
  borrowed threshold. A molecule with nothing applicable abstains and says why.
- `hard: false` plus `ranking.soft_floor` (0.05) stops one poor soft term from
  eliminating a molecule. The floor is a judgement, not a measurement.
- Reproduce on the 14 named controls:
  `python3 -m oxtr_design_bench.triage.control_check --tpp tpps/labor_induction.yaml`

## What happens to peptides

With the rules removed from the profile, oxytocin, carbetocin, atosiban, barusiban and
vasopressin all score 0 on the four terms and tie at rank 10. With the rules they abstain.
That is a gap: no sourced thresholds exist for peptides or other non-oral drugs
(notes.md section K), so there is currently nothing to rank them on instead.
`tests/test_soft_floor.py` checks both behaviours.

## Floor sensitivity (controls only)

Moving the floor from 0.01 to 0.20 leaves the top six small-molecule controls in place;
TC OT 39 and L-368,899 swap at 0.20. The 50 candidates have no zero scores, so the floor
never fires on them.
