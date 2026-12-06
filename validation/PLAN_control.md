# Validation plan — the selection-effect control (pre-registered)

**Committed before any molecule was drawn.** Check it: this file's commit
precedes the commit that adds `validation/control_verdict.md`, and the run manifest beside
the results records the code commit and the seed it ran at.

This is an **additive** control. It does not revise
[VALIDATION_PLAN.md](PLAN.md); P1–P8 and every number in
[verdict.md](verdict.md) stand as committed. Nothing here re-runs or re-scores
the 50-candidate comparison.

## The question

[verdict.md](verdict.md) reports **33 of 50 candidates tied at desirability
1.0000**, the largest tie group in the redesigned ranking. The tie could be a
property of the *method* — desirability curves that saturate too early — or a
property of the *input set*, which was selected on drug-likeness before the
redesign ever scored it. In the released 50:

| | count |
|---|---|
| QED ≥ 0.70 (where `larger_is_better` saturates at d = 1.0) | 49 / 50 |
| SAScore ≤ 3.0 (where `smaller_is_better` saturates) | 39 / 50 |
| tied at Tier A desirability 1.0000 | **33 / 50** |

A uniform random draw from the unselected population settles it. Nothing in
`validation/verdict.md` currently states this limitation, and it is the most obvious hole
in the headline result.

## Correction to the premise: what actually selected the 50

The handoff that commissioned this control assumed the released 50 were the top
50 by legacy composite **out of the 7,498-molecule filtered pool**, and that the
pool therefore "differs from the top-50 only by the legacy composite ranking."
That is not what happened. Verified against the source campaign store before any
draw:

| stage | n | file in the campaign store |
|---|---|---|
| generated | 25,000 | `filtered/bioavailability_all.csv` |
| passed the bioavailability / drug-likeness filter | 7,498 | `filtered/bioavailability_pass.csv` |
| passed the selectivity filter → **ranking input** | **229** | `ranked/ranked_candidates_20260522_131227.csv` |
| top 50 by legacy composite → released | 50 | `data/shortlist/candidates.csv` |

Evidence, each checked by set containment or exact value match:

- All 50 released SMILES appear in the 229-row file, and their
  `legacy_composite_score` reproduces that run's `composite_score` **50/50** (48
  exact; `rank34` and `rank37` differ only in the 6th decimal, by rounding).
- Against the separate run that ranked all 7,498 (`ranked_candidates_20260522_025437.csv`)
  the released scores match **0/50**. That run is not the one that selected them.
- `229 ⊂ 7,498 ⊂ 25,000`, and `released ⊂ 229`. The 7,498 figure and the
  "~24,950" in `RELEASED.txt` both reconcile exactly (25,000 − 50 = 24,950).

So **three** selection stages separate the generated set from the released 50,
not one. Each population below isolates a different one, which is why the
control draws from all three rather than from the pool alone:

- **229 selective set** — isolates the legacy composite ranking alone.
- **7,498 filtered pool** — the selectivity filter *and* the ranking.
- **25,000 generated set** — the whole cascade, including the drug-likeness
  filter. This is the only population in the campaign that was never
  drug-likeness filtered, and therefore the only one that can show whether the
  desirability curves saturate on generic generated molecules.

The handoff explicitly forbade drawing from the 25,000, on the premise above.
With the premise corrected, excluding it would leave the drug-likeness filter —
the prime suspect for a QED ceiling — untested. The release owner authorised all
three on 2026-12-05.

## Procedure, fixed in advance

**Seed: `20261205`.** Recorded here, in each CSV's header comment, and in the run
manifest. One seeded permutation per population.

**Draw: uniform random, without replacement, and nothing else.** Specifically
not: stratified by MW, scaffold or property bin; not clustered or
diversity-selected (no MaxMin, no Butina, no scaffold picking); not filtered on
QED, SAScore, PAINS or any property; not sorted and sliced; not hand-picked.
Every one of those is a reasonable-sounding improvement that silently answers a
different question. If a property-based choice looks warranted once the numbers
are in, it is not — the uniform draw is reported and the temptation noted.

**Exclusion.** The 50 released molecules are removed from each population
*before* drawing. Expected removal: exactly 50 from each (verified: all three
contain all 50). If any population removes a number other than 50, that is
reported rather than worked around. Available after exclusion: 179 / 7,448 /
24,950.

**The 229 draw takes 50 of 179 available — 28% of the set.** That is a large
sampling fraction and makes it the weakest of the three as a "random comparator";
it is reported with that caveat attached, and it is still the only population
that isolates the ranking step.

**Parse failures.** A drawn molecule that fails to parse in RDKit is not silently
dropped and not quietly replaced by a fresh sample. The failure count is
recorded, and replacements are taken by continuing down the *same seeded
permutation*.

**Identifiers.** `sel0001…`, `pool0001…`, `gen0001…`. The `rank01..rank50`
namespace is not reused; the leak-check deny-list keys on those identifiers.

**Properties.** `mw, clogp, tpsa, hbd, hba, rotatable_bonds, qed, sascore`
recomputed with RDKit through `oxtr_design_bench/modality/small_molecule.py`,
which is how the released 50's values were produced — verified: fresh RDKit
reproduces the released `qed` 50/50 and the bench's `modality.sascore()`
reproduces the released `sascore` 50/50. `logs` is ESOL, carried from the
campaign store (populated for all three populations, 0 blanks), as it was for
the released 50. No substitute solubility model.

**Desirability** is computed with the bench's own TPP curves and
`weighted_geometric_mean`, over the four Tier A objectives only — qed 0.30,
synthetic_accessibility 0.25, aqueous_solubility 0.20, oral_absorption_shape
0.25. Validated before the draw: it reproduces `validation/verdict.md`'s released-50 result
exactly — 33 at d = 1.0000, 35 tied in all, largest group 33. Tier B is empty for
every molecule here for the same reason it was for the 50 (nothing is in any
model's applicability domain), so the comparison is Tier-A-to-Tier-A.

### Legacy scores: carried only where they are the same scale

The legacy composite is **min–max normalised across whatever set it is run
over**, so it is not a per-molecule property at all. The same molecule scores
0.7888 in the 229 run and 0.8418 in the 7,498 run. The two runs also used
different objective sets — six objectives including `pChEMBL_OXTR` and
`min_selectivity` for the 229, five objectives using the `OXTR_Affinity` RL
proxy and no selectivity term for the 7,498.

Therefore:

- `legacy_final_rank` / `legacy_composite_score` are filled **only** for the 229
  draw, where they come from the same run on the same scale that selected the
  released 50. Those molecules were scored by that composite and simply did not
  place; ranks 51–229 are informative and are kept.
- For the 7,498 draw the figures from the other run are carried in **separately
  named** columns (`alt_composite_20260522_025437`,
  `alt_final_rank_20260522_025437`) so that nothing is discarded and nothing is
  conflated. The canonical `legacy_*` columns stay blank.
- For the 25,000 draw both stay blank: no legacy composite was ever computed over
  that population.

Nothing is recomputed or back-filled. A reconstructed legacy score is not the one
that did the selecting.

## "Materially lower" — stated numerically before running

**At least 20 percentage points** below the released-50 share. So:

| quantity | released 50 | a population "materially lower" means |
|---|---|---|
| QED ≥ 0.70 | 49/50 = 98% | ≤ 78% |
| tied at d = 1.0000 | 33/50 = 66% | ≤ 46% |

SAScore ≤ 3.0 (39/50 = 78%) is reported for all populations but carries no
prediction; it is context for the QED and tie numbers.

## Predictions, stated in advance so they can be wrong

- **C1.** In each of the three draws, the share with **QED ≥ 0.70 is ≤ 78%** —
  at least 20 points below 49/50. Stated per population; it may hold for the
  25,000 and fail for the 229, and that pattern would itself be the finding.
- **C2.** In each of the three draws, the share **tied at desirability 1.0000 is
  ≤ 46%** — at least 20 points below 33/50.
- **C3.** Among the 14 reference controls, **all five peptides fall in the bottom
  five** by Tier A desirability, and the **median desirability of the nine small
  molecules exceeds the median of the five peptides**.
- **C4.** Both shares — QED ≥ 0.70 and tied at d = 1.0000 — are **monotone
  non-decreasing** along `25,000 → 7,498 → 229 → released 50`. This is the
  cascade reading: each selection stage should push the set further up the
  desirability curves. If it is not monotone, the stage that breaks it is where
  the ceiling does *not* come from.

**C3 is a sanity check, not a finding.** The peptides are injectable ~1,000 Da
drugs scored on an oral-small-molecule scale. They *should* score badly, and
several are approved or clinically effective — oxytocin and carbetocin are in
routine obstetric use. If they score badly while the oral small molecules score
well, it confirms the Tier A thresholds encode "looks like an oral small
molecule" rather than "works as an OXTR drug," which the README and
`tpps/tocolytic.yaml` already state as a limitation and which would now have
evidence behind it.

If the peptides score *well*, something is wrong with the desirability curves.
If the small molecules score *badly* — particularly **nolasiban** and
**cligosiban**, the two controls that are both structurally independent of the
co-crystals *and* size-matched to the candidates, and the closest real-world
match to what the `tocolytic` TPP asks for — then the thresholds are mis-set,
and that is a finding about the TPP rather than about the candidates. Any
PASS/FAIL claim about this desirability scale rests on those two; `oxytocin`
(7QVM) and `retosiban` (6TPK) are the co-crystal ligands and can never carry
one.

## Reporting, and what would change it

**Aggregate statistics only in the first pass.** Counts, shares and medians are
not structures. The control's job is to qualify the headline result, and a caveat
does not need the same verifiability as a primary claim. The repo already follows
this pattern: generated molecules are recorded as a salted hash plus aggregate
properties unless `--keep-structures` is passed.

**The exception, fixed in advance:** if the control shows the tie is *largely* a
selection artifact, it stops being a caveat and becomes a central finding about
the project's own headline number — at which point it must be independently
checkable, and the drawn structures should be released. That requires an explicit
amendment to `data/shortlist/RELEASED.txt`, signed off by the release owner, not
a quiet widening of scope. Publication is irreversible.

## What this control cannot establish

It cannot show the redesigned ranking finds better molecules; nothing here is
assayed either. It cannot distinguish "the curves saturate too early" from "the
thresholds are right and these molecules are genuinely drug-like" — only where in
the cascade the saturation enters. And a selection effect in the input set does
not make the redesign's *other* findings wrong: P3 (nothing in domain), P7 (the
2σ selectivity arithmetic) and P8 (genotype effects within noise) do not depend
on the desirability spread at all.
