# Control: is the 33-way tie a property of the method or of the input set?

- pre-registered in [VALIDATION_PLAN_control.md](PLAN_control.md), committed at `d273bb3` **before any molecule was drawn**
- seed `20261205`; one seeded permutation per population; 0 parse failures in any draw
- **answer: both, in roughly equal measure — and not at the stage that was suspected**

**The 150 drawn structures are released**, in [data/control/](../data/control),
under the second sign-off in
[data/shortlist/RELEASED.txt](../data/shortlist/RELEASED.txt). The
pre-registration's first pass called for aggregates only and made release
conditional on the tie proving *largely* a selection artifact; the control found
roughly half, so this is a broader release than the pre-registered trigger. The
owner elected to proceed so that the control is independently checkable rather
than resting on reported aggregates. `validation/PLAN_control.md` is **not**
edited to match — it stands as committed, and the divergence is recorded in the
allow-list.

## What the released 50 were actually selected from

The commissioning premise was that the 50 are the top 50 by legacy composite out
of the 7,498-molecule filtered pool, differing from it "only by the legacy
composite ranking." They are not. Three stages separate the generated set from
the released 50:

| stage | n | what it selects on |
|---|---|---|
| generated | 25,000 | — |
| bioavailability / drug-likeness filter | 7,498 | drug-likeness |
| an affinity + RL-score cut | **229** | OXTR affinity and `Overall_Score` |
| top 50 by legacy composite | 50 | the six-objective composite |

Verified by exact value match and set containment: all 50 released SMILES sit in
the 229, and their `legacy_composite_score` reproduces that run's
`composite_score` 50/50 (48 exact, 2 differing in the 6th decimal). Against the
separate run that ranked all 7,498, they match 0/50.

**Two provenance cautions about the 229-molecule stage**, which matter because it
turns out to be the decisive one:

- Its ranking report names its input `selective_molecules.csv`, but it is **not a
  selectivity filter**: only 2 of the 229 are flagged `is_selective`, against 55
  in the pool as a whole. The 229 are bounded below on `OXTR_Affinity` (≥ 6.719)
  and `Overall_Score` (≥ 2.775) — affinity and RL-score criteria.
- Those bounds are **necessary but not sufficient**: 1,871 pool molecules satisfy
  them and the 229 are a strict subset. **The exact rule that produced the 229 is
  not recoverable from the artifacts on disk**, and the file that would have
  recorded it was overwritten after the run (now 55 rows, written four hours
  later). The 229 survive in full only inside the ranked output.

## The numbers

Tier A desirability throughout — qed 0.30, synthetic_accessibility 0.25,
aqueous_solubility 0.20, oral_absorption_shape 0.25, weighted geometric mean, the
bench's own curves and aggregator. Tier B is empty for every molecule here, as it
was for the 50. The method was validated against the published result before the
draw: it reproduces [verdict.md](verdict.md)'s "33 candidates tied at 1.0"
exactly — 33 at d = 1.0000, 35 tied in all.

> Re-verified against the merged tree. The `tpps/tocolytic.yaml` desirability
> breakpoints, shapes and weights are byte-for-byte unchanged by the README /
> tie-handling work that landed during this control; `desirability_scores` and
> `weighted_geometric_mean` are unchanged too. Every number below reproduces
> identically before and after that merge.

**Pre-registered draws of 50:**

| | gen 50 | pool 50 | 229-set 50 | released 50 |
|---|---|---|---|---|
| QED ≥ 0.70 | 37/50 (74%) | 45/50 (90%) | 49/50 (98%) | 49/50 (98%) |
| SAScore ≤ 3.0 | 41/50 (82%) | 50/50 (100%) | 45/50 (90%) | 39/50 (78%) |
| **tied at d = 1.0000** | **16/50 (32%)** | **21/50 (42%)** | **36/50 (72%)** | **33/50 (66%)** |
| median desirability | 0.9712 | 0.9894 | 1.0000 | 1.0000 |

**Full-population census** — the same quantities over every molecule, with no
sampling error. Reported alongside the draws so the draw cannot be dismissed as
unlucky; the two agree within 2 points everywhere except SAScore in the pool.

| | gen 25,000 | pool 7,498 | 229-set | released 50 |
|---|---|---|---|---|
| QED ≥ 0.70 | 74% | 90% | 96% | 98% |
| SAScore ≤ 3.0 | 89% | 92% | 87% | 78% |
| **tied at d = 1.0000** | **34%** | **41%** | **71%** | **66%** |
| median desirability | 0.9681 | 0.9800 | 1.0000 | 1.0000 |

## Pre-registered predictions

| id | prediction | observed | holds |
|---|---|---|---|
| C1 | QED ≥ 0.70 share ≤ 78% in each draw | gen 74%; **pool 90%**; **229-set 98%** | **partly** — gen only |
| C2 | d = 1.0000 share ≤ 46% in each draw | gen 32%; pool 42%; **229-set 72%** | **partly** — gen and pool |
| C3 | all five peptides in the bottom five; small-molecule median > peptide median | peptides are the bottom five, all at d = 0.0000; medians 0.7787 vs 0.0000 | **YES** |

> C3 was pre-registered over the **14** controls then in the repo (5 peptides, 9
> small molecules). Two further independent antagonists — SSR-126768A and
> L-371,257 — were sourced from PubChem and added afterwards, taking the set to
> **16**. C3 is reported above on the pre-registered 14 and **holds identically
> on all 16**: the peptides are still the bottom five at d = 0.0000 and the
> small-molecule median is still 0.7787. The addition strengthened the
> conclusion rather than changing it, because L-371,257 is `structure_conflict:
> none` and scores 0.9416, taking the load-bearing controls from two to three.
> `validation/PLAN_control.md` is not edited to match; it stands as committed.
| C4 | both shares monotone non-decreasing along gen → pool → 229 → 50 | QED 0.74 ≤ 0.90 ≤ 0.96 ≤ 0.98 holds; **tie share 0.34 ≤ 0.41 ≤ 0.71 > 0.66** | **partly** — QED only |

C1 and C2 failing on the later populations is the finding, not a
disappointment: it says the concentration of drug-likeness is already complete
*before* the legacy composite runs.

## What it means for the 33-way tie

**1. The tie is substantially a selection artifact.** The share at d = 1.0000
rises from 34% in the unselected generated library to 66% in the released 50 —
roughly a doubling. The handoff's hypothesis is confirmed in direction and
magnitude.

**2. But the legacy composite ranking is not what caused it.** C4's failure
localizes the stage: the tie share is 71% in the 229 and 66% in the 50 drawn from
it. The final ranking step did not concentrate drug-likeness at all — it very
slightly *reduced* it. The concentration happens upstream, in the drug-likeness
filter (34% → 41%) and above all in the affinity/RL cut (41% → 71%). That cut
raises drug-likeness because `Overall_Score` embeds it: pool molecules with
`Overall_Score` ≥ 3.0 have median QED 0.883, against 0.813 below 2.5. So the
ceiling was inherited, not created by the composite the comparison was about.

**3. A third of the unselected library already maxes out every Tier A
objective.** 34% of 25,000 generated molecules — subject to no drug-likeness
selection whatsoever — sit at d = 1.0000. That part of the tie is a property of
the *method*: four curves whose saturation points are loose enough that a third
of a generic generated library clears all of them at once. Selection roughly
doubles it; it does not create it.

So the honest decomposition of the 66%: **about half is the desirability curves
saturating, about half is the selection cascade.** Neither explanation alone is
right, and the stage the handoff suspected contributed nothing.

**4. "Selected on drug-likeness" is not uniform across Tier A.** SAScore runs the
other way: 89% of generated molecules are at SAScore ≤ 3.0, against 78% of the
released 50. The released candidates are *harder to synthesise* than a random
generated molecule, and the 229-set stage is where that reverses (92% → 87% →
78%). The cascade selected for affinity and drug-likeness and paid for it in
synthesizability. So "the set was pre-selected on the signal the redesign scores
it with" is true of QED and false of SAScore.

**5. The thresholds encode oral-small-molecule character, as documented.** C3
holds cleanly. All five peptides score d = 0.0000 — a hard zero, so the geometric
mean eliminates them — while scoring 830–1084 Da on curves fitted to oral small
molecules. Oxytocin and carbetocin are in routine obstetric use; the scale says
nothing about whether they work. This is the limitation already stated in the
README and `tpps/tocolytic.yaml`, now with evidence behind it.

Critically, **the three controls that carry any weight all score well**:
nolasiban d = 1.0000, L-371,257 d = 0.9416 and cligosiban d = 0.9215 — the
controls that are both structurally independent of the co-crystals and
size-matched to the candidates, and the closest real-world match to the oral
antagonist the `tocolytic` TPP describes. The scale is therefore **not mis-set
for the molecule class the TPP asks for** — which is the one way C3 could have
been bad news.

| # | control | modality | direction | conflict | MW | d |
|---|---|---|---|---|---|---|
| 1 | **nolasiban** | small_molecule | antagonist | none | 338.41 | **1.0000** |
| 2 | **L-371,257** | small_molecule | antagonist | none | 507.59 | **0.9416** |
| 3 | **cligosiban** | small_molecule | antagonist | none | 419.84 | **0.9215** |
| 4 | epelsiban | small_molecule | antagonist | scaffold_analog | 518.66 | 0.8568 |
| 5 | LIT-001 | small_molecule | agonist | none | 531.69 | 0.8092 |
| 6 | retosiban | small_molecule | antagonist | *cocrystal_inactive* | 494.59 | 0.7787 |
| 7 | TC OT 39 | small_molecule | agonist | none | 600.79 | 0.7577 |
| 8 | L-367,773 | small_molecule | antagonist | none | 510.70 | 0.7137 |
| 9 | SSR-126768A | small_molecule | antagonist | none | **604.53** | 0.5161 |
| 10 | L-368,899 | small_molecule | antagonist | none | 554.78 | 0.4290 |
| 11 | WAY-267464 | small_molecule | agonist | none | 581.68 | 0.4240 |
| 12–16 | oxytocin\*, carbetocin, atosiban, barusiban, vasopressin | peptide | — | \*cocrystal_active | 830–1084 | 0.0000 |

> Controls are scored over **three** Tier A objectives (qed, synthetic
> accessibility, TPSA), not four: ESOL is never computed in this repo — it is
> carried from the campaign store, which does not contain the controls. The
> pre-registration forbids substituting a different solubility model, so the
> objective set was restricted and the same restriction applied to both sides
> (released-50 median on the same three objectives: 1.0000). The eleven
> small-molecule controls span 338–605 Da and overlap the candidates' range,
> which is what the peptide-only control set could not do — the audit's
> `controls` check reports NOT RUN precisely because of that 330 Da gap.

**SSR-126768A is a finding about the gates, not about the compound.** At 604.53
Da it fails the `tocolytic` profile's own `mw_max` of 600.0 — by 4.5 Da — so the
pipeline would refuse a compound that is a potent (Ki 0.44 nM), orally active,
OXTR-selective antagonist which delayed parturition in rats. It is kept in the
`none` group because that group is about structural independence from the
co-crystals, not about passing gates, and hiding it would hide the gate's
behaviour. A hard cutoff at a round number will do this; the number is a
drug-likeness convention, not a tocolytic threshold, exactly as the Tier A
breakpoints are.

(TC OT 39, at 600.79 Da, is *not* a counterexample: it is a control for the
`labor_induction` and `pph_heat_stable` profiles, whose `mw_max` is 650.0, and
it passes there.)

**L-371,257 also sharpens the V1aR problem.** Its human OXTR Ki is 4.6 nM with
>800-fold selectivity over human V1aR and V2R, but its **rat** V1aR Ki is 3.7 nM
— essentially no selectivity in rat. The margin this profile treats as the
clinical question is therefore species-dependent in the one reference compound
where both numbers are published, which is worth holding next to the
non-reproducible V1aR screen in `validation/verdict.md`.

## Does `validation/verdict.md` need a stated limitation?

**Yes**, and it has one as of this commit. The necessary claim is narrow: the 50
are a selected set, about half of the 33-way tie is attributable to that
selection, and the selection happened upstream of the composite the comparison
was about.

It does not weaken the pre-registered findings in
[VALIDATION_PLAN.md](PLAN.md). P3 (nothing in domain — `validation/verdict.md`
still reports 0 of 50), P7 (the selectivity-margin arithmetic) and P8 (genotype
effects within noise) do not depend on the desirability spread at all. Nor does
it touch the manifest-integrity result.

What it does qualify is any reading of the redesigned ranking as
*discriminating*. With 33 of 50 sharing first place, that ranking is one bucket
and a display convention — which `validation/verdict.md` already says. This control explains
why the bucket is that large, and separates the half that is the method from the
half that is the input.

**It also closes an open item.** `validation/verdict.md` states that "the source shortlist
cannot be traced to a matching committed ranking run." It can now: the run is
`ranked_candidates_20260522_131227.csv` in the campaign store, matched by exact
reproduction of all 50 `legacy_composite_score` values. What remains untraceable
is one step further back — the rule that chose the 229 molecules that run ranked.
That is a narrower and more accurate statement of the provenance gap than "cannot
be traced," and `validation/verdict.md` has been updated to say so.

## When the metrics change

A new ranking method, ADMET-AI endpoints, or a different treatment of SAScore
will all change these numbers, and the saturation share is the thing to
re-measure. **The 34% baseline is the number that matters**: the share of the
*unselected* 25,000 that maxes out every ranking objective at once. A scoring
scheme with useful dynamic range should put that figure far below 34%, and any
new Tier A objective should be checked against the generated library before it is
trusted to rank the selected one. The census method here is cheap to re-run —
stored columns reproduce the fresh-RDKit answer exactly on the released 50 (33,
49, 39).

Note also that an ADMET-AI endpoint is a *model prediction*, which under this
repo's own tier rules lands in Tier B at best and only inside a stated
applicability domain — it does not become Tier A by being better calibrated.
