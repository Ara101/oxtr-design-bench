# Validation plan — pre-registered

**Committed before either ranking procedure was run against the shortlist.**
Check it: this file's commit precedes the commit that adds `validation/verdict.md`, and the
run manifest beside the results records the code commit it ran at.

The point of pre-registration is narrow and worth stating plainly. Every metric
below could be chosen *after* seeing the results in a way that flatters the
redesign — pick the k where overlap looks worst, report ρ only if it is low,
define "survivor" to suit. Fixing them in advance is what makes the comparison
evidence rather than advocacy. Where a prediction below turns out wrong, the
wrongness is reported, not the metric changed.

## What is being compared

The same 50 molecules, ranked twice:

- **Legacy** — the source project's fixed-weight linear composite over six
  predicted properties: OXTR affinity ×2.0, Gq-bias ×2.0, vasopressin
  selectivity ×1.5, drug-likeness ×1.0, overall RL score ×1.0,
  synthesizability ×0.5. Each term min–max normalised across the set.
  Reimplemented in `oxtr_design_bench/triage/legacy.py` for this comparison
  only; it is never used as a fallback.
- **Redesigned** — evidence-tiered: desirability aggregation (geometric mean)
  plus Pareto non-dominated sorting over Tier A/B objectives only, with Tier C
  objectives restricted to gates and flags, and Monte-Carlo rank stability.
  `oxtr_design_bench/triage/evidence.py`.

## The six metrics

1. **Spearman ρ** between the two orderings, over the molecules both procedures
   rank. Reported with the number of molecules it is computed over, because ρ
   over a handful means little.
2. **Top-k overlap** at k = 5, 10, 25 — the count of shared members.
3. **Survivors** — of the legacy top 50: how many remain rankable at all under
   the redesign, and how many stay in the redesigned top 10.
4. **Abstention rate** under each procedure. The legacy composite abstains on
   nothing by construction; that asymmetry is the result, not a flaw in the
   comparison.
5. **Ablation under both** — leave-one-objective-out, counting top-50 members
   replaced. The legacy table is reproduced from the same data, and the same
   ablation is run on the redesign.
6. **Threshold arithmetic** — how many candidates clear a 2σ selectivity margin
   at σ = 1.03 log units (the propagated quadrature error of the two models a
   margin is a difference of), rather than the nominal 10-fold. Reported even if
   the count is zero.

## Predictions, stated in advance so they can be wrong

- **P1.** Under the redesign, dropping any **Tier C** objective changes the
  order by **exactly zero** members, because Tier C carries no ranking
  authority. *If this is not what comes out, the implementation is wrong* — this
  is a correctness check on the code, not a finding about the molecules.
- **P2.** Dropping a **Tier A** objective *does* change the redesigned order.
  A redesign insensitive to everything would be vacuous rather than robust.
- **P3.** **Most or all of the shortlist cannot be ranked on Tier B evidence.**
  No molecule in the 7,498-compound library fell inside any scoring model's
  applicability domain, and the 50 are drawn from it, so `pred_affinity` should
  be demoted B→C for every molecule. The redesigned ranking should therefore
  rest entirely on Tier A properties.
- **P4.** **Top-k overlap should be low** at k = 5 and 10. The legacy order was
  driven by the three Tier C terms, which the redesign excludes.
- **P5.** `rank08` should **fail** on replication. It is the strongest
  single-conformer candidate and is unresolved on replicate docking
  (−0.23 ± 0.82, the largest scatter in the set) and the most genotype-fragile
  compound in the shortlist (0.44 kcal/mol spread).
- **P6.** `rank16` should be the one candidate with a **resolved** active-state
  preference (−0.32 ± 0.14 kcal/mol).
- **P7.** At 2σ, the number of candidates clearing the selectivity margin should
  be **near zero**, against 55 "selective hits" claimed at the nominal 10-fold
  cut. The nominal cut is a 0.98σ claim.
- **P8.** The genotype effects should come out **CONFOUNDED or within
  prediction noise**, because the same-sequence spread between independent
  wild-type models is of the same order as the variant effects.

## What this comparison cannot establish

It cannot show the redesigned ranking finds better molecules. Nothing here is
assayed; there is no measured OXTR activity for any of these 50 compounds. What
it can show is whether the ordering depended on evidence that does not support
an ordering — and that is a claim about the procedure, not about the chemistry.

A molecule that ranks well under the redesign is one whose *deterministic*
properties are favourable and whose unreliable predictions have been set aside.
That is a weaker and more honest claim than the legacy shortlist made.

## Caveat fixed in advance: the 50 are not uniform

Only 20 of the 50 (`rank01`–`rank20`) were ever docked with replicates. The
other 30 were ranked on predictions alone. Replicate-dependent results —
metrics 5 and 6's docking terms, predictions P5, P6 and P8 — therefore speak
about those 20. The two groups are reported separately and never pooled.

## Desirability thresholds

The Tier A desirability breakpoints are **published precedent values**, each
cited in `tpps/tocolytic.yaml`: QED (Bickerton 2012), SAScore (Ertl &
Schuffenhauer 2009), ESOL (Delaney 2004), TPSA (Veber 2002). They encode "looks
like an orally available small molecule", **not** "will work as a tocolytic" —
no one has published desirability curves for this target.

CNS MPO (Wager 2010) is the usual precedent for this method and is deliberately
**not** used: its thresholds select for brain penetration, and a tocolytic acts
on myometrium. Borrowing them would have optimised for the wrong compartment.
Replace all of these with target-specific values when the lab has them; the
ranking is only as good as these numbers.
