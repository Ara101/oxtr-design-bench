# Verdict: evidence-tiered ranking versus the legacy composite

- run id: `1bbd7a7796b9a189`
- metrics pre-registered in [VALIDATION_PLAN.md](VALIDATION_PLAN.md), committed before this ran
- molecules: 50

## Limits: read this before any number below

- **Nothing here is assayed.** There is no measured OXTR activity for any of these molecules, so this cannot show the redesigned ranking finds better compounds. It shows whether the ordering depended on evidence that does not support an ordering.
- **20 of 50 candidates have replicate docking. The other 30 were ranked on predictions and never docked, so every replicate-based verdict speaks about 20 molecules, not 50.**

## 1-4. Agreement, overlap, survivors, abstention

| metric | value |
|---|---|
| Spearman rho (both-ranked molecules) | 0.372 over n=50 |
| top-5 overlap | 2/5 |
| top-10 overlap | 5/10 |
| top-25 overlap | 18/25 |
| legacy top-50 still rankable | 50 |
| legacy top-50 in the redesigned top-10 | 10 |
| abstention, legacy | 0.0% |
| abstention, redesigned | 0.0% |

## 5. Ablation: which objectives decide the order

Leave one objective out and count how many of the top 10 are replaced. k is well below the set size on purpose: at k = n the top k is the whole set, membership cannot change, and the count is a structural zero whatever the ordering did.

**Legacy:**


| objective dropped | top-10 replaced | Spearman rho |
|---|---|---|
| pred_affinity | 3 | 0.814 |
| bias_score | 3 | 0.615 |
| pred_selectivity_min_counter | 3 | 0.872 |
| legacy_overall_rl_score | 2 | 0.924 |
| qed | 1 | 0.966 |
| sascore | 0 | 0.955 |


**Redesigned** - the same ablation. A Tier C objective must replace zero members, because Tier C has no ranking authority:


| objective dropped | tier | role | top-10 replaced |
|---|---|---|---|
| synthetic_accessibility | A | rank | 3 |
| aqueous_solubility | A | rank | 0 |
| oral_absorption_shape | A | rank | 0 |
| oxtr_affinity | B | flag | 0 |
| pathway_bias | C | flag | 0 |
| predicted_toxicity | C | flag | 0 |
| qed | A | rank | 0 |
| selectivity_margin_v1ar | C | flag | 0 |

## 6. Threshold arithmetic

| quantity | value |
|---|---|
| candidates with a margin | 50 |
| propagated sigma (log units) | 1.03 |
| nominal 10-fold cut, in sigma | 0.971 |
| one-sided confidence at the nominal cut | 83.4% |
| passing the nominal cut | 50 |
| 2-sigma cut (log units) | 2.06 |
| **passing 2 sigma** | **2** |


> the nominal 10-fold cut is a 0.97-sigma claim. The screen that produced these margins is also non-reproducible (r = 0.02 between two runs), so neither count should be read as a count of selective molecules.

## Pre-registered predictions

| id | kind | prediction | observed | holds |
|---|---|---|---|---|
| P1 | implementation correctness | dropping a Tier C objective changes 0 of the top 10 | max 0 member(s) replaced across 3 Tier C objective(s) | YES |
| P2 | implementation correctness | dropping a Tier A ranking objective does change the top 10 | max 3 member(s) replaced across 4 Tier A ranking objective(s) | YES |
| P3 | finding | most or all of the shortlist cannot be ranked on Tier B evidence | 50 of 50 molecules had a Tier B objective demoted to Tier C; 0 of 50 are in domain | YES |
| P4 | finding | top-k overlap is low at k = 5 and 10 | overlap 2/5 at k=5, 5/10 at k=10 | YES |
| P5 | finding | rank08 fails on replication (unresolved) | rank08 delta -0.227 +/- 0.817 (n=3) -> unresolved | YES |
| P6 | finding | rank16 has a resolved active-state preference | rank16 delta -0.323 +/- 0.139 (n=3) -> resolved | YES |
| P8 | finding | genotype effects are CONFOUNDED or within prediction noise | 4 of 4 effects within the same-sequence null (max |delta| with no cause: 0.4412) | YES |
| P7 | finding | near zero candidates clear a 2-sigma selectivity margin | 2 of 50 at 2 sigma (2.06 log units), against 50 at the nominal cut | YES |

## The redesigned ranking

| rank | molecule | desirability | Pareto front | P(top-5) | P(top-10) | P(top-25) | legacy rank |
|---|---|---|---|---|---|---|---|
| 1 | `rank03` | 1.0000 | 1 | 1.00 | 1.00 | 1.00 | 4 |
| 2 | `rank04` | 1.0000 | 1 | 1.00 | 1.00 | 1.00 | 3 |
| 3 | `rank09` | 1.0000 | 1 | 1.00 | 1.00 | 1.00 | 10 |
| 4 | `rank10` | 1.0000 | 1 | 1.00 | 1.00 | 1.00 | 9 |
| 5 | `rank11` | 1.0000 | 1 | 1.00 | 1.00 | 1.00 | 8 |
| 6 | `rank12` | 1.0000 | 1 | 0.00 | 1.00 | 1.00 | 11 |
| 7 | `rank13` | 1.0000 | 1 | 0.00 | 1.00 | 1.00 | 14 |
| 8 | `rank14` | 1.0000 | 1 | 0.00 | 1.00 | 1.00 | 13 |
| 9 | `rank15` | 1.0000 | 1 | 0.00 | 1.00 | 1.00 | 12 |
| 10 | `rank16` | 1.0000 | 1 | 0.00 | 1.00 | 1.00 | 15 |
| 11 | `rank17` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 18 |
| 12 | `rank18` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 16 |
| 13 | `rank22` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 22 |
| 14 | `rank23` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 21 |
| 15 | `rank24` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 20 |
| 16 | `rank25` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 23 |
| 17 | `rank26` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 30 |
| 18 | `rank27` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 25 |
| 19 | `rank28` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 24 |
| 20 | `rank30` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 37 |
| 21 | `rank31` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 28 |
| 22 | `rank33` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 43 |
| 23 | `rank34` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 31 |
| 24 | `rank35` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 35 |
| 25 | `rank36` | 1.0000 | 1 | 0.00 | 0.00 | 1.00 | 38 |


> TIES: 35 of 50 ranked molecules share a desirability with at least one other, the largest group being 33 molecules at d=1.0000. Positions within a tied group were decided by the identifier tie-break, not by evidence. Read a tied group as one bucket.


> Monte-Carlo probabilities are stable to 0.000 across 2 seeds at 2000 draws (tolerance 0.01), so the P(top-k) values below are reproducible rather than one draw's artifact.


> No molecule carried a Tier B interval, so the Monte Carlo had no uncertainty to propagate and every P(top-k) is 0 or 1. The ranking rests entirely on Tier A evidence -- which is the honest position when no prediction qualifies for Tier B.


> 50 of 50 molecules had a Tier B objective demoted to Tier C. The commonest cause is the applicability domain: a prediction from a model that has never seen anything like the query is not an uncertain estimate, it is an extrapolation, and it gets no ranking authority.
