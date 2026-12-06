# Selection-effect control — the three random draws

150 molecules: three uniform random draws of 50, one from each stage of the
selection cascade that produced the released shortlist. They exist so that
[control_verdict.md](../../validation/control_verdict.md) can be checked rather than taken
on trust.

Released under the second sign-off in
[../shortlist/RELEASED.txt](../shortlist/RELEASED.txt), which also records what
was outstanding at the time. Pre-registered in
[../../VALIDATION_PLAN_control.md](../../validation/PLAN_control.md), committed
before any molecule was drawn.

## The files

| file | drawn from | n | legacy composite scores |
|---|---|---|---|
| `generated_random50.csv` | the 25,000 generated | 50 | none — this population was never ranked by any composite |
| `pool_random50.csv` | the 7,498-molecule filtered pool | 50 | `alt_*` columns only — a different run on a different scale |
| `selective229_random50.csv` | the 229 molecules that were actually ranked | 50 | `legacy_*` filled — the same scale that selected the released 50 |

`controls_reference.csv` carries all **16** public OXTR reference controls from
`oxtr_design_bench/data/controls_oxtr.json` — 5 peptides and 11 small molecules
— with `modality`, `direction`, `structure_conflict` and `role` as columns, so
every meaningful slice of the table is available without re-deriving it. All 16
are included deliberately: choosing which controls to report is itself a
selection decision.

Note that `tier_a_d3` for SSR-126768A is reported even though that compound
fails the `tocolytic` profile's `mw_max` of 600.0 at 604.53 Da. The
`structure_conflict` groups are about structural independence from the
co-crystals, not about passing gates, and a gate that refuses an orally active
antagonist which delayed parturition in rats is worth showing.

Note it is a different thing from `../shortlist/controls.csv`, which holds
**docking** replicates for four peptides only. There are no docking scores for
the small-molecule controls anywhere in the release, which is why the audit's
`controls` check reports NOT RUN: the peptide-only set spans 830–1084 Da and
does not overlap the candidates at all.

`manifest.json` records the seed, population sizes, exclusion counts and parse
failures. `aggregates.json` holds the census and draw statistics and the 14
reference controls.

All three share the schema of `../shortlist/candidates.csv`, so
`oxtr_design_bench.ingest.shortlist` reads any of them unchanged if pointed at a
directory where one is named `candidates.csv`.

## How they were drawn

Uniform random, without replacement, **seed `20261205`**, one seeded permutation
per population. The released 50 were excluded *before* drawing — exactly 50
removed from each, leaving 24,950 / 7,448 / 179 available. No stratification, no
clustering or diversity selection, no property filtering, no sort-and-slice, no
hand-picking: each of those would silently answer a different question. There
were 0 RDKit parse failures, so no replacements were drawn.

Verified: 50 unique molecules per file, each genuinely a member of its own
population, **zero overlap with the released 50**, all properties populated. One
molecule is shared between the pool draw and the 229-set draw, which is
legitimate — the 229 are a subset of the 7,498.

## Column provenance

- `mw, clogp, tpsa, hbd, hba, rotatable_bonds, qed` — recomputed with RDKit
- `sascore` — `modality.small_molecule.sascore()`, raw 1–10 scale
- `logs` — ESOL, carried from the source campaign store; this repo never
  computes ESOL, and no substitute model was used
- `pains_pass` — carried from the source campaign store

The recomputation path was validated against the released 50 before the draw:
fresh RDKit reproduces their `qed` 50/50 and the bench helper reproduces their
`sascore` 50/50.

## Do not move a legacy score between populations

The legacy composite is **min–max normalised across whatever set it was run
over**, so it is not a per-molecule property. The same molecule scores 0.7888 in
the 229-molecule run and 0.8418 in the 7,498-molecule run, and the two runs used
different objective sets — six objectives including `pChEMBL_OXTR` and
`min_selectivity` for the 229, five using an RL affinity proxy and no selectivity
term for the 7,498.

That is why `legacy_final_rank` and `legacy_composite_score` are blank in two of
the three files, and why the pool draw's figures sit in explicitly named
`alt_composite_20260522_025437` / `alt_final_rank_20260522_025437` columns
instead. Nothing was recomputed or back-filled: a reconstructed legacy score is
not the one that did the selecting.

## Caveat on the 229-set draw

It takes 50 of the 179 available after exclusion — 28% of the set. That is a
large sampling fraction, which makes it the weakest of the three considered as a
"random comparator", though it is the only population that isolates the ranking
step. `validation/control_verdict.md` therefore reports a full-population census beside
every draw.

## What these are not

They are not candidates. Nothing here was selected for, triaged, docked or
assayed, and no molecule in this directory is proposed for synthesis. They are a
measurement of what the generated library looks like before selection, and their
only purpose is to put a number on how much of the shortlist's drug-likeness came
from the selection rather than from the molecules.

`ranks_66_15ways.csv` holds the rank of every molecule under the 14 ways and the four-method consensus when each draw is ranked together with the 16 reference controls (66 molecules per draw; ids and ranks only). It backs `docs/figures/ranking-15ways-controls-*.svg`; see [docs/ranking-comparisons.md](../../docs/ranking-comparisons.md).
