# The released shortlist

The 50 candidates from the source project's ranking, released under the sign-off
recorded in [`RELEASED.txt`](RELEASED.txt). These are the molecules the
redesigned ranking is validated against: the point of releasing them is that the
before/after comparison in [`../../verdict.md`](../../verdict.md) can be checked.

`controls.csv` and `train_oxtr.csv` are **public** data and need no release: the
four controls are public OXTR ligands, and the reference set is the public
Papyrus/ChEMBL OXTR series.

## Files

| File | Rows | What it is |
|---|---|---|
| `candidates.csv` | 50 | identifiers, structures, and the deterministic (Tier A) properties |
| `predicted.csv` | 50 | the model predictions (Tier B/C) and the legacy single-conformer docking |
| `dualstate_replicates.csv` | 120 | **raw per-conformer** affinities, 20 candidates x 2 states x 3 conformers |
| `controls.csv` | 24 | same schema, 4 public controls x 2 states x 3 conformers |
| `genotype.csv` | 1800 | 20 candidates x 6 genotypes x 5 models x 3 conformers |
| `train_oxtr.csv` | 381 | the applicability-domain reference set (public) |

`affinity` is **one row per conformer, never pre-averaged.** The source project
also ships `*_summary.csv` files with means already taken; those are deliberately
not used here. The scatter is the measurement — a mean with its spread discarded
cannot be tested against its own noise, which is the whole point of the
replicate check.

Sign convention: `state` is `active` or `inactive`, and the delta the audit
reports is **active minus inactive**, so a negative delta means the ligand
prefers the active state.

## Three things the data does not contain, and what follows

**1. Only 20 of the 50 were ever docked with replicates.** The shortlist was
ranked on predictions, and only its top 20 went to replicate docking
(`rank01`–`rank20`). `rank21`–`rank50` have a single-conformer score in
`predicted.csv` and nothing else. So every replicate-based verdict — dual-state
preference, resolvability, the genotype null — speaks about 20 candidates, not
50. The brief for this work assumed 50x3x2; that was wrong, and the ranking
comparison reports the two groups separately rather than pooling them.

**2. `E339K` is not a variant.** The docked construct spans residues 35–338, and
residue 339 lies outside it, so those models carry no substitution at all. They
are a **second wild-type sample**, flagged `is_wildtype_sample`. That makes them
useful — together with the `WT` models they are the same-sequence null the
genotype check needs — but any result labelled as an E339K effect would be a
wild-type-versus-wild-type comparison.

**3. `pred_selectivity_v1ar` is a V1aR margin; `pred_selectivity_min_counter` is
the minimum across V1aR, V1bR and V2R.** The legacy composite used the minimum.
Both are carried so the comparison can use either, and neither is reproducible:
the same counter-screen run twice assigned these molecules indices correlating at
r = 0.02.

## Columns

`candidates.csv` — `candidate_id`, `smiles`, `mw`, `clogp`, `tpsa`, `hbd`,
`hba`, `rotatable_bonds`, `qed`, `sascore`, `logs` (ESOL), `pains_pass`,
`legacy_final_rank`, `legacy_composite_score`.

`predicted.csv` — `candidate_id`, `pred_affinity`, `pred_selectivity_v1ar`,
`pred_selectivity_min_counter`, `bias_score`, `legacy_overall_rl_score`,
`dock_affinity_active_single`, `dock_affinity_inactive_single`.

`dualstate_replicates.csv`, `controls.csv` — `candidate_id`, `state`,
`conformer`, `affinity`.

`genotype.csv` — `candidate_id`, `genotype`, `model`, `conformer`, `affinity`,
`is_wildtype_sample`. The `model` and `conformer` columns are an addition to the
3-column schema the brief specified: the same-sequence null is built from the
spread *between* independent models of one sequence, so the model id cannot be
aggregated away before the check sees it.

`train_oxtr.csv` — `smiles`, `pactivity`.
