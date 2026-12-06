# Data

Every table this repository commits, what it holds, and what it is allowed to be
used for. Two directories have their own fuller notes:
[data/shortlist/README.md](shortlist/README.md) and
[data/control/README.md](control/README.md).

**Nothing here is assayed.** No file in this directory contains a measured OXTR
activity for any designed candidate. Every candidate value is predicted or
computed. The only measured activities are in the public training extract and in
the reference-ligand records.

## `shortlist/` — the 50 released candidates

The end of a three-stage selection cascade: 25,000 generated → 7,498 passing a
drug-likeness filter → 229 passing an affinity and RL-score cut → the top 50 by
the legacy composite. Released under the sign-off recorded in
[RELEASED.txt](shortlist/RELEASED.txt).

| File | Rows | What it is |
|---|---|---|
| `candidates.csv` | 50 | structures and deterministic descriptors — SMILES, MW, cLogP, TPSA, HBD/HBA, rotatable bonds, QED, SAscore, ESOL, PAINS pass, and the legacy rank and composite score |
| `predicted.csv` | 50 | the model-predicted properties the legacy composite ranked on |
| `controls.csv` | 24 | inherited docking scores for four public OXTR ligands |
| `dualstate_replicates.csv` | — | conformer replicates for the 20 of 50 candidates that were docked |
| `genotype.csv` | — | per-variant docking scores behind the same-sequence null check |
| `train_oxtr.csv` | 381 | the supplied Papyrus/ChEMBL OXTR training extract — the reference set the applicability domain is measured against |
| `RELEASED.txt` | — | the release allow-list and its sign-off record |

`admet_ai_v2.csv` is **not** committed: it carries shortlist identifiers and is
git-ignored.

## `control/` — the selection-effect control

150 molecules: three uniform random draws of 50, one from each stage of the
cascade, drawn at seed `20261205` after the released 50 were excluded. They exist
so that [control_verdict.md](../validation/control_verdict.md) can be checked rather than
taken on trust.

| File | Rows | Drawn from |
|---|---|---|
| `generated_random50.csv` | 50 | the unselected 25,000-molecule generated library |
| `pool_random50.csv` | 50 | the 7,498 that passed the drug-likeness filter |
| `selective229_random50.csv` | 50 | the 229 that entered the legacy ranking |
| `controls_reference.csv` | 16 | the public OXTR reference ligands, properties recomputed with RDKit |
| `admet_ai_v2_*.csv` | 50 each | ADMET-AI v2 predictions for the three draws — identifiers and 47 endpoints, no structures |
| `ranks_66_15ways.csv` | 198 | where each draw's 50, plus the 16 reference controls, land under fifteen ranking procedures |
| `aggregates.json`, `manifest.json` | — | the control's own summary statistics and run record |

Columns match `shortlist/candidates.csv` so the four populations are directly
comparable. **Do not move a legacy score between populations** — the reason is in
[control/README.md](control/README.md).

## `admet_ai/` — the optional joint analysis

Inputs and feature matrices for the offline ADMET-AI workflow in
[analyses/admet_ai/](../analyses/admet_ai/README.txt). `feature_matrix.json` is
the 66-row matrix over the released 50 and the 16 reference controls;
`endpoint_metadata.json` records each endpoint's reported error.
`admet_ai_endpoint_error.csv` at the top of this directory holds the same errors
in tabular form. These predictions carry **Tier C** status: ADMET and ESOL
applicability for this chemistry is unestablished, so they flag and never rank.

## What the columns mean

| Column | Source | Tier |
|---|---|---|
| `smiles` | the generator, canonicalized by RDKit | — |
| `mw`, `clogp`, `tpsa`, `hbd`, `hba`, `rotatable_bonds`, `qed`, `sascore` | computed by RDKit from the structure | **A** — deterministic, ranks |
| `logs` | ESOL, an empirical model with a published error | **A** where in domain |
| `pains_pass` | RDKit FilterCatalog | hard gate, never a weight |
| `legacy_final_rank`, `legacy_composite_score` | the original fixed-weight composite | reconstructed for comparison only |
| predicted affinity and selectivity | models whose domain does not cover these molecules | **C** — gate or flag, zero ranking weight |

Tier is a property of the prediction per molecule, not of the property: the same
model is Tier B for an in-domain molecule and Tier C for one outside it. The
profile loader rejects any profile that gives a Tier C objective a weight.

## Provenance

Every run hashes the tables it reads and writes a manifest beside its output.
`oxtr-bench manifest verify <dir> --strict` fails if any input or output has
changed, and refuses to certify a run made from a dirty working tree.
