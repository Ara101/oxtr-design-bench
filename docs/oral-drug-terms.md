# Oral-drug terms: what they are, where they came from, and what they do not cover

Kept apart from the README on purpose. The project is not focused on oral drugs, but
three of the four terms in main's evidence-tiered ranking (C02 in the figures) were built
on oral small-molecule data. The ranking on this branch is unchanged from main; these
terms appear in the figures only in C02 (main's four-term ranking) and C11 (a what-if
that adds them to SAscore plus ADMET safety). A separate, labelled alternative that turns
them into zero-weight flags in the pipeline itself is in
[alternatives/category_rules/](../alternatives/category_rules/README.md); it is not used by
this repo's pipeline.

## The four terms in main's ranking

| Term | Weight on main | Derived from | Source (see notes.md section A) |
|---|---|---|---|
| `qed` | 0.30 | 771 oral small-molecule drugs | Bickerton et al., Nat Chem 2012 |
| `synthetic_accessibility` | 0.25 | Fragment-frequency score | SAscore (Ertl & Schuffenhauer) |
| `aqueous_solubility` | 0.20 | Small-molecule solubility data (ESOL) | Delaney 2004, not read (paywalled) |
| `oral_absorption_shape` | 0.25 | Rat oral bioavailability, small molecules | TPSA rule, Veber 2002, not read (paywalled) |

QED's authors say other routes need their own reference sets. SAscore does not depend on
route; the other three do. SAscore was fitted on drug-like small-molecule fragments, so
it is not meaningful for peptides either.

## Caveat that matters for the 50 candidates

**Small molecule is not the same as oral.** Nobody has shown the 50 are meant to be taken
by mouth, so the three oral-derived terms describe "looks like an oral small-molecule
drug", which is a weaker statement than "is a good candidate".

## What leaving them out does, measured on the four sets of 50

Tied at rank 1 under main's four terms (C02) and under SAscore alone (C03), from the
figures in the README:

| Set of 50 | C02: four terms | C03: SAscore only |
|---|---|---|
| 25,000 generated (draw) | 16 | 41 |
| 7,498 filtered pool (draw) | 21 | 50 |
| 229 ranking input (draw) | 36 | 45 |
| Released 50 | 33 | 39 |

Ranking on SAscore alone separates the molecules less, and on the pool draw not at all
(every molecule is at its best SAscore). The ADMET-based rankings (C04 onwards) separate
all 50 without the oral terms.

The hard gates (`mw_max`, `clogp_max`, `hbd_max`, `hba_max`, `tpsa_max`, `qed_min` and the
like) are rule-of-five-style limits of the same oral origin. Whether to keep them is a
separate decision that has not been made.
