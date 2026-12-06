# Oral-drug terms: what they cover and what they do not

Kept apart from the README on purpose. The project is not focused on oral drugs, but
three of the four terms in main's evidence-tiered ranking (C02 in the figures) were built
on oral small-molecule data. The ranking on this branch is unchanged from main; these
terms appear in the figures only in C02 (main's four-term ranking) and C11 (a what-if
that adds them to SAscore plus ADMET safety). A separate, labelled alternative that turns
them into zero-weight flags in the pipeline itself is in
[alternatives/category_rules/](../alternatives/category_rules/README.md); it is not used by
this repo's pipeline.

The four terms (`qed`, `synthetic_accessibility`, `aqueous_solubility`,
`oral_absorption_shape`), their weights and their citations are in main's profiles,
[tpps/labor_induction.yaml](../tpps/labor_induction.yaml),
[tpps/tocolytic.yaml](../tpps/tocolytic.yaml) and
[tpps/pph_heat_stable.yaml](../tpps/pph_heat_stable.yaml), and are not repeated here. The
literature behind them is in [notes.md](../notes.md), section A.

## What the profiles do not say

QED's authors say other routes of administration need their own reference sets. SAscore
does not depend on route; the other three terms do. SAscore was fitted on drug-like
small-molecule fragments, so it is not meaningful for peptides either.

**Small molecule is not the same as oral.** Nobody has shown the 50 are meant to be taken
by mouth, so the three oral-derived terms describe "looks like an oral small-molecule
drug", which is a weaker statement than "is a good candidate".

## What leaving them out does

The README's table under "Why the source of the 50 matters" gives, for each of the four
sets of 50, how many tie at rank 1 under main's four terms (column C02) and under SAscore
alone (column C03). Ranking on SAscore alone separates the molecules less, and on the pool
draw not at all (every molecule is at its best SAscore).

Of the rankings that leave the oral terms out (C04 to C10 and C12 to C14), all but the two
Pareto-front rankings (C07 and C14) give every ranked molecule its own score on the released
50. C07 ties 18 of the 50 at rank 1 and C14 ties 16 of the 48 it ranks, because a front is a
set, not an order.

The hard gates (`mw_max`, `clogp_max`, `hbd_max`, `hba_max`, `tpsa_max`, `qed_min` and the
like) are rule-of-five-style limits of the same oral origin. Whether to keep them is a
separate decision that has not been made.
