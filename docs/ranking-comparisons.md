# Ranking comparisons

Two long comparisons moved out of the README so that the README stays a
reproduction guide. Nothing here is a new result: both are reproducible from the
committed tables, and both are summarised with their headline numbers in
[results/README.md](../results/README.md).

- **Three ranking procedures side by side** — the legacy fixed-weight composite,
  the evidence-tiered ranking and an SAscore-only ranking, on the same 50.
- **Ranked 14 ways** — the released 50 against three random draws of 50, each
  under fourteen ranking procedures, with the agreement statistics.
- **Ranked 15 ways: the 16 reference controls** — the same 14 procedures plus the
  four-method consensus from `analyses/admet_ai`, showing where each of the 16 public
  reference controls lands among each draw of 50.

---

### Three ranking procedures side by side

> **Branch note (`notes/ranking-redesign`).** The third column is computed by
> `oxtr_design_bench/triage/combos.py` (row C03 of the 14 ways below). The ranking
> in the pipeline is unchanged from main. No measured OXTR activity exists for the 50
> candidates, so none of the three is shown to be better.
>
> **An alternative implementation is kept separately.** The same third procedure coded as a
> pipeline change (category rules, soft floor, SAscore-only profile) lives in
> [alternatives/category_rules/](../alternatives/category_rules/README.md). It is not used by
> the pipeline, the tests or the profiles in this repo, and every file in it is labelled as an
> alternative. It gives the same numbers (39 tied, rho -0.267).

![The same 50 candidates under the legacy fixed-weight composite (50 distinct ranks), the evidence-tiered ranking (33 tied at rank 1), and the SAscore-only ranking (39 tied at rank 1)](figures/ranking-comparison-three-way.svg)

| | **Legacy fixed-weight composite** | **Evidence-tiered ranking** (on main) | **SAscore-only ranking** (this branch, row C03) |
|---|---|---|---|
| Method | Fixed-weight sum | Evidence tiers, geometric-mean desirability, Pareto | Desirability on one term; molecules with equal desirability share a rank |
| Ranks on | Affinity, bias, selectivity, QED, RL score, SAscore | QED, SAscore, solubility, TPSA shape | SAscore only |
| Affinity, bias, selectivity | 5.5 of 8.0 of the weight | Flags, zero weight | Flags, zero weight |
| Applicability domain | Not checked | Checked per molecule | Not checked (the DrugBank gate is C06) |
| A score of 0 | Lowers the sum | Eliminates | Lifted to 0.05; none occurs on the 50 |
| Result on the 50 | 50 distinct ranks | 33 tied at rank 1, 17 below | 39 tied at rank 1, 11 below |
| Inside the affinity domain | n/a | 0 of 50 | 0 of 50 |
| Spearman vs legacy | n/a | -0.035 | -0.267 |
| Can claim | Nothing about reliability | Less dependent on unsupported numbers | Less dependent on oral-drug data, and no more evidence of being correct: SAscore is a proxy for ease of synthesis, not OXTR activity |

To regenerate the figure, run `python -m oxtr_design_bench.triage.combos --out out/combos`
and then `python tools/make_three_way_figure.py out/combos/combos.json
docs/figures/ranking-comparison-three-way.svg` (see
[tools/make_three_way_figure.py](../tools/make_three_way_figure.py)); every number in it is read
from `combos.json`. The combos run needs the released-50 ADMET table, which is local only
(see "Ranked 14 ways" below).

The third column ranks on one term because the project is not focused on oral drugs, so QED,
solubility and TPSA shape (derived from oral small-molecule data) are left out of it. The cost
is resolution: 39 of 50 tie. SAscore itself is not oral-specific, but it was fitted on
drug-like small molecules and does not apply to peptides. Details and sources are in
[docs/oral-drug-terms.md](oral-drug-terms.md). Literature is in [notes.md](notes.md).

### Ranked 14 ways: the released 50 and three control sets of 50

**This is a robustness check, not a set of nominations.** It asks one question:
does the conclusion survive the choice of ranking rule? Running 14 procedures over
the same molecules tests whether the result is an artifact of one scoring scheme.
No molecule here is recommended, and nothing in this section ranks on evidence the
[evidence tiers](../results/README.md#6-what-the-ranking-redesign-changes) exclude.

Where a set of 50 was drawn from decides what its rankings can show, so each figure
title names its source. The control draws are documented in
[data/control/README.md](../data/control/README.md) and [control_verdict.md](../validation/control_verdict.md):
the cascade from the 25,000 generated molecules through the 7,498 filtered pool to the 229
that were ranked, the seed, the uniform draw with the released 50 excluded first, and how
many molecules each draw had available. None of that is repeated here. The control sets are
not candidates; nothing was selected, docked or assayed for them.

What this section adds is the legacy order that C01 and the correlation use for each set,
because the sets come from runs with different orderings:

| Set of 50 | Legacy order used for C01 and the correlation |
|---|---|
| The 50 released candidates | reconstructed from the six predicted terms |
| Control: 229 draw | the recorded final rank of the run that ranked the 229 |
| Control: pool draw | the recorded final rank of a different run (five terms, no selectivity) |
| Control: generated draw | none exists, so C01 is not available and no correlation is shown |

![The 50 released candidates under 14 ranking procedures](figures/ranking-combos.svg)

![50 control molecules drawn from the 229-molecule ranking input, ranked 14 ways](figures/ranking-combos-control-selective229.svg)

![50 control molecules drawn from the 7,498-molecule filtered pool, ranked 14 ways](figures/ranking-combos-control-pool.svg)

![50 control molecules drawn from the 25,000 generated, ranked 14 ways](figures/ranking-combos-control-generated.svg)

| | Ranks on | Aggregation |
|---|---|---|
| C01 | Legacy six terms | Fixed-weight sum |
| C02 | QED, SAscore, solubility, TPSA shape | Geometric mean (main) |
| C03 | SAscore | Single term |
| C04 | ADMET safety (hERG, DILI, AMES, CYP3A4/2D6/2C9) | Geometric mean |
| C05 | SAscore + safety | Geometric mean |
| C06 | SAscore + safety, out-of-domain molecules abstain | Geometric mean |
| C07 | SAscore + safety | Pareto fronts |
| C08 | SAscore + safety | SMAA, weights unknown |
| C09 | Safety only | SMAA |
| C10 | SAscore + safety, domain gate | SMAA |
| C11 | SAscore + safety + QED, solubility, TPSA (what-if) | Geometric mean |
| C12 | SAscore + safety + clearance (inference) | Geometric mean |
| C13 | SAscore + safety | Worst term (maximin) |
| C14 | SAscore + safety, domain gate | Pareto fronts |

**Why the source of the 50 matters.** Each selection stage moves the inputs the rankings
score, so a count measured on the released 50 does not carry over to the generator's output.

| set of 50 | median MW | tied at rank 1 by SAscore alone (C03) | tied at rank 1, main (C02) | median predicted safety | vs generated draw (p) | inside DrugBank domain |
|---|---|---|---|---|---|---|
| 25,000 generated (draw) | 324 | 41/50 | 16/50 | 0.458 | reference | 49/50 |
| 7,498 filtered pool (draw) | 297 | 50/50 | 21/50 | 0.539 | 0.104 | 49/50 |
| 229 ranking input (draw) | 269 | 45/50 | 36/50 | 0.592 | <0.001 | 48/50 |
| released 50 (top 50 of the 229) | 275 | 39/50 | 33/50 | 0.621 | <0.001 | 48/50 |

- Median predicted safety rises at every stage (0.458, 0.539, 0.592, 0.621). Median molecular
  weight falls from 324 to 269 over the first three sets and is 275 for the released 50. The
  step from the generated draw to the pool draw is within sampling noise (p = 0.10); the
  later two are not (p < 0.001).
- SAscore alone ties 41 of 50 unselected molecules, all 50 of the pool draw, 45 of the 229
  draw and 39 of the released 50. It ranks nothing on the pool draw, and there C05 gives
  exactly C04's order, because a term that is the same for every molecule cannot reorder them.
- The C02 column reproduces the "tied at d = 1.0000" counts that
  [control_verdict.md](../validation/control_verdict.md) reports for the three control sets.

Tied at rank 1, with Spearman correlation against the legacy order in brackets:

| ranking | generated draw | pool draw | 229 draw | released 50 |
|---|---|---|---|---|
| C01 Legacy fixed-weight composite | n/a | 1 (ref.) | 1 (ref.) | 1 (ref.) |
| C02 Evidence-tiered ranking (main) | 16 (n/a) | 21 (+0.23) | 36 (−0.23) | 33 (−0.03) |
| C03 SAscore only | 41 (n/a) | 50 (n/a) | 45 (−0.26) | 39 (−0.27) |
| C04 ADMET safety only | 1 (n/a) | 1 (+0.33) | 1 (−0.01) | 1 (+0.17) |
| C05 SAscore + ADMET safety | 1 (n/a) | 1 (+0.33) | 1 (−0.14) | 1 (+0.10) |
| C06 SAscore + safety, domain gate | 1 (n/a) | 1 (+0.32) | 1 (−0.10) | 1 (+0.06) |
| C07 SAscore + safety, Pareto fronts | 18 (n/a) | 13 (+0.13) | 17 (+0.05) | 18 (+0.13) |
| C08 SAscore + safety, SMAA | 1 (n/a) | 1 (+0.33) | 1 (−0.06) | 1 (+0.16) |
| C09 ADMET safety only, SMAA | 1 (n/a) | 1 (+0.33) | 1 (+0.02) | 1 (+0.18) |
| C10 SAscore + safety, domain gate + SMAA | 1 (n/a) | 1 (+0.32) | 1 (−0.05) | 1 (+0.17) |
| C11 SAscore + safety + oral terms (what-if) | 1 (n/a) | 1 (+0.39) | 1 (−0.15) | 1 (+0.18) |
| C12 SAscore + safety + clearance (inference) | 1 (n/a) | 1 (+0.27) | 1 (−0.22) | 1 (−0.09) |
| C13 SAscore + safety, worst-term (maximin) | 1 (n/a) | 1 (+0.31) | 1 (+0.02) | 1 (−0.02) |
| C14 SAscore + safety, domain gate + Pareto | 18 (n/a) | 13 (+0.10) | 15 (+0.02) | 16 (+0.19) |

What the rankings show, all measured on these four sets of 50:

- **Safety-based rankings separate all 50 molecules in every set.** C02 and C03 do not (above),
  and Pareto fronts leave 13 to 18 tied on the first front.
- **Which terms rank matters more than how they are combined, in every set.** Among the nine
  rankings that use ADMET safety and have no ties, pairwise Spearman ranges from 0.33 to 1.00
  (released), 0.44 to 1.00 (generated), 0.60 to 1.00 (pool) and 0.37 to 1.00 (229). SMAA, which
  assumes no weights, agrees with fixed equal-group weights (C05 against C08: 0.85, 0.99, 1.00
  and 0.86).
- **The top 10 is stable in part.** Molecules in the top 10 of at least 8 of the 9: 6
  (released), 8 (generated), 8 (pool), 5 (229).
- **Agreement with the legacy order is weak and depends on the set.** Top-10 overlap with it is
  0 to 3 (released), 3 to 6 (pool) and 2 to 3 (229). With 50 molecules a correlation needs
  |rho| of about 0.28 to differ from zero at the 5% level: only the pool draw shows a positive
  link (+0.27 to +0.39 for the nine; C12 is the one just under the line), and a correlation
  with the legacy order checks neither ranking.

The sources of the oral-derived terms C02 and C11 use, and what dropping them does, are in
[docs/oral-drug-terms.md](oral-drug-terms.md); the literature is in [notes.md](notes.md).

None of this shows a ranking is better. No measured OXTR activity exists for any of these
molecules, and the OXTR affinity model stays a flag in every row (0 of the 50 released
candidates are inside its domain; it was not evaluated for the controls, which have no
predictions). Choices made, all declared and none fitted:

- ADMET-AI v2 probabilities are not calibrated risks. The safety desirability is d = 1 - p,
  which preserves order and nothing more. Reported test AUROC for the six endpoints is 0.84
  to 0.91 (`data/admet_ai_endpoint_error.csv`). The paper's numbers are for v1; the package is v2.
- VDss and half-life are not used: their bundled reported R^2 is negative. Clearance (R^2
  0.26 to 0.28 as reported, possibly on the raw scale) is used only in C12, as an inference
  that faster elimination suits an infusion-titrated drug. No source gives a threshold.
- The domain check compares each molecule with the DrugBank-approved set shipped with ADMET-AI
  (mean distance to 3 nearest neighbours, 95th percentile of that set's own distances).
  This is weaker than comparing with each model's own training data, which was not available
  offline. Outside it: 2 of the released 50, 1 of the generated draw, 1 of the pool draw, 2 of
  the 229 draw.
- Weights are equal per group (SAscore one group, safety one group, and so on) except in
  SMAA, which draws them uniformly.
- C02 uses main's aggregator, with no soft floor, so a zero desirability still ends a molecule.
  The other rows floor a zero at 0.05.
- The legacy order for the control draws is the one the source run recorded, never recomputed:
  no legacy terms exist for these molecules. The default is the recorded final rank;
  `--legacy-basis composite` orders by the recorded composite score instead. On the pool draw
  that changes each correlation by at most 0.08; on the 229 draw by up to 0.33, and some signs
  flip.

**Open question for the data owner.** In both control draws the recorded final rank and the
recorded composite score disagree on the order (Spearman -0.62 in the 229 draw, -0.79 in the
pool draw), although they agree exactly for the released 50. In the 229 draw, 17 of 50
molecules have a recorded composite above the lowest composite among the released 50 yet
rank below all of them, so "the 50 best by composite" does not hold for the composite as
recorded. This branch does not resolve it; `tests/test_combos.py` pins the fact so a
regenerated control file is noticed.

To reproduce (the released-50 prediction table carries the shortlist identifiers and is not on
the release allow-list, so it is not committed; regenerate it, or add it to
`data/shortlist/RELEASED.txt` with the owner's sign-off. The control tables carry control
identifiers and predictions only, no structures, and are committed):

```bash
pip install admet-ai    # only to regenerate predictions; pulls torch
python tools/admet_predictions.py --candidates data/shortlist/candidates.csv \
    --out data/shortlist/admet_ai_v2.csv --error-out data/admet_ai_endpoint_error.csv
python -m oxtr_design_bench.triage.combos --out out/combos
python tools/make_combos_figure.py out/combos/combos.json docs/figures/ranking-combos.svg

# a control draw: generated | pool | selective229 (no ADMET-AI install needed)
python -m oxtr_design_bench.triage.combos --pool pool --out out/combos_pool
python tools/make_combos_figure.py out/combos_pool/combos.json \
    docs/figures/ranking-combos-control-pool.svg

python tools/pool_summary.py        # the two tables above
```

---

### Ranked 15 ways: where the 16 reference controls land

The 14 ways above plus a fifteenth: the four-method consensus (weighted sum, TOPSIS, VIKOR
and PROMETHEE II, averaged) from [analyses/admet_ai](../analyses/admet_ai/README.txt). Each
figure ranks one control draw of 50 together with the 16 public reference controls (66
molecules) and shows one mark per method for every control. The methods are grouped by how
they combine criteria: merged into one weighted score (C01 to C06, C11, C12, C13), Pareto
fronts with no weights (C07, C14), and many weightings or methods with ranks combined (C08,
C09, C10 and the consensus). This is a robustness view, not a nomination list, and no
measured OXTR activity exists for any of these molecules, so no method is shown to be better.

![Reference controls under 15 ranking methods, 25,000 generated draw](figures/ranking-15ways-controls-generated.svg)

![Reference controls under 15 ranking methods, 7,498 filtered pool draw](figures/ranking-15ways-controls-pool.svg)

![Reference controls under 15 ranking methods, 229 ranked draw](figures/ranking-15ways-controls-selective229.svg)

Every rank behind the figures is in [data/control/ranks_66_15ways.csv](../data/control/ranks_66_15ways.csv)
(ids and ranks only, no structures). Hover a mark in the SVG for its value, or for the reason it has no rank.

- **C01 ranks no control.** It needs OXTR affinity, Gq-bias and selectivity values that the
  controls do not have. The other 14 methods rank all or some of them.
- **Controls' logS** (used by C02, C11 and the consensus) is main's Delaney ESOL value from
  `data/admet_ai/feature_matrix.json`. The `logs` column of `controls_reference.csv` stays blank.
- **Domain gate.** Cligosiban is outside the DrugBank domain, so C06, C10 and C14 give it no rank.
- **Consensus.** Main's policy, hERG/AMES/DILI hold screen and code, run on each draw's 66
  molecules with ADMET-AI v2 ensemble means (main's cached predictions are v1.4.0 and cover only
  the released 50). The draws store means only, so the five members of each endpoint are set to
  the mean; on main's own data that gives the same 28 ranked molecules in the same order.
  The screen holds all 11 small-molecule controls, so only the 5 peptides are ranked; it ranks 24, 31
  and 41 of the 66 molecules in the three draws.
- **Peptide positions are not meaningful.** No method has a modality rule, and SAscore, ESOL and
  ADMET-AI are not built for peptides.
- **Pareto methods** (C07, C14) report a front number (1 to 5), so they sit near the top by construction.
- **How these were produced.** The 14 ways come from `oxtr_design_bench/triage/combos.py` unchanged; the
  66-molecule driver, the consensus call and the figure layout were scratch scripts that are not in this
  repository, so the CSV and figures are committed as outputs.
