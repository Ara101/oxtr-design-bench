# Results

Every headline number this project reports, in one place, with the figure that
shows it. Nothing here is new: each row restates a result recorded in
[verdict.md](../validation/verdict.md) or [control_verdict.md](../validation/control_verdict.md) and
reproducible from the committed tables.

Reproduce all of it from a clean checkout:

```bash
oxtr-bench compare --out out/compare
oxtr-bench manifest verify out/compare --strict
python tools/molecule_figures.py
```

---

## 1. The headline: the shortlist could not be ranked

A 50-candidate shortlist from an AI design campaign, re-scored under evidence
tiers — deterministic properties rank, model predictions rank only inside their
model's measured applicability domain, everything else gates or flags.

![Legacy composite versus evidence-tiered ranking on the same 50 candidates: the legacy order assigns 50 distinct ranks; the evidence-tiered order leaves 33 tied at rank 1, with none of the 50 inside any scoring model's applicability domain](../docs/figures/ranking-comparison.svg)

| Metric | Result |
|---|---|
| Molecules resembling the chemistry the affinity model was trained on (its applicability domain) | **0 of 50**, against the supplied 381-entry reference |
| Highest drug-likeness desirability | **33 tied at 1.0** |
| Agreement with the reconstructed legacy composite | tie-aware Spearman **rho = −0.035** |
| Possible top-5 overlap with that composite | 0 to 2 of 5 |
| Possible top-10 overlap | 0 to 5 of 10 |
| Possible top-25 overlap | 10 to 18 of 25 |
| Replicate docking coverage | 20 of 50 |
| Scores meeting the selectivity-margin cutoffs | **50** at 1.00 log units, **2** at 2.06 log units |

Not one of the 50 looks like the chemistry the scoring models learned from, so
every potency score is a guess made outside the range where those models have
ever been tested. All 50 affinity predictions are demoted to Tier C and carry
zero ranking weight.
The conventional "10-fold selective" bar is cleared by every candidate; propagate
the models' own error and that bar is a 0.97σ claim, and at 2σ two candidates
clear it. The report omits top-k probabilities because no ranked objective
supplied an uncertainty interval.

**Three procedures on the same 50**, including an SAscore-only ranking:

![The same 50 candidates under the legacy fixed-weight composite (50 distinct ranks), the evidence-tiered ranking (33 tied at rank 1), and the SAscore-only ranking (39 tied at rank 1)](../docs/figures/ranking-comparison-three-way.svg)

---

## 2. The control: we tested our own headline and mostly got it wrong

The obvious objection to a 33-way tie is that the input was pre-filtered on the
very properties being scored. So the control was pre-registered —
[VALIDATION_PLAN_control.md](../validation/PLAN_control.md) at commit `d273bb3`,
with seed, draw procedure and four numbered predictions fixed **before any
molecule was drawn** — then 50 molecules were drawn at random from each stage of
the cascade.

**Share tied at desirability 1.0000, full-population census:**

| | generated 25,000 | pool 7,498 | 229-set | released 50 |
|---|---|---|---|---|
| QED ≥ 0.70 | 74% | 90% | 96% | 98% |
| SAScore ≤ 3.0 | 89% | 92% | 87% | 78% |
| **tied at d = 1.0000** | **34%** | **41%** | **71%** | **66%** |
| median desirability | 0.9681 | 0.9800 | 1.0000 | 1.0000 |

Selection roughly doubles the tie, so the caveat is real. But **a third of the
unselected library already maxes out every ranking objective**, and the ranking
step this project set out to critique contributed none of the concentration —
the 229 were already 71% tied before the composite ran. Any replacement scoring
scheme should be measured against the 34% baseline, not against this shortlist.

**The four pre-registered predictions:**

| id | prediction | outcome |
|---|---|---|
| C1 | QED ≥ 0.70 share ≤ 78% in each draw | **partly** — held for the generated draw only |
| C2 | d = 1.0000 share ≤ 46% in each draw | **partly** — failed on the 229-set |
| C3 | peptides are the bottom five; small-molecule median higher | **held in full** |
| C4 | both shares monotone non-decreasing along the cascade | **partly** — QED only; the tie share falls at the last step |

**Three of four did not hold as stated. One held in full.** That is the finding,
not a disappointment: the concentration of drug-likeness is already complete
*before* the legacy composite runs.

**The same 14 ranking procedures on each population** — the released 50 against
three random draws of 50:

![The 50 released candidates under 14 ranking procedures](../docs/figures/ranking-combos.svg)
![50 control molecules drawn from the 229-molecule ranking input, ranked 14 ways](../docs/figures/ranking-combos-control-selective229.svg)
![50 control molecules drawn from the 7,498-molecule filtered pool, ranked 14 ways](../docs/figures/ranking-combos-control-pool.svg)
![50 control molecules drawn from the 25,000 generated, ranked 14 ways](../docs/figures/ranking-combos-control-generated.svg)

---

## 3. The geometry check: was the software aimed at the target at all?

No model, just coordinates. The docking box was positioned on the resting shape
of the receptor; the check asks whether it also lands on the activated shape.

| Structure | Box-to-pocket distance | Atoms inside the box |
|---|---|---|
| resting (6TPK) | 4.74 Å | 450 |
| activated (7QVM), as deposited | **163.99 Å** | **0** |
| activated (7QVM), after superposition | **4.40 Å** | **431** |

The gate is 5 Å. As deposited the check FAILs and names the protein it was
actually measuring — the G protein, at 133.6 Å. Superpose the two structures
first and the same check PASSes. Walkthrough:
[docs/alignment-check.md](../docs/alignment-check.md).

> These numbers come from the raw deposited structures, not from the original
> campaign's own coordinate frame. The mechanism transfers; the magnitude is
> specific to this pair of PDB entries.

---

## 4. What the molecules actually look like

Selected on **Tier A properties only** — values RDKit computes from the structure
itself, with no model and no applicability domain to fall outside of: PAINS pass,
then QED descending, then SAscore ascending. Reproduce with
`python tools/molecule_figures.py`.

**This is not a potency ranking.** No molecule below has measured OXTR activity
in this release, and none of the designed ones sits inside the affinity model's
applicability domain.

![Three released shortlist candidates with the highest deterministic drug-likeness](../docs/figures/molecules/shortlist.svg)
![Three candidates from the 229-molecule ranking input](../docs/figures/molecules/selective229.svg)
![Three candidates from the 7,498-molecule filtered pool](../docs/figures/molecules/pool.svg)
![Three candidates from the 25,000 unselected generated library](../docs/figures/molecules/generated.svg)
![The three known small-molecule agonists for this receptor](../docs/figures/molecules/reference.svg)

| Set | ID | QED | SA | MW | cLogP | TPSA |
|---|---|---:|---:|---:|---:|---:|
| released 50 | rank49 | 0.95 | 1.73 | 304 | 3.04 | 47.6 |
| released 50 | rank30 | 0.94 | 2.38 | 287 | 2.28 | 47.6 |
| released 50 | rank22 | 0.94 | 2.42 | 311 | 2.31 | 64.1 |
| 229-set | sel0016 | 0.95 | 3.57 | 306 | 2.46 | 66.0 |
| 229-set | sel0006 | 0.94 | 2.62 | 285 | 2.64 | 60.7 |
| 229-set | sel0031 | 0.93 | 1.65 | 269 | 2.39 | 47.6 |
| pool 7,498 | pool0036 | 0.94 | 1.85 | 329 | 2.65 | 49.4 |
| pool 7,498 | pool0002 | 0.94 | 1.85 | 319 | 2.08 | 66.8 |
| pool 7,498 | pool0016 | 0.94 | 1.69 | 280 | 2.97 | 42.2 |
| generated 25,000 | gen0047 | 0.93 | 2.44 | 272 | 3.47 | 42.6 |
| generated 25,000 | gen0008 | 0.93 | 2.81 | 349 | 2.85 | 35.6 |
| generated 25,000 | gen0009 | 0.91 | 1.78 | 282 | 3.68 | 41.6 |
| known agonist | LIT-001 | 0.49 | 3.61 | 532 | 4.20 | 85.7 |
| known agonist | TC OT 39 | 0.43 | 3.66 | 601 | 4.27 | 89.0 |
| known agonist | WAY-267464 | 0.28 | 3.05 | 582 | 4.07 | 126.2 |

**Read the last three rows against the first twelve.** LIT-001, TC OT 39 and
WAY-267464 are the only known non-peptide compounds that switch this receptor
on, which makes them the closest existing thing to what the campaign set out to
design. Every designed molecule above scores better on drug-likeness than all
three, and so does every one of the 50 released candidates without exception.

That sounds like a win and it is not one. Drug-likeness says nothing about
whether a molecule switches the receptor on, so a ranking built on it cannot
tell you what to synthesize. The table is the argument against its own top rows.

Two further facts from the same comparison. The three known agonists are
variations on one chemotype, with pairwise Morgan Tanimoto between 0.59 and
0.74, so the entire known small-molecule agonist space for this receptor is
essentially a single scaffold. And nothing in the shortlist resembles them: the
highest similarity between any of the 50 and any of the three is **0.17**. That
is the opportunity and the problem in one number. The campaign explored
chemistry nobody has tried, which is also chemistry no model has been trained
on, which is why every potency score for it is a guess.

The eight small-molecule *antagonists* in the reference set, built to stop
premature labor rather than start it, and the five peptides are not drawn here.
The peptides score d = 0.0000 and sit at the bottom of every oral-drug
desirability curve, which is prediction C3 above holding exactly as registered.
All 16 are in
[data/control/controls_reference.csv](../data/control/controls_reference.csv).

---

## 5. The faults this is built around

Each row is a way a modelling result can be confidently wrong, and the feature
that catches it. The numbers behind these were measured in the design campaign
this bench was built to audit; those released for publication are in
[verdict.md](../validation/verdict.md) and [data/shortlist/](../data/shortlist/).

| # | Fault | What answers it |
|---|---|---|
| 1 | **The search box was not on the drug target.** The activated structure sat far from the box, so every "activated" score measured the G protein instead. 7QVM ships with Gα/β/γ and scFv16 attached; 6TPK is receptor-only, which is how one shared box lands on the wrong protein — see [the worked example](#3-the-geometry-check-was-the-software-aimed-at-the-target-at-all) | **`audit/alignment.py`** — box-to-target distance in both shapes, a hard gate, and it names which protein was actually nearest |
| 2 | **Docking score is dominated by molecular size.** Two stages appeared to corroborate each other; partial out weight and the agreement vanished | **`audit/size_confound.py`** — raw, size-partialled and within-bin statistics returned together. No consensus claim without them |
| 3 | Controls and candidates were different modalities and sizes: ~1,000 Da peptide controls, ~300–500 Da small-molecule candidates. Given #2, a passing peptide control says little about a small-molecule setup | **Modality- and size-matched controls**, with both MW ranges printed side by side and a refusal if they do not overlap |
| 4 | **Circular validation.** The inactive structure's co-crystal ligand was itself a candidate control | **`structure_conflict`** on every control; self-docking reported separately as pose RMSD; the circular series held out as its own fold |
| 5 | Zero generated molecules were inside any scoring model's applicability domain — every number was an extrapolation | **`audit/applicability.py`** — self-calibrated domain floor, and out-of-domain means **abstain**, not a wider interval |
| 6 | A counter-screen run twice gave unrelated results, and the acted-on shortlist came from a run whose models were not in the repo | **`provenance/`** — content-derived run id, every input hashed, `verify` fails on disagreement |
| 7 | The source BiasNet validation could not resolve carbetocin from oxytocin | Bias is a **flag, never a ranker**. The TPP schema refuses to give a flag a weight |
| 8 | Single-conformer docking spread was the same size as the effects being reported; one candidate flipped sign | **`audit/replicates.py`** — mean ± sd over independent seeds, and `unresolved` when an effect does not clear its own scatter |
| 9 | Genotype "effects" were prediction noise from single-structure models | **`audit/null_models.py`** — same-sequence null. With one structure per sequence, every effect is `CONFOUNDED`, whatever its p-value |
| 10 | The generator favored molecules with hydrolytic and synthesis alerts | RDKit FilterCatalog (PAINS, Brenk) and SAScore as hard gates |
| 11 | **pChEMBL aggregation mixes pKi, pKd, pIC50 and pEC50**, discarding mechanism | Assay type and mechanism kept as columns throughout; direction-label coverage reported |

### The circularity problem, concretely

The two receptor structures were solved around two of the control ligands:

- **6TPK** (inactive) is human OXTR bound to **retosiban**, X-ray 3.20 Å.
- **7QVM** (active) is OXTR with **oxytocin** and a mini-Gα<sub>o</sub>11/q chimera
  (mGoqi), cryo-EM 3.25 Å.

So neither can test whether the docking setup *generalizes* — the pocket was built
around them. Both are usable only as redocking sanity checks, reported as pose
RMSD in their own section.

Every control in [`controls_oxtr.json`](../oxtr_design_bench/data/controls_oxtr.json)
carries a `structure_conflict` field that is **measured, not asserted**: a control
is a scaffold analog of a co-crystal ligand if it shares that ligand's Murcko
scaffold or sits at Morgan(r=3) Tanimoto ≥ 0.50 to it, and a test re-measures it.

That measurement corrected an assumption worth flagging: **atosiban is not an
independent control.** It is 1-deamino-2-D-Tyr(OEt)-4-Thr-8-Orn-oxytocin and sits
at Tanimoto 0.54 to the 7QVM co-crystal ligand. Carbetocin (0.69) and vasopressin
(0.67) likewise. Every clinical OXTR peptide is an oxytocin backbone analog, so
**on the peptide side there is essentially no structurally independent control**,
and the PASS/FAIL gate rests on the nonpeptide set instead.

That nonpeptide set is now **11 small molecules spanning 338–605 Da**, which
overlaps the candidates' range and so answers fault #3 above with controls rather
than a promise. Three of them — nolasiban, L-371,257 and cligosiban — are both
`structure_conflict: none` and size-matched, and are the only controls a
PASS/FAIL claim may rest on. All 16 controls carry a PubChem CID whose InChIKey a
network test re-verifies; none was transcribed from memory. Their drug-likeness
scores are in [control_verdict.md](../validation/control_verdict.md) and
[data/control/controls_reference.csv](../data/control/controls_reference.csv), and
one of them — SSR-126768A, an orally active antagonist that delayed parturition
in rats — **fails the tocolytic profile's own 600 Da gate by 4.5 Da**, which is
reported rather than hidden because it is evidence about the gate.

---

## 6. What the ranking redesign changes

The procedure this replaces was a fixed-weight linear composite over six
predicted properties. A leave-one-objective-out ablation found its ordering was
decided by its worst-behaved terms and barely at all by its well-behaved ones,
and underneath that, **no molecule in the library fell inside any scoring
model's applicability domain**.

Reweighting cannot repair that, because the weights were never the problem. The
problem is that unreliable predictions held ranking authority. So evidence is
tiered, and the TPP loader **refuses** to give a Tier C objective a weight:

| Tier | Admits | Authority |
|---|---|---|
| **A** | deterministic, or empirical with a published error | **ranks** |
| **B** | a model prediction *with* quantified uncertainty *and* the query inside the model's domain | **ranks, with an interval** |
| **C** | out-of-domain, unvalidated, or non-reproducible | gate or flag only — never a weight |

Tier is a property of the *prediction*, not the property: the same affinity
model is Tier B for an in-domain molecule and Tier C for an out-of-domain one,
so it is decided per molecule.

Three outputs replace the single score: **desirability aggregation** by
geometric mean (any included d = 0 sets the aggregate score to zero),
**Pareto non-dominated sorting** (no weights at all — the ranking that survives
the objection that the weights were arbitrary), and **Monte-Carlo rank
stability**, because a point rank implies a precision the inputs lack.

Run it:

```bash
oxtr-bench audit   --tpp tpps/tocolytic.yaml --scores data/shortlist                    --train data/shortlist/train_oxtr.csv                    --query data/shortlist/candidates.csv --out out/audit
oxtr-bench triage  --tpp tpps/tocolytic.yaml --scores data/shortlist --out out/triage
oxtr-bench compare --tpp tpps/tocolytic.yaml --scores data/shortlist --out out/compare
oxtr-bench manifest verify out/compare
```

The [original plan](../validation/PLAN.md) is preserved. [The verdict](../validation/verdict.md)
documents the retrospective analysis and the exploratory change to top-10 ablation.

---

## 7. Provenance

`oxtr-bench compare` records a content-derived run id, hashes every input score
table and both outputs, and writes them beside the results.
`oxtr-bench manifest verify --strict` refuses to certify a run made from a dirty
working tree, and fails if any input or output has changed since.

The shortlist's own ranking run has been traced to a specific run in the source
campaign store, matched by exact reproduction of all 50 recorded composite
scores. The step before it — the rule that chose the 229 — is not reproducible
from the surviving artifacts, and the file that recorded it was overwritten
after the run. That is the remaining provenance gap.

## 8. What is in this folder

| Path | What it is |
|---|---|
| [admet_ai/joint66/](admet_ai/joint66/) | offline ADMET-AI joint analysis over the released 50 and the 16 public controls, with its own run manifest and validation record |
| `admet_ai/joint66/review.html` | the browsable report for that analysis |

## 9. What this does not show

Three separate limits, in order of how much they matter: what the
benchmark cannot measure, what the audit could not reach a verdict on, and
what was not attempted this round.

### What the benchmark cannot validate

**The benchmark measures rediscovery of OXTR *binders*. It cannot measure
rediscovery of *agonists*.**

ChEMBL expresses individual measurements such as Ki, Kd, IC50, and EC50 on a
common pChEMBL scale. The dataset builder can average those different endpoint
types for a compound, so the resulting label can mix binding and functional
measurements. [ChEMBL documentation](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions#what-is-pchembl).

The potent end of the public small-molecule set is antagonist (the
retosiban/epelsiban diketopiperazine series), and known nonpeptide OXTR agonists
number in the single digits.

Consequently:

| Profile | Clinical need | Direction | Benchmarkable? |
|---|---|---|---|
| [`tocolytic`](../tpps/tocolytic.yaml) | preterm labor | antagonist | **yes** — enough antagonist series to hold out |
| [`labor_induction`](../tpps/labor_induction.yaml) | induction / augmentation | agonist | **no** — and this is the clinically motivating case |
| [`pph_heat_stable`](../tpps/pph_heat_stable.yaml) | PPH without a cold chain | agonist | **no** — peptide SAR not yet assembled |

All three ship and all three run end to end. A design-only profile produces
gates, applicability domain, audit, triage, abstentions and a manifest; what it
does not produce is a validation number. Each one states why, and what would
change it. The profiles were kept rather than cut so the limitation stays visible
instead of being worked around.

**Success here is honest reporting, not a high recovery number.** A negative
result with calibrated uncertainty and a stated abstention rate is a valid
headline — and on roughly ten usable folds, the likelier one.

### What the audit could not reach

The offline audit reports `FAIL` for applicability and the size confound,
`PARTIAL` for replicates, and `WARN` for the genotype null. Controls report
`NOT_RUN`. The alignment gate runs once receptor structures are supplied — see
[Was the software even looking at the drug target?](#3-the-geometry-check-was-the-software-aimed-at-the-target-at-all) — which takes
five of the six checks to a verdict. Integrity verification is a separate check
on the artifacts.

- **The control check cannot reach a verdict at all.** It reports NOT RUN, for
  two reasons that are both findings. Every control that was docked is an
  oxytocin-family peptide, and oxytocin is the co-crystal ligand of the active
  structure — so not one of them is structurally independent and nothing is left
  for a PASS to rest on. They also span 830–1084 Da against candidates at
  175–501 Da, and docking score is dominated by size, so they could not speak
  for these candidates even if they were independent.
- **No molecule qualifies for Tier B.** Zero of 50 are inside the affinity
  model's applicability domain, so the ranking rests entirely on Tier A
  drug-likeness properties. It cannot and does not claim anything about OXTR
  potency.
- **Nothing here is assayed.** There is no measured OXTR activity for any of
  these 50 compounds, so none of this shows the redesigned ranking finds better
  molecules — only that the old ordering depended on evidence that does not
  support an ordering.
- **The desirability thresholds are drug-likeness precedents, not target
  values.** Each is cited in the profile. They encode "looks like an orally
  available small molecule", not "will work as a tocolytic".
- **Only 20 of the 50 have released docking replicates**, so every
  replicate-based verdict speaks about those 20.

### Not attempted this round

Not done: no model is trained or shipped, so the rediscovery benchmark still
measures the nearest-neighbour baseline against itself; no new docking was run
this round, and the alignment check confirms the box is on the pocket without
rescoring anything through it.

Design runs on private data are **not** performed here or at the event.
