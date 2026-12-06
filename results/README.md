# Results

Every headline number this project reports, in one place, with the figure that
shows it. Nothing here is new: each row restates a result recorded in
[verdict.md](../verdict.md) or [control_verdict.md](../control_verdict.md) and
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
| Candidates inside the affinity applicability domain | **0 of 50**, against the supplied 381-entry reference |
| Highest drug-likeness desirability | **33 tied at 1.0** |
| Agreement with the reconstructed legacy composite | tie-aware Spearman **rho = −0.035** |
| Possible top-5 overlap with that composite | 0 to 2 of 5 |
| Possible top-10 overlap | 0 to 5 of 10 |
| Possible top-25 overlap | 10 to 18 of 25 |
| Replicate docking coverage | 20 of 50 |
| Scores meeting the selectivity-margin cutoffs | **50** at 1.00 log units, **2** at 2.06 log units |

All 50 affinity predictions are demoted to Tier C and carry zero ranking weight.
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
[VALIDATION_PLAN_control.md](../VALIDATION_PLAN_control.md) at commit `d273bb3`,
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
![Three public reference OXTR ligands](../docs/figures/molecules/reference.svg)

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
| reference | nolasiban | 0.87 | 2.82 | 338 | 2.87 | 62.1 |
| reference | retosiban | 0.66 | 4.21 | 495 | 2.04 | 105.0 |
| reference | epelsiban | 0.64 | 4.09 | 519 | 2.75 | 91.8 |

**Read the last three rows against the first twelve.** Nolasiban, retosiban and
epelsiban are real OXTR antagonists that reached clinical trials, and every
designed molecule above scores *better* on drug-likeness than any of them. That
is the whole argument in one table: drug-likeness is not a measure of whether a
molecule works, so a ranking built on it cannot tell you what to synthesize.

Peptides in the reference set — oxytocin, carbetocin and three others — are
omitted from the figure only because they draw illegibly at this size. They
score d = 0.0000 and sit at the bottom of every oral-drug desirability curve,
which is prediction C3 above holding exactly as registered.

---

## 5. Provenance

`oxtr-bench compare` records a content-derived run id, hashes every input score
table and both outputs, and writes them beside the results.
`oxtr-bench manifest verify --strict` refuses to certify a run made from a dirty
working tree, and fails if any input or output has changed since.

The shortlist's own ranking run has been traced to a specific run in the source
campaign store, matched by exact reproduction of all 50 recorded composite
scores. The step before it — the rule that chose the 229 — is not reproducible
from the surviving artifacts, and the file that recorded it was overwritten
after the run. That is the remaining provenance gap.

## 6. What is in this folder

| Path | What it is |
|---|---|
| [admet_ai/joint66/](admet_ai/joint66/) | offline ADMET-AI joint analysis over the released 50 and the 16 public controls, with its own run manifest and validation record |
| `admet_ai/joint66/review.html` | the browsable report for that analysis |

## 7. What this does not show

No molecule here is assayed. The redesigned ranking is not shown to find better
molecules — only that the old ordering rested on evidence that does not support
an ordering. The original counter-screening, ranking and docking run remains
unverified, and individual selectivity claims are unsupported. Full limits:
[What the benchmark cannot validate](../README.md#what-the-benchmark-cannot-validate)
and [What the audit could not reach](../README.md#what-the-audit-could-not-reach).
