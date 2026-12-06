# oxtr-design-bench

A design-and-triage pipeline for **oxytocin receptor (OXTR) ligands for labor and
delivery** that measures how far to trust itself at every stage. One interface covers both
small molecules and peptides; the audit and ranking comparison reported here was
run on 50 small-molecule candidates, and it leaves their potency unranked for
want of supporting evidence.

**Women's Health Research Acceleration Challenge** — Nucleate PNW, Creative
Destruction Lab Seattle, and Anthropic's AI for Science program, December 4–6,
2026. Built with Claude Code.

**Team.** [Keith Lionel Tukei](https://www.linkedin.com/in/kltukei/),
[Justina Žurauskienė](https://www.linkedin.com/in/justina-%C5%BEurauskien%C4%97-654b64106/),
Yashita Tanwar and
[Ike Keku](https://www.linkedin.com/in/ike-keku-27a2b6195/) —
[Imoukhuede Lab](https://sites.bioe.uw.edu/imoukhuede/), University of Washington
Bioengineering.

## In brief

**What it is.** An audit and ranking layer that sits downstream of a generative
drug-design pipeline and reports which of its scores can support a shortlist
decision. Six checks, each aimed at a specific way a modelling result can be
confidently wrong, plus a ranking procedure that refuses to rank on evidence it
cannot stand behind.

**What it found.** Run against a real 50-candidate OXTR shortlist: **zero of 50**
molecules fall inside any scoring model's applicability domain, so every affinity
prediction is demoted and **33 candidates tie at rank 1** with nothing to separate
them. The redesigned order correlates with the original at **ρ = −0.035**. Under
the nominal 10-fold selectivity bar all 50 pass — that bar is a 0.97σ claim, and
at 2σ two pass.

**And the tie was then controlled.** Those 50 are a selected set, so a
pre-registered control drew 50 at random from each stage of the cascade behind
them. The share tied at the top runs **34% → 41% → 71% → 66%** from the
unselected 25,000-molecule library to the shortlist: selection roughly doubles
the tie, but a third of the *unselected* library already maxes out every ranking
objective, so about half of it is the desirability curves themselves — and the
ranking step this comparison is about contributed none of it. See
[control_verdict.md](control_verdict.md).

**What it does not show.** Nothing here is assayed. There is no measured OXTR
activity for any of these 50 compounds, so this is not evidence that the
redesigned ranking finds *better* molecules — only that the original ordering
rested on evidence that cannot support an ordering. Full limits:
[What this does not show](#what-this-does-not-show).


| Submission component | Link |
|---|---|
| MVP / workflow | this repository |
| Project writeup (2–3 pp.) | `<LINK PENDING>` |
| Recorded demonstration (2–3 min) | `<LINK PENDING>` |
| Pitch deck | `<LINK PENDING>` |
| Evidence of the result | [verdict.md](verdict.md) and the [original plan](VALIDATION_PLAN.md) |

> **Working sentence.** For computational teams evaluating OXTR candidates for
> labor and delivery research, we audit which scores can support a shortlist
> decision. We compare the fixed-weight baseline with a ranking that records
> eligibility, demotions, and ties on the same 50 candidates.

> **Release status.** Released with the PI's sign-off and the agreement of the
> manuscript co-authors, under [PolyForm Noncommercial 1.0.0](LICENSE) — free for
> research and teaching, commercial rights reserved, because the method here is an
> intermediate stage of ongoing research. That licence is **provisional**: UW
> CoMotion has not approved it and may replace it. PolyForm Noncommercial is not
> an OSI-approved open-source licence. The
> [shortlist release record](data/shortlist/RELEASED.txt) documents the recorded
> scope. See [NOTICE_TODO.md](NOTICE_TODO.md) for what remains open.

---

![Legacy composite versus evidence-tiered ranking on the same 50 candidates: the legacy order assigns 50 distinct ranks; the evidence-tiered order leaves 33 tied at rank 1, with none of the 50 inside any scoring model's applicability domain](docs/figures/ranking-comparison.svg)

The same 50 candidates under both procedures. The legacy composite separates all
50. The evidence-tiered procedure demotes every affinity prediction for want of
applicability-domain support, which leaves 33 of them tied at the top with
nothing to tell them apart. Reproduce with `oxtr-bench compare`; the numbers are
in [verdict.md](verdict.md).

---

## For judges: the five-minute path

After the one-time environment setup, this demo runs offline from a clean
checkout using the committed score tables. It needs no API key, GPU, or docking
binary.

```bash
conda env create -f environment/environment.yml
conda activate oxtr-design-bench
pip install -e .
python -m pytest -m "not network"
oxtr-bench compare --out out/compare
oxtr-bench manifest verify out/compare --strict
```

Open `out/compare/verdict.md` for the regenerated report. It is the tool's raw output and is laid out differently from the committed [verdict.md](verdict.md), which is the same run written up for a reader; every figure agrees (rho = -0.035, 33 tied, 0 of 50 in domain, 50 at the nominal cutoff and 2 at 2 sigma). Verify from the repo
root so manifest paths resolve. The run ID includes the code revision and
libraries. A clean commit and matching inputs support reproducing a specific run.

**Input.** [Released score tables](data/shortlist/) for 50 candidates, including
120 inherited docking scores covering 20 candidates.

**Baseline and test.** Reconstruct the legacy composite on the same inputs and
compare it against the evidence-tiered procedure. The demo passes when unsupported
affinity scores receive zero ranking weight, ties receive shared ranks, and the
verifier catches a changed input or report. This is a retrospective workflow
test. The [verdict](verdict.md) documents deviations from the original plan.

**Result and failure case.** Zero of 50 candidates are within the affinity
model's measured applicability domain. The workflow demotes all 50 affinity
predictions and reports a 33-way tie at the highest drug-likeness desirability.
The user sees why these inputs fail to support an OXTR potency ranking. The
historical counter-screening run and individual selectivity claims remain unverified.

**One more check, if you have network access.** The easiest result here to see at a
glance: a check that asks whether the software was even aimed at the drug
target. On two public structures it FAILs — the aim is off by 164 Å, and the
check names the *other* protein it was measuring instead — then PASSes at 4.4 Å
once the structures are lined up. It sits outside the offline path only because
it downloads the structures. See
[Was the software even looking at the drug target?](#was-the-software-even-looking-at-the-drug-target).

### Where to find each thing judges are scoring

Every result below is also collected in one place, with its figure, in
[results/README.md](results/README.md).

| Criterion | Weight | Where |
|---|---|---|
| Women's health need | 20 | [The clinical problem](#the-clinical-problem), [The bottleneck this repo addresses](#the-bottleneck-this-repo-addresses) |
| MVP and approach | 25 | [What this does](#what-this-does), [examples/oxtr/README.md](examples/oxtr/README.md), [Claude's role](#claudes-role) |
| Validation and learning | 25 | [results/README.md](results/README.md) for all of it at once. In detail: [verdict.md](verdict.md) and its [plan](VALIDATION_PLAN.md); the control that tests this repo's own headline — [control_verdict.md](control_verdict.md) and its [pre-registration](VALIDATION_PLAN_control.md), committed before any molecule was drawn, **3 of 4 predictions did not hold as stated**; failure analysis in [The faults this is built around](#the-faults-this-is-built-around) — eleven, each with the check that catches it — and [the alignment gate](#was-the-software-even-looking-at-the-drug-target) shown failing and passing; limits in [What the benchmark cannot validate](#what-the-benchmark-cannot-validate) and [What the audit could not reach](#what-the-audit-could-not-reach) |
| Translation potential | 10 | [Translation and next step](#translation-and-next-step) — who adopts it, how it integrates, the next validation step |
| Translation pathway | 10 | [Translation and next step](#translation-and-next-step) — market assumptions, competition, regulatory exposure |
| 3-minute pitch | 10 | the submitted deck |

---

## The clinical problem

Oxytocin (Pitocin) is used to induce and augment labor. The effective dose varies
severalfold between patients, and overshooting is associated with uterine
hyperstimulation, fetal heart-rate changes, postpartum hemorrhage and cesarean
delivery. There were **3,628,934 births in the United States in 2024** (CDC/NCHS).

In preterm labor, tocolytics can delay delivery in the short term. More
effective options remain a research goal.
[Cochrane review](https://www.cochrane.org/evidence/CD014978_are-medicines-delay-start-labour-tocolytics-effective-delaying-preterm-birth).
After vaginal birth, heat-stable carbetocin met the CHAMPION trial's
noninferiority criterion for the composite of blood loss of at least 500 mL or
additional uterotonic use. The separate outcome of blood loss of at least
1,000 mL did not meet that criterion.
[CHAMPION trial](https://pubmed.ncbi.nlm.nih.gov/29949473/).

Two figures often quoted alongside this — the share of births receiving oxytocin
and the fold-range of effective doses — remain **not stated here**: neither has
been re-sourced to a current citation. What is sourced is the trend. Induction of
labor among US singleton births rose from 24.9% to 34.5% between 2016 and 2024
(NCHS). Dose requirements vary between individuals, with higher maximum doses
associated with diabetes, fetal macrosomia, intrapartum fever, magnesium
administration and induction itself, and rare OXTR variants have been identified
in laboring women requiring high doses.

**Why a Gq-preferring agonist is the design target.** Prolonged exposure
desensitizes the receptor: in cultured human myometrial cells, 10 nM oxytocin
half-inactivated responsiveness after 4.2 hours, and intermittent exposure
preserves responsiveness better than continuous exposure does. Part of why the
dose climbs is that the receptor stops answering. A ligand that drives
Gq-mediated contraction while engaging less β-arrestin is the mechanistic
hypothesis behind the `labor_induction` profile — a hypothesis, not a result.
Our lab's review of the OXTR lifecycle sets out that evidence and what remains
unresolved: [Žurauskienė et al., *Front. Endocrinol.* 2026](https://doi.org/10.3389/fendo.2026.1996063).

## The bottleneck this repo addresses

Not generating molecules. **Telling a good design from a modelling artifact
before anyone spends money on synthesis.**

AI drug-design outputs look convincing. The standard checks miss three things
that are easy to miss and fatal when missed: size confounds that make two methods
look like they agree, circular controls that validate a pocket against the
molecule it was solved around, and out-of-domain extrapolation that prints a
number with no support behind it.

So every stage here reports what it cannot tell you, and the pipeline **abstains**
rather than guessing.

## What this does

```
oxtr-bench tpp list                                     # what exists, what can be validated
oxtr-bench controls list -v                             # public controls and their conflicts
oxtr-bench backends                                     # which docking tools are present
oxtr-bench dataset build --target OXTR --out out/data   # public data, fetched at runtime
oxtr-bench audit     --tpp tpps/tocolytic.yaml --modality small_molecule
oxtr-bench bench rediscovery --tpp tpps/tocolytic.yaml --split scaffold
oxtr-bench manifest verify out/bench
```

A full worked example, including peptide mode and the cluster scripts, is in
[examples/oxtr/README.md](examples/oxtr/README.md).

### One interface, two modalities

Audit, benchmark and triage never branch on modality. Each implements the same
protocol — `represent`, `featurize`, `propose`, `gates`, `dock`,
`domain_distance`, `cost_proxy` — so a check written once applies to both.

| | Small molecule | Peptide |
|---|---|---|
| Representation | SMILES | sequence + bridge chemistry, non-natural residues |
| `propose()` | external generator (DrugEx, MIT; no weights here) | position-wise analog enumeration on the oxytocin scaffold |
| Gates | Lipinski/QED, PAINS, Brenk, SAScore | protease sites, aggregation proxy, SPPS cost, ambient-stability proxy — **Lipinski/ADMET rules do not apply and are not applied** |
| Docking | GNINA | backend `none`: reports "not run" rather than a score a rigid-receptor function cannot support above ~1,000 Da |
| Domain | Morgan Tanimoto vs training, self-calibrated floor | sequence identity to known OT/AVP-family peptides |

Objectives, gates, controls, counter-targets and the docking backend all come
from a profile in [`tpps/`](tpps/). Nothing about OXTR is hard-coded in the code.

### Claude's role

Claude is **not in the scoring path.** No ranking, gate, verdict or number in
[verdict.md](verdict.md) comes from a language model; every one is computed by
deterministic code in this repository and reproducible from the committed data.
That is deliberate — the whole argument here is about which evidence may hold
ranking authority, and an unvalidated model output may not.

Claude Code (`claude-opus-5-5`) was used to build the pipeline: implementing the
audit checks and the evidence-tiering logic, writing tests, and drafting
the documentation. Its most load-bearing contribution was adversarial rather
than generative — working through what the audit checks *could not* conclude,
which is how the control check came to report NOT RUN instead of PASS, and how
the structural-circularity measurement on the control list was added. Human
correction was required throughout on the domain claims: provenance of the
structures, which clinical figures could be cited, and what the released data
was permitted to contain.

For the final review pass, Codex checked the original audit against this checkout,
corrected the report and provenance checks, and reran the offline evaluation.

## The faults this is built around

Each row is a way a modelling result can be confidently wrong, and the feature
that catches it. The numbers behind these were measured in the design campaign
this bench was built to audit; those released for publication are in
[verdict.md](verdict.md) and [data/shortlist/](data/shortlist/).

| # | Fault | What answers it |
|---|---|---|
| 1 | **The search box was not on the drug target.** The activated structure sat far from the box, so every "activated" score measured the G protein instead. 7QVM ships with Gα/β/γ and scFv16 attached; 6TPK is receptor-only, which is how one shared box lands on the wrong protein — see [the worked example](#was-the-software-even-looking-at-the-drug-target) | **`audit/alignment.py`** — box-to-target distance in both shapes, a hard gate, and it names which protein was actually nearest |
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

Every control in [`controls_oxtr.json`](oxtr_design_bench/data/controls_oxtr.json)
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
scores are in [control_verdict.md](control_verdict.md) and
[data/control/controls_reference.csv](data/control/controls_reference.csv), and
one of them — SSR-126768A, an orally active antagonist that delayed parturition
in rats — **fails the tocolytic profile's own 600 Da gate by 4.5 Da**, which is
reported rather than hidden because it is evidence about the gate.

## What the ranking redesign changes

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

The [original plan](VALIDATION_PLAN.md) is preserved. [The verdict](verdict.md)
documents the retrospective analysis and the exploratory change to top-10 ablation.

### Three ranking procedures side by side

> **Branch note (`notes/ranking-redesign`).** The third column is computed by
> `oxtr_design_bench/triage/combos.py` (row C03 of the 14 ways below). The ranking
> in the pipeline is unchanged from main. No measured OXTR activity exists for the 50
> candidates, so none of the three is shown to be better.
>
> **An alternative implementation is kept separately.** The same third procedure coded as a
> pipeline change (category rules, soft floor, SAscore-only profile) lives in
> [alternatives/category_rules/](alternatives/category_rules/README.md). It is not used by
> the pipeline, the tests or the profiles in this repo, and every file in it is labelled as an
> alternative. It gives the same numbers (39 tied, rho -0.267).

![The same 50 candidates under the legacy fixed-weight composite (50 distinct ranks), the evidence-tiered ranking (33 tied at rank 1), and the SAscore-only ranking (39 tied at rank 1)](docs/figures/ranking-comparison-three-way.svg)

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
[tools/make_three_way_figure.py](tools/make_three_way_figure.py)); every number in it is read
from `combos.json`. The combos run needs the released-50 ADMET table, which is local only
(see "Ranked 14 ways" below).

The third column ranks on one term because the project is not focused on oral drugs, so QED,
solubility and TPSA shape (derived from oral small-molecule data) are left out of it. The cost
is resolution: 39 of 50 tie. SAscore itself is not oral-specific, but it was fitted on
drug-like small molecules and does not apply to peptides. Details and sources are in
[docs/oral-drug-terms.md](docs/oral-drug-terms.md). Literature is in [notes.md](notes.md).

### Ranked 14 ways: the released 50 and three control sets of 50

**This is a robustness check, not a set of nominations.** It asks one question:
does the conclusion survive the choice of ranking rule? Running 14 procedures over
the same molecules tests whether the result is an artifact of one scoring scheme.
No molecule here is recommended, and nothing in this section ranks on evidence the
[evidence tiers](#what-the-ranking-redesign-changes) exclude.

Where a set of 50 was drawn from decides what its rankings can show, so each figure
title names its source. The control draws are documented in
[data/control/README.md](data/control/README.md) and [control_verdict.md](control_verdict.md):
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

![The 50 released candidates under 14 ranking procedures](docs/figures/ranking-combos.svg)

![50 control molecules drawn from the 229-molecule ranking input, ranked 14 ways](docs/figures/ranking-combos-control-selective229.svg)

![50 control molecules drawn from the 7,498-molecule filtered pool, ranked 14 ways](docs/figures/ranking-combos-control-pool.svg)

![50 control molecules drawn from the 25,000 generated, ranked 14 ways](docs/figures/ranking-combos-control-generated.svg)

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
  [control_verdict.md](control_verdict.md) reports for the three control sets.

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
[docs/oral-drug-terms.md](docs/oral-drug-terms.md); the literature is in [notes.md](notes.md).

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

## Was the software even looking at the drug target?

Before any chemistry, one check asks whether the search box was aimed at the
drug target at all. If it is pointed at the wrong place the software still runs,
still produces confident scores, and every one of them is about the wrong
object. It never complains.

Run on the two published OXTR structures, it **FAILs**: the box lands 163.99 Å
from the activated receptor with zero of its atoms inside, and the check names
what *was* being measured — chain A, the G protein the receptor grips when it
switches on. Superpose the two structures first and the same check **PASSes** at
4.40 Å with 431 atoms inside. The gate is 5 Å.

One check, two public structures, a FAIL and a PASS, computed from coordinates
with no model in the path. The number is from the raw deposited files and is not
the offset measured in the original campaign; what transfers is the mechanism.

**[Full walkthrough, with the commands and both tables →](docs/alignment-check.md)**


## What this does not show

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
| [`tocolytic`](tpps/tocolytic.yaml) | preterm labor | antagonist | **yes** — enough antagonist series to hold out |
| [`labor_induction`](tpps/labor_induction.yaml) | induction / augmentation | agonist | **no** — and this is the clinically motivating case |
| [`pph_heat_stable`](tpps/pph_heat_stable.yaml) | PPH without a cold chain | agonist | **no** — peptide SAR not yet assembled |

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
[Was the software even looking at the drug target?](#was-the-software-even-looking-at-the-drug-target) — which takes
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


## Translation and next step

**Who adopts this.** Academic and biotech computational chemistry groups that
run generative design and then have to decide what to synthesize. The unit of
value is a synthesis decision avoided: a single small-molecule series pushed to
synthesis and assay on a modelling artifact costs far more than the audit that
would have caught it. The second adopter is the reviewer — a funder, an internal
go/no-go committee, or a journal — who currently has no way to ask a design
pipeline what it cannot tell them.

**How it integrates.** The pipeline consumes a CSV of candidates plus their
predicted properties, which is what every design stack already produces, and a
YAML profile describing the target. It does not require adopting the generator,
the docking backend or the models — it sits downstream of whatever is already in
use. `oxtr-bench compare` can be run before a shortlist leaves the computational
group.

**Market assumptions and competition.** The near neighbours are compound triage
and ADMET filtering platforms, which rank, and reproducibility tooling, which
records. Neither refuses. The claim here is that the missing primitive is
abstention with a stated reason, and that assumption has not been market-tested;
no adopter interview has been conducted.

**Regulatory pathway.** None applies to this repository. It is research
software, not a device and not a clinical decision tool, and it touches no
patient data. Regulatory exposure begins only for a molecule that eventually
emerges, on the ordinary IND path, and nothing here is near that.

**The next validation step is the one that matters most.** Nothing in this
repository is assayed, so it cannot yet show the redesigned ranking finds better
molecules — only that the old ordering rested on evidence that does not support
an ordering. The test is a retrospective one on a target where held-out measured
activity exists: run both procedures, and check whether the molecules the
evidence tiers refuse to rank are the ones that fail. That requires no new
chemistry and is the first thing to do after the event.

## Install

The commands are in [the five-minute path](#for-judges-the-five-minute-path)
above; this is the reason behind one of them.

RDKit and scikit-learn are pinned exactly: RDKit changes fingerprints between
releases and scikit-learn changes predictions, so a floating version silently
changes whether the pipeline abstains. The manifest records both and `verify`
reports when either has moved.

## Scope of the repository

The 50-candidate score bundle is committed. The historical ranked export, model
weights, receptor coordinates, and the larger generated pool are outside it.
The demo uses the released score tables as inputs.

Other workflows can fetch public ChEMBL activity data and RCSB receptor
coordinates. Public control structures are packaged with the repo.

`tools/leak_check.py` scans the working tree and Git patches for known private
identifiers and deny-listed structures. It takes a private deny-list kept
outside the repo and applies the current path allow-list to the scan.

## Open items

Tracked in [NOTICE_TODO.md](NOTICE_TODO.md): confirmation of the copyright holder
and CoMotion's approval of the provisional [LICENSE](LICENSE); GNINA and BiasNet licence terms (unverified — DrugEx is MIT, verified);
organizer IP terms; which private-study numbers may be released; whether to
re-pull ChEMBL at assay level with mechanism retained, which is the one change
that could make an agonist profile benchmarkable.

---

## Optional ADMET-AI joint analysis

The experimental workflow in [analyses/admet_ai/README.txt](analyses/admet_ai/README.txt)
adds local ADMET-AI predictions for the released 50 molecules and all 16 public
reference controls. It provides a [66-row feature matrix](data/admet_ai/feature_matrix.json),
[four-method consensus and sensitivity results](results/admet_ai/joint66/analysis.json),
and an [offline HTML report](results/admet_ai/joint66/review.html).

It uses a separate optional environment and leaves the default benchmark ranking
and dependencies unchanged. ADMET/ESOL applicability is unestablished, so these
predictions retain Tier C status. The provisional screen yields 28 jointly ranked
rows and 38 holds; neither status establishes experimental safety or OXTR activity.
The full-library selection baseline has not been remeasured. Download or clone the
report directory to view the HTML locally; GitHub displays its source.

## Collaborators

| | GitHub |
|---|---|
| Keith Lionel Tukei | [@Ara101](https://github.com/Ara101) |
| Justina Žurauskienė | |
| Yashita Tanwar | |
| Ike Keku | |

[Imoukhuede Lab](https://sites.bioe.uw.edu/imoukhuede/), University of Washington
Bioengineering.

**Repository:** <https://github.com/Ara101/oxtr-design-bench>
