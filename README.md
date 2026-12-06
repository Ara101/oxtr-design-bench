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

### How the rankings compare, in detail

Two longer comparisons live in
[docs/ranking-comparisons.md](docs/ranking-comparisons.md): the same 50
candidates under three procedures (legacy composite, evidence-tiered,
SAscore-only), and all four populations under fourteen procedures with their
agreement statistics. Every headline number from both is collected in
[results/README.md](results/README.md). The 16 public reference controls under
fifteen procedures (the fourteen plus the four-method consensus) are shown below.

![The same 50 candidates under the legacy fixed-weight composite (50 distinct ranks), the evidence-tiered ranking (33 tied at rank 1), and the SAscore-only ranking (39 tied at rank 1)](docs/figures/ranking-comparison-three-way.svg)

### Where the 16 reference controls land under 15 ranking methods

One figure per control draw: each draw of 50 is ranked together with the 16 public
reference controls (66 molecules), and each control gets one mark per method. Methods are
grouped by how they combine criteria: merged into one weighted score (C01 to C06, C11,
C12, C13), Pareto fronts with no weights (C07, C14), and many weightings or methods with
ranks combined (C08, C09, C10 and the four-method consensus: weighted sum, TOPSIS, VIKOR,
PROMETHEE II). This is a robustness view, not a nomination list.

![Reference controls under 15 ranking methods, 25,000 generated draw](docs/figures/ranking-15ways-controls-generated.svg)

![Reference controls under 15 ranking methods, 7,498 filtered pool draw](docs/figures/ranking-15ways-controls-pool.svg)

![Reference controls under 15 ranking methods, 229 ranked draw](docs/figures/ranking-15ways-controls-selective229.svg)

- C01, the legacy composite, ranks no control: it needs affinity, bias and selectivity
  values the controls lack. The other 14 methods rank all or some of them.
- Controls' logS is main's Delaney ESOL value from `data/admet_ai/feature_matrix.json`.
  Cligosiban is outside the DrugBank domain, so C06, C10 and C14 give it no rank.
- The consensus ranks only the 5 peptide controls: its hERG/AMES/DILI screen holds all 11
  small molecules. It runs main's policy on ADMET-AI v2 ensemble means.
- Peptide positions are not meaningful: no method has a modality rule.
- No measured OXTR activity exists, so no method is shown to be better. All ranks are in
  [data/control/ranks_66_15ways.csv](data/control/ranks_66_15ways.csv); details in
  [docs/ranking-comparisons.md](docs/ranking-comparisons.md).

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
