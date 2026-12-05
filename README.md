# oxtr-design-bench

A design-and-triage pipeline for **oxytocin receptor (OXTR) ligands for labor and
delivery** that works for small molecules and peptides through one interface, and
that measures how far to trust itself at every stage.

**Women's Health Research Acceleration Challenge** — Nucleate PNW, Creative
Destruction Lab Seattle, and Anthropic's AI for Science program, December 4–6,
2026. Built with Claude Code.

| Submission component | Link |
|---|---|
| MVP / workflow | this repository |
| Project writeup (2–3 pp.) | `<LINK PENDING>` |
| Recorded demonstration (2–3 min) | `<LINK PENDING>` |
| Pitch deck | `<LINK PENDING>` |
| Evidence of the result | [verdict.md](verdict.md), against [VALIDATION_PLAN.md](VALIDATION_PLAN.md) |

> **Working sentence.** For computational drug-design groups working on OXTR
> ligands for labor and delivery, we will replace a fixed-weight ranking of
> generated candidates with an evidence-tiered one, measured by rank agreement,
> leave-one-objective-out ablation, and the share of molecules that qualify for
> ranking evidence at all — all pre-registered before either procedure ran.

> **Release status — read before making this repository public.** No licence is
> declared and no copyright is claimed; see [NOTICE_TODO.md](NOTICE_TODO.md).
> The holder is most likely UW and neither the PI nor UW CoMotion has signed
> off. The challenge requires a **public** repository link, and organizer IP
> terms have not been received. That conflict is unresolved: publishing this
> repository is a decision for the PI and CoMotion, not a submission formality.
> The 50 released shortlist structures in [`data/shortlist/`](data/shortlist/)
> are covered by an explicit, signed allow-list
> ([`RELEASED.txt`](data/shortlist/RELEASED.txt)); nothing else in the project
> is. Publication to a public git history is irreversible.

---

## For judges: the five-minute path

Everything below runs offline on data committed to this repository. No API key,
no network, no GPU, no docking install.

```bash
conda env create -f environment/environment.yml && conda activate oxtr-design-bench
pip install -e .
pytest -q                                              # 141 tests

# the before/after comparison, regenerated end to end
oxtr-bench compare --tpp tpps/tocolytic.yaml \
                   --scores data/shortlist \
                   --out out/compare \
                   --verdict out/verdict.md
oxtr-bench manifest verify out/compare                  # inputs, seeds, versions
diff verdict.md out/verdict.md                          # compare against the committed run
```

The run id in the regenerated verdict is derived from the inputs, so it should
match the committed one; `manifest verify` is what reports it if an input,
seed or pinned library version has moved.

**Input:** [`data/shortlist/`](data/shortlist/) — 50 candidate molecules from the
source design project, their deterministic properties, their model predictions,
and 120 raw per-conformer docking replicates. Released under a signed allow-list.

**Output:** [verdict.md](verdict.md) — the legacy fixed-weight ranking against
the evidence-tiered one, scored on eight metrics that were written down in
[VALIDATION_PLAN.md](VALIDATION_PLAN.md) and committed *before* either procedure
ran. All eight pre-registered predictions hold.

**The headline number is a negative one.** Zero of 50 molecules are inside the
affinity model's applicability domain, so none of them qualifies for Tier B
evidence and the ranking rests entirely on deterministic drug-likeness. The two
rankings agree at Spearman 0.372 and share 2 of their top 5. The nominal
"10-fold selectivity" cut that 50 of 50 molecules pass is a 0.97-sigma claim;
2 of 50 clear 2 sigma. That is the finding, and the pipeline is built to make
findings like it unmissable rather than to produce a better-looking list.

### Where to find each thing judges are scoring

| Criterion | Where |
|---|---|
| Women's health need | [The clinical problem](#the-clinical-problem), [The bottleneck this repo addresses](#the-bottleneck-this-repo-addresses) |
| MVP and approach | [What this does](#what-this-does), [examples/oxtr/README.md](examples/oxtr/README.md), [Claude's role](#claudes-role) |
| Validation and learning | [verdict.md](verdict.md), [VALIDATION_PLAN.md](VALIDATION_PLAN.md), [What the audit still cannot validate](#what-the-audit-still-cannot-validate) |
| Failure analysis | [The faults this is built around](#the-faults-this-is-built-around) — eleven, each with the check that catches it |
| Translation | [Translation and next step](#translation-and-next-step) |
| Limits and responsibility | [What the benchmark cannot validate](#what-the-benchmark-cannot-validate), [What this repo does not contain](#what-this-repo-does-not-contain) |

---

## The clinical problem

Oxytocin (Pitocin) is used to induce and augment labor. The effective dose varies
severalfold between patients, and overshooting is associated with uterine
hyperstimulation, fetal heart-rate changes, postpartum hemorrhage and cesarean
delivery. There were **3,628,934 births in the United States in 2024** (CDC/NCHS).

On the other side of the same receptor, preterm labor has no reliably effective
tocolytic: atosiban is licensed in the EU and not FDA-approved, and barusiban was
*more* OXTR-selective and still failed to delay delivery. For postpartum
hemorrhage, heat-stable carbetocin was non-inferior to oxytocin in the WHO
CHAMPION trial and needs no refrigeration — the one place where a designed
property has already changed practice.

Two figures often quoted alongside this — the share of births receiving oxytocin,
and the fold-range of effective doses — are **not stated here**, because they have
not been re-sourced to a current citation. They should not appear in anything
public until they are.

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
audit checks and the evidence-tiering logic, writing the 141 tests, and drafting
the documentation. Its most load-bearing contribution was adversarial rather
than generative — working through what the audit checks *could not* conclude,
which is how the control check came to report NOT RUN instead of PASS, and how
the structural-circularity measurement on the control list was added. Human
correction was required throughout on the domain claims: provenance of the
structures, which clinical figures could be cited, and what the released data
was permitted to contain.

Prompts and workflow steps worth reproducing are recorded alongside the writeup.

## What the benchmark cannot validate

**The benchmark measures rediscovery of OXTR *binders*. It cannot measure
rediscovery of *agonists*.**

Public pChEMBL values aggregate pKi, pKd, pIC50 and pEC50 — a binding constant
and a functional potency averaged into one figure, with mechanism discarded. The
potent end of the public small-molecule set is antagonist (the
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

## The faults this is built around

Each row is a way a modelling result can be confidently wrong, and the feature
that catches it. The numbers behind these were measured in a private study and
are `<APPROVAL PENDING>` until released.

| # | Fault | What answers it |
|---|---|---|
| 1 | Active-state receptor sat far from the search box; every "active" score was against the G protein. 7QVM contains Gα/β/γ and scFv16; 6TPK is receptor-only, which is how a shared box lands on the G protein | **`audit/alignment.py`** — box-on-pocket distance in both states, a hard gate, and it names which chain was actually nearest |
| 2 | **Docking score is dominated by molecular size.** Two stages appeared to corroborate each other; partial out weight and the agreement vanished | **`audit/size_confound.py`** — raw, size-partialled and within-bin statistics returned together. No consensus claim without them |
| 3 | Controls and candidates were different modalities and sizes: ~1,000 Da peptide controls, ~300–500 Da small-molecule candidates. Given #2, a passing peptide control says little about a small-molecule setup | **Modality- and size-matched controls**, with both MW ranges printed side by side and a refusal if they do not overlap |
| 4 | **Circular validation.** The inactive structure's co-crystal ligand was itself a candidate control | **`structure_conflict`** on every control; self-docking reported separately as pose RMSD; the circular series held out as its own fold |
| 5 | Zero generated molecules were inside any scoring model's applicability domain — every number was an extrapolation | **`audit/applicability.py`** — self-calibrated domain floor, and out-of-domain means **abstain**, not a wider interval |
| 6 | A counter-screen run twice gave unrelated results, and the acted-on shortlist came from a run whose models were not in the repo | **`provenance/`** — content-derived run id, every input hashed, `verify` fails on disagreement |
| 7 | A pathway-bias model mis-ordered the two ligands whose behaviour is actually documented | Bias is a **flag, never a ranker**. The TPP schema refuses to give a flag a weight |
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
geometric mean (any d = 0 eliminates, which a weighted sum cannot do),
**Pareto non-dominated sorting** (no weights at all — the ranking that survives
the objection that the weights were arbitrary), and **Monte-Carlo rank
stability**, because a point rank implies a precision the inputs lack.

Run it:

```bash
oxtr-bench audit   --tpp tpps/tocolytic.yaml --scores data/shortlist                    --train data/shortlist/train_oxtr.csv                    --query data/shortlist/candidates.csv --out out/audit
oxtr-bench triage  --tpp tpps/tocolytic.yaml --scores data/shortlist --out out/triage
oxtr-bench compare --tpp tpps/tocolytic.yaml --scores data/shortlist --verdict verdict.md
oxtr-bench manifest verify out/compare
```

Metrics were pre-registered in [VALIDATION_PLAN.md](VALIDATION_PLAN.md) before
either procedure ran; results are in [verdict.md](verdict.md).

## What the audit still cannot validate

The six checks now run against real scores, and three of them FAIL. That is the
intended behaviour: a check that fails has found something.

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
- **Only 20 of the 50 were ever docked** with replicates, so every
  replicate-based verdict speaks about those 20.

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
use. `oxtr-bench compare` against a pre-registered plan is a drop-in step before
a shortlist leaves the computational group.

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

```bash
conda env create -f environment/environment.yml
conda activate oxtr-design-bench
pip install -e .
pytest
```

RDKit and scikit-learn are pinned exactly: RDKit changes fingerprints between
releases and scikit-learn changes predictions, so a floating version silently
changes whether the pipeline abstains. The manifest records both and `verify`
reports when either has moved.

## What this repo does not contain

- candidate structures, shortlists or rankings from any private design run
- model weights of any kind, and nothing here trains a model
- receptor coordinates, ChEMBL dumps, or structure-prediction outputs

Public data — ChEMBL bioactivity, PubChem control structures, RCSB receptors — is
fetched **at runtime** and hashed into the run manifest, so the repo owns its own
provenance chain rather than redistributing a third-party dump.

Anything the pipeline *generates* is recorded as a salted hash plus aggregate
properties unless `--keep-structures` is passed, and that flag is refused in
benchmark mode. `tools/leak_check.py` enforces the rest against the working tree
**and the full git history**, using a deny-list built from generated molecules
only and kept outside the repo.

## Status

Pre-event foundation: clean-room audit core, repo scaffolding, leak-check
tooling, TPP schema and profiles, verified public control list, modality
interface, rediscovery benchmark, uncertainty-aware triage, run-manifest
verification, reports. 141 tests pass on public and synthetic data.

The audit now runs on the real released shortlist: six checks with verdicts,
three of them FAIL, and the control check reports NOT RUN because no
structurally independent control was ever docked. The ranking redesign runs and
the before/after comparison is in verdict.md against pre-registered metrics.

Not done: no model is trained or shipped, so the rediscovery benchmark still
measures the nearest-neighbour baseline against itself; no new docking was run
this round.

Design runs on private data are **not** performed here or at the event.

## Open items

Tracked in [NOTICE_TODO.md](NOTICE_TODO.md): licence and copyright holder (PI, UW
CoMotion); GNINA and BiasNet licence terms (unverified — DrugEx is MIT, verified);
organizer IP terms; which private-study numbers may be released; whether to
re-pull ChEMBL at assay level with mechanism retained, which is the one change
that could make an agonist profile benchmarkable.
