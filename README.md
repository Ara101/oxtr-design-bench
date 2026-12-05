# oxtr-design-bench

A design-and-triage pipeline for **oxytocin receptor (OXTR) ligands for labor and
delivery** that works for small molecules and peptides through one interface, and
that measures how far to trust itself at every stage.

**Women's Health Research Acceleration Challenge** — Nucleate PNW, Creative
Destruction Lab Seattle, and Anthropic's AI for Science program, December 4–6,
2026. Built with Claude Code.

**Team.** [Keith Lionel Tukei](https://www.linkedin.com/in/kltukei/),
[Justina Žurauskienė](https://www.linkedin.com/in/justina-%C5%BEurauskien%C4%97-654b64106/),
Yashita Tanwar and
[Ike Keku](https://www.linkedin.com/in/ike-keku-27a2b6195/) —
[Imoukhuede Lab](https://sites.bioe.uw.edu/imoukhuede/), University of Washington
Bioengineering.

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

Open `out/compare/verdict.md` for the regenerated report. Verify from the repo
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

**One more check, if there is network.** The easiest result here to see at a
glance: a check that asks whether the software was even aimed at the drug
target. On two public structures it FAILs — the aim is off by 164 Å, and the
check names the *other* protein it was measuring instead — then PASSes at 4.4 Å
once the structures are lined up. It sits outside the offline path only because
it downloads the structures. See
[Was the software even looking at the drug target?](#was-the-software-even-looking-at-the-drug-target).

### Where to find each thing judges are scoring

| Criterion | Where |
|---|---|
| Women's health need | [The clinical problem](#the-clinical-problem), [The bottleneck this repo addresses](#the-bottleneck-this-repo-addresses) |
| MVP and approach | [What this does](#what-this-does), [examples/oxtr/README.md](examples/oxtr/README.md), [Claude's role](#claudes-role) |
| Validation and learning | [verdict.md](verdict.md), [VALIDATION_PLAN.md](VALIDATION_PLAN.md), [What the audit still cannot validate](#what-the-audit-still-cannot-validate) |
| Failure analysis | [The faults this is built around](#the-faults-this-is-built-around) — eleven, each with the check that catches it; [the alignment gate](#was-the-software-even-looking-at-the-drug-target) shown failing and passing |
| Translation | [Translation and next step](#translation-and-next-step) |
| Limits and responsibility | [What the benchmark cannot validate](#what-the-benchmark-cannot-validate), [Scope of the repository](#scope-of-the-repository) |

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

## What the benchmark cannot validate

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

## Was the software even looking at the drug target?

**The short version.** To test whether a molecule binds, you tell the software
where on the protein to look — a small box around the binding site. If that box
is pointed at the wrong place, the software still runs, still produces
confident-looking scores, and every one of them is about the wrong object. It
never complains. This is the check that asks, before anything else: *was the box
actually on the target?*

The drug target here is one protein that takes two shapes — a resting shape and
an activated one — and the campaign scored molecules against both. The box was
positioned using the resting shape. The question is whether that same box also
lands on the activated shape, or somewhere else entirely.

It lands somewhere else. The activated structure comes bundled with the other
proteins it grips when it switches on, and the box turned out to be sitting on
one of *those* — a different protein altogether. Every "activated-shape" score
was measuring the wrong molecule. Nothing in the output says so; the only way to
find out is to measure the distance, which is what this check does, and to
refuse to continue when it is too far.

The fix is to line the two shapes up first. After that, the box lands on the
target in both, and the check passes. Below is that failure and that fix, run on
public data anyone can download.

### Running it

This is the one part of the audit that needs network access: it fetches the two
receptor structures at runtime, because no coordinates are committed to this
repository (`data/receptors/` is git-ignored).

```bash
python -m oxtr_design_bench.docking.fetch_receptor --pdb-id 6TPK -o data/receptors/6TPK.pdb
python -m oxtr_design_bench.docking.fetch_receptor --pdb-id 7QVM -o data/receptors/7QVM.pdb

oxtr-bench audit --tpp tpps/labor_induction.yaml --modality small_molecule \
  --scores data/shortlist --train data/shortlist/train_oxtr.csv \
  --query data/shortlist/candidates.csv \
  --inactive-pdb data/receptors/6TPK.pdb --active-pdb data/receptors/7QVM.pdb \
  --out out/audit-raw
```

`--active-pdb` and `--inactive-pdb` take **file paths, not PDB IDs.** The box
derives itself from 6TPK's co-crystal ligand, so `--box` is not needed here.

**That run FAILs, and it should.** The two structures are published in
different coordinate systems, and nothing lines them up for you:

| shape | distance from box to the target (Å) | target atoms inside the box |
|---|---|---|
| activated (7QVM) | 163.99 | 0 |
| resting (6TPK) | 4.74 | 450 |

The gate is 5 Å. On the resting shape the box is 4.74 Å away with 450 atoms
inside it — on target. On the activated shape it is **164 Å away with nothing
inside it at all.** For scale, that is roughly thirty times the width of the
binding site: not a near miss, a different neighbourhood.

> the nearest thing to the box in the active file is chain A at 133.6 Å — that
> is what those scores were against.

Chain A is the G protein — the separate protein the receptor grabs when it
activates. So the check does not just say "wrong place", it names what was
scored instead. That is fault #1's mechanism exactly, caught by geometry alone,
with no model involved.

One caveat for anyone quoting this: the 164 Å comes from the raw published
files and is **not** the offset measured in the original campaign. What
transfers is the mechanism, not the number.

### The fix, and the same check passing

The check reports the problem but will not quietly fix it — a diagnosis that
silently repairs itself is one nobody ever sees. Lining the structures up is a
separate, deliberate step (`alignment.repair_alignment`): it rotates the two
shapes onto each other, trims both to the stretch of protein they share, and
removes the reference molecule from each binding site so neither side gets an
advantage. Because it removes those, the box can no longer be worked out
automatically and has to be supplied on the second run.

The two shapes line up to 2.55 Å across 241 matched reference points — close
enough to be the same protein, different enough to be two genuine shapes of it.
The same check then passes:

| shape | distance from box to the target (Å) | target atoms inside the box |
|---|---|---|
| activated (7QVM, aligned) | 4.40 | 431 |
| resting (6TPK, trimmed) | 4.74 | 450 |

Both now under the 5 Å gate, both with hundreds of atoms inside the box. One
check, two public structures, a FAIL and a PASS: the corrected setup is sound,
and the gate that would have caught the original error demonstrably works.

> **`repair_alignment` is not exposed on the CLI yet**, so the second run needs
> a few lines of Python against the module. Worth an `oxtr-bench repair`
> subcommand.

## What the audit still cannot validate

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

```bash
conda env create -f environment/environment.yml
conda activate oxtr-design-bench
pip install -e .
python -m pytest -m "not network"
```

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

## Status

The offline MVP is the released-score audit and ranking comparison. Source
study regeneration, Figures 8–10, the manuscript and pitch assets, and an
independent validation set are outside this workflow.

The alignment check has since been run against both public receptor entries,
taking five of the six audit checks to a verdict: it FAILs on the raw deposited
pair and PASSes on the superposed one. That is geometry, not chemistry — the
distances are computed from coordinates with no model in the path.

Not done: no model is trained or shipped, so the rediscovery benchmark still
measures the nearest-neighbour baseline against itself; no new docking was run
this round, and the alignment check confirms the box is on the pocket without
rescoring anything through it.

Design runs on private data are **not** performed here or at the event.

## Open items

Tracked in [NOTICE_TODO.md](NOTICE_TODO.md): confirmation of the copyright holder
and CoMotion's approval of the provisional [LICENSE](LICENSE); GNINA and BiasNet licence terms (unverified — DrugEx is MIT, verified);
organizer IP terms; which private-study numbers may be released; whether to
re-pull ChEMBL at assay level with mechanism retained, which is the one change
that could make an agonist profile benchmarkable.

---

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
