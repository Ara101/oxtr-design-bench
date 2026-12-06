# oxtr-design-bench

**Which AI-designed drug candidates are worth making?** This is the check that
answers it, and on our own shortlist of 50 the answer was none of them yet.

Not one of the 50 looked like chemistry the scoring models had ever been trained
on, so every potency score was a guess. Strip those out and 33 of the 50 tie for
first with nothing to tell them apart. A second workflow, ranking only on
properties we can compute, is stable and reproducible and puts **oxytocin**, a
drug that demonstrably works, 23rd of 28. Both roads end in the same place:
nothing here measures whether a molecule actually switches the receptor on.

**Women's Health Research Acceleration Challenge.** Nucleate PNW, Creative
Destruction Lab Seattle, and Anthropic's AI for Science program, December 4–6,
2026. Built with Claude Code.

**Team.** [Keith Lionel Tukei](https://www.linkedin.com/in/kltukei/),
[Justina Žurauskienė](https://www.linkedin.com/in/justina-%C5%BEurauskien%C4%97-654b64106/),
Yashita Tanwar and
[Ike Keku](https://www.linkedin.com/in/ike-keku-27a2b6195/).
[Imoukhuede Lab](https://sites.bioe.uw.edu/imoukhuede/), University of Washington
Bioengineering.

| Submission component | Link |
|---|---|
| MVP / workflow | this repository |
| Project writeup | [submission/project-writeup.pdf](submission/project-writeup.pdf) |
| Recorded demonstration | `<LINK PENDING>` |
| Pitch deck | `<LINK PENDING>` |

---

## Background

Every year about 130 million women give birth. Around **14 million** of them
bleed dangerously afterwards, and roughly **45,000 die**
([WHO, 2025](https://www.who.int/news/item/05-10-2025-global-health-agencies-issue-new-recommendations-to-help-end-deaths-from-postpartum-haemorrhage)).
In close to seven out of ten of those cases the cause is the same thing: the
uterus does not contract the way it should after delivery.

The oxytocin receptor sits at the centre of that. It drives the contractions
that move labor along, and then the ones that clamp down on bleeding once the
baby is out. Oxytocin, sold as Pitocin, is one of the most widely used drugs in
obstetrics. It is given to start or strengthen labor, and it is a first-line
treatment for bleeding after birth. In the United States alone there were
**3,628,934 births in 2024** (CDC/NCHS).

It has one serious limitation. Women respond to it very differently. The dose
needed for effective contractions varies several times over between patients,
and nobody can predict in advance what a given woman will need, so clinicians
start low and work upward. Too much causes contractions that come too hard and
too close together, and a baby in distress. Prolonged exposure causes a second
problem: the uterus stops answering. In human uterine cells, responsiveness
fell by half in about four hours. The dose climbs to shout at a receptor that
has stopped listening.

What is needed is a next generation of oxytocin-like drugs. Ones that produce
reliable contractions at a predictable dose and do not lose their effect partway
through. That means keeping the receptor's contraction signal while reducing the
process that makes it go deaf.

The options available now are thin. Oxytocin is a peptide, a small protein, so
it has to be infused rather than swallowed, and every other approved option is a
near-copy of the same molecule. A conventional small-molecule drug could be
taken by mouth and kept at room temperature, and it could be tuned to trigger
contraction without wearing the receptor out.

The harder problem is that almost every small molecule aimed at this receptor so
far was built to *stop* premature labor, not to start labor at term. Of the 16
publicly known reference compounds in this repository, 13 are blockers. Only
three switch the receptor on, none of those three is an approved drug, and for
one of them the published evidence contradicts itself about what it even does.
Our lab's review of the receptor's lifecycle covers that evidence and what is
still unsettled
([Žurauskienė et al., *Front. Endocrinol.* 2026](https://doi.org/10.3389/fendo.2026.1996063)).

So our lab built a computational drug-discovery pipeline to find new oxytocin
receptor agonists. It generated 25,000 candidate molecules and narrowed them to
a shortlist of 50 on predicted drug-like properties and receptor binding. The
central challenge was never generating candidates. It was working out which
predictions could be trusted, and that gap is what this project exists to close.

## What we built

**The hard part is not making molecules. It is telling a real design from a
computer artifact before anyone spends money making it.**

This is the check that runs after the designing is done. It asks six questions,
each one a specific way a result can look confident and still be wrong.

Was the software even aimed at the right protein? Is it rewarding molecules for
being large rather than for fitting? Were the reference compounds the same ones
the protein structure was built around, in which case they prove nothing? Is the
model being asked about chemistry it has never seen? Is the effect smaller than
the noise in the measurement? Are the differences between genetic variants real,
or just model noise?

Then it re-ranks the candidates. Where the evidence will not support a ranking,
it says so instead of guessing.

![Where our check fits: between designing molecules and testing them. The company's ML pipeline narrows 25,000 molecules to 50; our check adds 16 public reference compounds for 66 total, ranks them 15 ways, and returns a shortlist with flags; the lab then validates experimentally](docs/figures/where-our-check-fits.png)

It prioritizes, it does not prove. No measured activity exists for these
molecules yet, so the lab still makes the call. What changes is which molecules
reach the lab, and how much is known about why.

## How we built it

Every number has to earn the right to count. Each prediction goes into one of
three levels, and the level decides what it is allowed to do.

| Level | What it is | Methods it covers here | What it may do |
|---|---|---|---|
| **A** | calculated directly from the molecule, or measured, with a known error | drug-likeness (QED, Bickerton 2012), ease of synthesis (SAScore, Ertl 2009), solubility (ESOL, Delaney 2004), absorption shape (Veber 2002), structural toxicity alerts (RDKit PAINS and Brenk), the applicability-domain test itself (Morgan fingerprint, Tanimoto) | **decides the ranking** |
| **B** | a model's guess that comes with error bars, about chemistry the model has actually seen | binding affinity (random forest on the public Papyrus OXTR set, test R² = 0.459, RMSE 0.73 log units) | **counts, with the error bars shown** |
| **C** | about chemistry the model has never seen, never checked, or not repeatable | pathway bias (BiasNet 2021), selectivity against the three competing receptors (random forests on public V1aR, V1bR and V2R sets), predicted toxicity endpoints (ADMET-AI hERG, AMES, DILI), docking scores (GNINA) | may **veto** a molecule, never score one |

Affinity is the one to watch. The profile declares it level B, because the model
does ship with a measured error. Every single one of the 50 candidates then fell
outside the chemistry that model was trained on, so all 50 were demoted to level
C molecule by molecule and the whole objective dropped out of the ranking. That
demotion is the headline result, and it happened without anyone deciding it
should.

The level belongs to the prediction, not to the property. The same model is
level B for a molecule it recognises and level C for one it does not, so it gets
decided molecule by molecule. The software then refuses to let a level C number
carry any weight at all.

Toxicity sits above all three. A molecule carrying a known structural alarm is
thrown out before ranking starts. That is a veto, not a penalty, and the
difference matters: a penalty can be outvoted by a good score elsewhere, and a
veto cannot.

**Claude Code** wrote the code that reads the data, applies the three levels,
runs the comparison, and the 211 tests. Claude is deliberately kept out of the
scoring itself. Every number comes from ordinary code anyone can re-run. A
language model cannot tell you how much to trust its own answer about a molecule
it has never seen, which is the exact failure this project exists to remove.

## How we validated it

We wrote down what would count as success before running anything
([VALIDATION_PLAN.md](validation/PLAN.md)), and the commit history proves the
order. That is what makes this evidence rather than a story told afterwards.

Then we attacked our own result. The obvious complaint about 33 molecules tying
for first is that we had already filtered them on the same properties we then
scored, so of course they look alike. So we wrote down four predictions, the
random seed and the exact procedure, committed all of it before drawing a single
molecule (`d273bb3`), and pulled 50 at random from each earlier stage of the
pipeline.

**Three of the four predictions turned out wrong. One held.** Being wrong in
public is the point. It is how we found the problem was not where we thought.

## How to run it

Offline, from a clean checkout. No API key, no GPU, no docking binary.

```bash
conda env create -f environment/environment.yml
conda activate oxtr-design-bench
pip install -e .
python -m pytest -m "not network"          # 211 pass, 13 skip
oxtr-bench compare --out out/compare       # the whole result
oxtr-bench manifest verify out/compare --strict
```

Every other command, the optional analyses and a map of the tree are in
**[docs/usage.md](docs/usage.md)**.

---

![Legacy composite versus evidence-tiered ranking on the same 50 candidates: the legacy order assigns 50 distinct ranks; the evidence-tiered order leaves 33 tied at rank 1, with none of the 50 inside any scoring model's applicability domain](docs/figures/ranking-comparison.svg)

![Three released shortlist candidates with the highest deterministic drug-likeness](docs/figures/molecules/shortlist.svg)

![The three known small-molecule agonists for this receptor](docs/figures/molecules/reference.svg)

![Reference controls under 15 ranking methods, 229 ranked draw](docs/figures/ranking-15ways-controls-selective229.svg)

*First: the same 50 candidates under the old ranking and the new one. Second:
the three shortlist molecules that score best on properties calculated straight
from the structure. Third: every known small-molecule compound that switches
this receptor on, all three of them. Fourth: where 16 known reference drugs land
under fifteen different ranking methods, as a robustness check rather than a
list of nominations. The other two draws and the caveats are in
[docs/ranking-comparisons.md](docs/ranking-comparisons.md).*

Compare the second panel with the third. All 50 of our designed molecules beat
all three known agonists on drug-likeness, every one of them. That sounds like a
win and it is not one, because drug-likeness says nothing about whether a
molecule switches the receptor on. The three real agonists are also variations
on a single chemotype, and nothing in our shortlist resembles them: the closest
match across all 50 is a Tanimoto similarity of 0.17. That is the opportunity
and the problem in one number. We are in chemistry nobody has tried, which is
also chemistry no model has been trained on.

---

## Results

We ran two analyses. They answer different questions and they disagree in a way
that is worth understanding, so both are here.

### Can this shortlist be ranked at all?

Not one of the 50 molecules looks like the chemistry the scoring models learned
from. Every potency score is a guess made outside the range where those models
have ever been tested, so every one of them is barred from deciding the ranking.
That leaves **33 molecules tied for first** with nothing to tell them apart, and
a new order with almost no relationship to the old one.

All 50 clear the usual bar of being ten times more selective for the target than
for the competing receptor. Carry the models' own error through the arithmetic
and that bar turns out to be a claim barely bigger than the noise behind it. Ask
for a margin twice the size of the noise and **two** survive.

We then pre-registered a control against our own headline and **got three of the
four predictions wrong**. The share of molecules tied at the top runs
**34% → 41% → 71% → 66%** along the pipeline, so a third of the molecules that
passed no filter at all already max out every property we score on. The ranking
step this project set out to criticise added none of the pile-up.

The aim check is the one to look at if you only look at one. It found the search
box **163.99 Å** from the activated receptor with nothing inside it, and it named
the protein the software had been measuring all along. Line the two structures
up and the same check passes at **4.40 Å**, against a 5 Å limit. No model
involved, just coordinates.

### If we rank only on properties we can actually compute, what changes?

A second workflow puts the 50 candidates and the 16 reference compounds into one
cohort of 66 and scores each on 41 predicted pharmacological, safety and
drug-like properties from ADMET-AI, weighting toxicity, solubility and ease of
synthesis equally. Four ranking methods are combined and the result is stress
tested across hundreds of weighting scenarios.

A toxicity screen on hERG, AMES and DILI holds **38 of the 66** before ranking
begins, leaving 28. Among those, prioritisation changes substantially: the
molecule the consensus puts first was 41st under the original ranking, and the
original leader falls to **9th**. The ordering is stable under stress, with
median rank correlation above 0.94 across every scenario family.

Then it hits its own limit, and this is the useful part. **Oxytocin, a drug that
demonstrably works, ranks 23rd of the 28.** Synthetic accessibility carries a
third of the weight, and oxytocin is a cyclic peptide that scores 5.97 there.
Drop that term and it climbs to 15th. The criteria are measuring the wrong
thing: they reward molecules that are easy to make and well behaved, and they
have no validated measure of whether the molecule switches the receptor on.

That is the same conclusion the first analysis reaches from the opposite
direction. One says the evidence cannot support a ranking. The other builds a
ranking that is stable and reproducible, then shows it puts the one compound we
know works near the bottom. Neither can tell you what to synthesise, and the
reason is the same in both: nothing here measures biological activity.

**Nothing here has been tested in a lab.** This is not evidence that either new
ranking finds better molecules. It is evidence that the old ordering rested on
numbers that could not support an ordering at all.

Every number above, with its figure and its limits, is in
**[results/README.md](results/README.md)**.

### Where to find each thing judges are scoring

| Criterion | Weight | Where |
|---|---|---|
| Women's health need | 20 | [Background](#background) |
| MVP and approach | 25 | [What we built](#what-we-built), [How we built it](#how-we-built-it), [docs/usage.md](docs/usage.md), [examples/oxtr/](examples/oxtr/README.md) |
| Validation and learning | 25 | [results/README.md](results/README.md) has all of it at once. In detail: [verdict.md](validation/verdict.md) and its [plan](validation/PLAN.md); the control against our own headline, [control_verdict.md](validation/control_verdict.md) and its [pre-registration](validation/PLAN_control.md); failure analysis in [the eleven faults](results/README.md#5-the-faults-this-is-built-around); limits in [What this does not show](results/README.md#9-what-this-does-not-show) |
| Translation potential | 10 | [Translation and next step](#translation-and-next-step), for the adopter, the integration and the next validation step |
| Translation pathway | 10 | [Translation and next step](#translation-and-next-step), for market assumptions, competition and regulatory position |
| 3-minute pitch | 10 | the submitted deck |

---

## Translation and next step

**Who adopts this.** Computational chemistry groups in academia and biotech who
run generative design and then have to decide what to make. The unit of value is
a synthesis decision avoided. Pushing one small-molecule series to synthesis and
assay on a modelling artifact costs far more than the check that would have
caught it. The second adopter is whoever has to review that decision: a funder,
an internal go/no-go committee, a journal. None of them can currently ask a
design pipeline what it cannot tell them.

**How it fits in.** It takes a CSV of candidates and their predicted properties,
which is what every design stack already produces, plus a short profile
describing the target. You do not have to adopt our generator, our docking
backend or our models. It sits downstream of whatever you already use, and
`oxtr-bench compare` runs before a shortlist leaves the computational group.

**Market and competition.** The nearest products are compound triage and ADMET
filtering platforms, which rank, and reproducibility tooling, which records.
Neither refuses. Our claim is that the missing piece is refusal with a stated
reason. That claim has not been market-tested and we have interviewed no
adopters, which is the honest state of it.

**Regulatory position.** Nothing applies to this repository. It is research
software, not a device and not a clinical decision tool, and it touches no
patient data. Regulation starts to matter only for a molecule that eventually
comes out of a pipeline like this, on the ordinary IND path, and nothing here is
close to that.

**The next step is the one that matters most.** Nothing in this repository has
been assayed, so it cannot yet show the new ranking finds better molecules. The
test is retrospective, on a target where held-out measured activity already
exists: run both procedures and check whether the molecules the evidence levels
refuse to rank are the ones that fail. It needs no new chemistry, and it is the
first thing to do after this event.

---

## Everything else

| Where | What |
|---|---|
| [results/README.md](results/README.md) | every result, its figure, the eleven faults, and the full limits |
| [docs/usage.md](docs/usage.md) | install, every command, the optional analyses, the publication guard |
| [data/README.md](data/README.md) | every committed table and what its columns mean |
| [docs/ranking-comparisons.md](docs/ranking-comparisons.md) | three procedures on the same 50, and four populations under fourteen |
| [docs/alignment-check.md](docs/alignment-check.md) | the aim check, in full |
| [verdict.md](validation/verdict.md) · [control_verdict.md](validation/control_verdict.md) | the two recorded results |
| [NOTICE_TODO.md](NOTICE_TODO.md) | open items: copyright holder, CoMotion approval, third-party licence terms |
| [notes.md](docs/notes.md) | working notes and the literature, which are scratch rather than results |

> **Release status.** Released with the PI's sign-off and the agreement of the
> manuscript co-authors, under [PolyForm Noncommercial 1.0.0](LICENSE). Free for
> research and teaching, commercial rights reserved, because the method here is
> an intermediate stage of ongoing research. The licence is **provisional**: UW
> CoMotion has not approved it and may replace it, and PolyForm Noncommercial is
> not an OSI-approved open-source licence. The
> [shortlist release record](data/shortlist/RELEASED.txt) documents what was
> settled and what was not.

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
