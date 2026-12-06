# oxtr-design-bench

**Which AI-designed drug candidates are worth making?** This is the audit that
answers it — and on our own shortlist, the answer was none of them yet.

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
| Project writeup | `<LINK PENDING>` |
| Recorded demonstration | `<LINK PENDING>` |
| Pitch deck | `<LINK PENDING>` |

---

## Background

Oxytocin — sold as Pitocin — is the drug used to start and strengthen labor, in a
country with **3,628,934 births a year** (CDC/NCHS, 2024). The dose each patient
needs varies severalfold and cannot be predicted in advance, so clinicians
titrate upward from a low starting point, and climbing too far is where the harm
sits: uterine hyperstimulation, abnormal fetal heart-rate patterns, postpartum
hemorrhage and unplanned cesarean delivery. Part of why the dose climbs is the
receptor itself — prolonged exposure desensitizes it, and in cultured human
myometrial cells 10 nM oxytocin half-inactivated responsiveness in 4.2 hours.

The options are thin. Oxytocin is a peptide, so it is infused rather than taken,
and the alternatives are analogs of the same backbone — every clinical OXTR
peptide is an oxytocin analog, which is also why there is essentially no
structurally independent peptide control to validate against. A small molecule
could in principle be oral, stable at room temperature, and tuned to drive the
contractile Gq signal while engaging less β-arrestin, which is the mechanistic
hypothesis behind this work. But nearly every small-molecule OXTR ligand
developed so far is an *antagonist*, built to stop preterm labor rather than
start labor at term: of the 16 public reference ligands in this repository, 13
are antagonists and only 3 are non-peptide agonists, none of them an approved
drug, and for one of those three the published direction and selectivity
evidence disagrees with itself. Our lab's review of the receptor's lifecycle sets
out that evidence and what remains unresolved
([Žurauskienė et al., *Front. Endocrinol.* 2026](https://doi.org/10.3389/fendo.2026.1996063)).

So our lab ran a generative campaign at that gap: 25,000 molecules generated,
7,498 clearing a drug-likeness filter, 229 clearing an affinity and RL-score cut,
and the top 50 released as a shortlist. Then came the problem this repository
exists for.

## What we built

**The bottleneck is not generating molecules. It is telling a good design from a
modelling artifact before anyone spends money on synthesis.**

An audit and ranking layer that sits downstream of any generative pipeline and
reports which of its scores can support a shortlist decision. Six checks, each
aimed at a specific way a modelling result can be confidently wrong — a search
box that lands off the binding pocket, scores driven by molecular size rather
than fit, controls validated against the structure they were solved around,
predictions made outside any model's training support, effects smaller than their
own measurement scatter, and genotype differences that are prediction noise —
plus a ranking procedure that **abstains** rather than guessing.

## How we built it

Evidence is **tiered**, and a prediction must earn the right to rank:

| Tier | Admits | Authority |
|---|---|---|
| **A** | deterministic, or empirical with a published error | **ranks** |
| **B** | a model prediction *with* quantified uncertainty *and* the query inside the model's domain | **ranks, with an interval** |
| **C** | out-of-domain, unvalidated, or non-reproducible | gate or flag only — never a weight |

Tier is a property of the *prediction*, not of the property, so the same affinity
model is Tier B for an in-domain molecule and Tier C for one outside it. The
profile loader **refuses** to give a Tier C objective a weight. Structural
toxicity alerts sit above the tiers entirely, as hard gates: a molecule carrying
one is rejected before any ranking happens, which is stronger than any weight,
because a weight can be outvoted and a gate cannot.

**Claude Code** wrote the ingestion layer, the tiering logic, the comparison
harness and the 211 tests. Claude is **deliberately not in the scoring path** —
every number is computed by deterministic code and reproducible from committed
data, because a language model's prediction carries no measurable applicability
domain, which is the exact Tier C defect this redesign removes.

## How we validated it

Success metrics were committed to [VALIDATION_PLAN.md](VALIDATION_PLAN.md)
**before** either ranking procedure ran; the git history shows the order.

Then we tested our own headline. The obvious objection to a 33-way tie is that
the input was pre-filtered on the properties being scored, so a second control
was pre-registered — seed, draw procedure and four numbered predictions committed
at `d273bb3` **before any molecule was drawn** — and 50 molecules were drawn at
random from each stage of the cascade.
**Three of the four predictions did not hold as stated. One held in full.**

## How to run it

Offline, from a clean checkout, with no API key, GPU or docking binary:

```bash
conda env create -f environment/environment.yml
conda activate oxtr-design-bench
pip install -e .
python -m pytest -m "not network"          # 211 pass, 13 skip
oxtr-bench compare --out out/compare       # the whole result
oxtr-bench manifest verify out/compare --strict
```

Full instructions, every other command, and the optional analyses:
**[docs/usage.md](docs/usage.md)**.

---

![Legacy composite versus evidence-tiered ranking on the same 50 candidates: the legacy order assigns 50 distinct ranks; the evidence-tiered order leaves 33 tied at rank 1, with none of the 50 inside any scoring model's applicability domain](docs/figures/ranking-comparison.svg)

![Three released shortlist candidates with the highest deterministic drug-likeness](docs/figures/molecules/shortlist.svg)

![Three public reference OXTR ligands](docs/figures/molecules/reference.svg)

![Reference controls under 15 ranking methods, 229 ranked draw](docs/figures/ranking-15ways-controls-selective229.svg)

*Top: the same 50 candidates under both procedures. Middle: the three shortlist
candidates with the best deterministic drug-likeness. Bottom: three real OXTR
antagonists that reached clinical trials — and every designed molecule scores
better than all three on drug-likeness, which is why drug-likeness cannot tell
you what to synthesize. Bottom: where those 16 controls land under fifteen
ranking procedures — a robustness view, not a nomination list. The other two
draws, the caveats and the rank table are in
[docs/ranking-comparisons.md](docs/ranking-comparisons.md).*

---

## Results

**Not one of the 50** molecules looks like the chemistry the scoring models
learned from, so every potency score is a guess made outside the range where
those models have ever been tested. All 50 are demoted to Tier C, which leaves
**33 tied at rank 1** with nothing to separate them; the redesigned order correlates with the original at
**ρ = −0.035**. All 50 clear the nominal 10-fold selectivity bar — propagate the
models' own error and that bar is a 0.97σ claim, and at 2σ two clear it. The
pre-registered control then found the tie is about half method and half input
set, and **not at the stage we suspected**: the share tied at the top runs
**34% → 41% → 71% → 66%** across the cascade, so a third of the *unselected*
library already maxes out every objective and the ranking step we set out to
critique contributed none of the concentration. Separately, the geometry check
found the docking box **163.99 Å** from the activated receptor with zero atoms
inside — and named the G protein it was actually measuring — then passed at
**4.40 Å** once the structures were superposed, against a 5 Å gate.

**Nothing here is assayed.** This is not evidence that the redesigned ranking
finds better molecules, only that the original ordering rested on evidence that
cannot support an ordering.

Every number above, with its figure and its limits:
**[results/README.md](results/README.md)**.

### Where to find each thing judges are scoring

| Criterion | Weight | Where |
|---|---|---|
| Women's health need | 20 | [Background](#background) |
| MVP and approach | 25 | [What we built](#what-we-built), [How we built it](#how-we-built-it), [docs/usage.md](docs/usage.md), [examples/oxtr/](examples/oxtr/README.md) |
| Validation and learning | 25 | [results/README.md](results/README.md) — all of it at once. In detail: [verdict.md](verdict.md) and its [plan](VALIDATION_PLAN.md); the control against our own headline, [control_verdict.md](control_verdict.md) and its [pre-registration](VALIDATION_PLAN_control.md); failure analysis in [the eleven faults](results/README.md#5-the-faults-this-is-built-around); limits in [What this does not show](results/README.md#9-what-this-does-not-show) |
| Translation potential | 10 | [Translation and next step](#translation-and-next-step) — adopter, integration, next validation step |
| Translation pathway | 10 | [Translation and next step](#translation-and-next-step) — market assumptions, competition, regulatory |
| 3-minute pitch | 10 | the submitted deck |

---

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

---

## Everything else

| Where | What |
|---|---|
| [results/README.md](results/README.md) | every result, its figure, the eleven faults, and the full limits |
| [docs/usage.md](docs/usage.md) | install, every command, the optional analyses, the publication guard |
| [data/README.md](data/README.md) | every committed table and what its columns mean |
| [docs/ranking-comparisons.md](docs/ranking-comparisons.md) | three procedures on the same 50; four populations under fourteen |
| [docs/alignment-check.md](docs/alignment-check.md) | the geometry check, in full |
| [verdict.md](verdict.md) · [control_verdict.md](control_verdict.md) | the two recorded results |
| [NOTICE_TODO.md](NOTICE_TODO.md) | open items: copyright holder, CoMotion approval, third-party licence terms |
| [notes.md](notes.md) | working notes and the literature — scratch, not results |

> **Release status.** Released with the PI's sign-off and the agreement of the
> manuscript co-authors, under [PolyForm Noncommercial 1.0.0](LICENSE) — free for
> research and teaching, commercial rights reserved, because the method here is
> an intermediate stage of ongoing research. That licence is **provisional**: UW
> CoMotion has not approved it and may replace it, and PolyForm Noncommercial is
> not an OSI-approved open-source licence. The
> [shortlist release record](data/shortlist/RELEASED.txt) documents the recorded
> scope.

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
