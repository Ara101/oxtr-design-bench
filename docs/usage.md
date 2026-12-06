# Using this repository

Everything needed to install, run and extend the pipeline. The
[README](../README.md) is the short version; this is the long one.

## Install

```bash
conda env create -f ../environment/environment.yml
conda activate oxtr-design-bench
pip install -e .
```

The commands are in [the five-minute path](../README.md#how-to-run-it)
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

## The offline demonstration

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

Open `out/compare/verdict.md` for the regenerated report. It is the tool's raw output and is laid out differently from the committed [verdict.md](../validation/verdict.md), which is the same run written up for a reader; every figure agrees (rho = -0.035, 33 tied, 0 of 50 in domain, 50 at the nominal cutoff and 2 at 2 sigma). Verify from the repo
root so manifest paths resolve. The run ID includes the code revision and
libraries. A clean commit and matching inputs support reproducing a specific run.

**Input.** [Released score tables](../data/shortlist/) for 50 candidates, including
120 inherited docking scores covering 20 candidates.

**Baseline and test.** Reconstruct the legacy composite on the same inputs and
compare it against the evidence-tiered procedure. The demo passes when unsupported
affinity scores receive zero ranking weight, ties receive shared ranks, and the
verifier catches a changed input or report. This is a retrospective workflow
test. The [verdict](../validation/verdict.md) documents deviations from the original plan.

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
[Was the software even looking at the drug target?](alignment-check.md).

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
[examples/oxtr/README.md](../examples/oxtr/README.md).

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
from a profile in [`tpps/`](../tpps/). Nothing about OXTR is hard-coded in the code.

## Running the redesigned ranking

```bash
oxtr-bench audit   --tpp tpps/tocolytic.yaml --scores data/shortlist \
                   --train data/shortlist/train_oxtr.csv \
                   --query data/shortlist/candidates.csv --out out/audit
oxtr-bench triage  --tpp tpps/tocolytic.yaml --scores data/shortlist --out out/triage
oxtr-bench compare --tpp tpps/tocolytic.yaml --scores data/shortlist --out out/compare
oxtr-bench manifest verify out/compare --strict
```

`--strict` refuses to certify a run made from a dirty working tree.

## Drawing the figures

```bash
python tools/molecule_figures.py      # structures, one SVG per dataset
python tools/make_combos_figure.py    # the 14-procedure comparison grids
python tools/make_three_way_figure.py # legacy vs evidence-tiered vs SAscore
```

## Optional ADMET-AI joint analysis

The experimental workflow in [analyses/admet_ai/README.txt](../analyses/admet_ai/README.txt)
adds local ADMET-AI predictions for the released 50 molecules and all 16 public
reference controls. It provides a [66-row feature matrix](../data/admet_ai/feature_matrix.json),
[four-method consensus and sensitivity results](../results/admet_ai/joint66/analysis.json),
and an [offline HTML report](../results/admet_ai/joint66/review.html).

It uses a separate optional environment and leaves the default benchmark ranking
and dependencies unchanged. ADMET/ESOL applicability is unestablished, so these
predictions retain Tier C status. The provisional screen yields 28 jointly ranked
rows and 38 holds; neither status establishes experimental safety or OXTR activity.
The full-library selection baseline has not been remeasured. Download or clone the
report directory to view the HTML locally; GitHub displays its source.

## The geometry check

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

**[Full walkthrough, with the commands and both tables →](alignment-check.md)**

## Publication guard

Before any push, `tools/leak_check.py` scans both the working tree and
`git log -p --all` for deny-listed structures and private identifiers. The
deny-list lives outside the repository; the path allow-list that sanctions
deliberate disclosures is
[data/shortlist/RELEASED.txt](../data/shortlist/RELEASED.txt).

```bash
python tools/leak_check.py --denylist /path/to/private/denylist.txt
```

## Where everything is

| Path | What it holds |
|---|---|
| [`oxtr_design_bench/`](../oxtr_design_bench/) | the package: audit checks, ranking, provenance |
| [`tpps/`](../tpps/) | target product profiles — objectives, gates, controls, backend |
| [`data/`](../data/README.md) | every committed table, documented |
| [`results/`](../results/README.md) | every result, with its figure |
| [`tools/`](../tools/) | figure scripts, the ADMET runner, the leak check |
| [`examples/oxtr/`](../examples/oxtr/README.md) | a full worked example, peptide mode and cluster scripts |
| [`tests/`](../tests/) | 211 tests |
| [`docs/ranking-comparisons.md`](ranking-comparisons.md) | the two long ranking comparisons |
| [`alternatives/`](../alternatives/category_rules/README.md) | an alternative coding of the ranking, not the pipeline |
