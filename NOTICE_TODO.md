# NOTICE — licence and copyright pending

**This repository carries no open-source licence.** Copyright ownership and
distribution terms are pending. [The shortlist release record](data/shortlist/RELEASED.txt)
documents the scope of the recorded decision and the outstanding approvals.

## 1. Licence and copyright holder — unresolved

The holder is most likely the University of Washington, and the terms need to be
agreed with:

- **Princess Imoukhuede** (PI, Imoukhuede Lab, UW Bioengineering)
- **UW CoMotion** (UW's commercialization office), on whether this is released
  under an open licence and which one

Until both have signed off there is no `LICENSE` file, because adding one would
assert terms nobody has approved.

## 2. Third-party licence terms — one verified, two not

| Dependency | Licence | Status | Needed for |
|---|---|---|---|
| DrugEx | MIT | **verified** | optional small-molecule generation |
| GNINA | **NOT VERIFIED** | check before depending on it | small-molecule docking backend |
| BiasNet | **NOT VERIFIED** | check before depending on it | pathway-bias flag |

GNINA is installed as a static binary by `slurm/setup_gnina.sbatch` and is not a
dependency of this package. BiasNet is not used in this repo at all — the
pathway-bias objective is declared in the TPPs as an unvalidated **flag** with no
implementation attached. Neither licence has been read, so neither may be
depended on in anything distributed.

No model weights of any kind are in this repository.

## 3. Data provenance

The offline comparison uses the committed [score tables](data/shortlist/README.md).
Its manifest links those files to the new comparison. The original ranking and
docking run requires its own provenance. Other workflows use these public sources:

- **ChEMBL** bioactivity data (`oxtr_design_bench/datasets/public.py`)
- **PubChem** structures for the control ligands (`oxtr_design_bench/data/controls_oxtr.json`
  records the CID and InChIKey of each; the structures themselves are small and
  public)
- **RCSB PDB** receptor structures, fetched at runtime
  (`oxtr_design_bench/docking/fetch_receptor.py`)

No ChEMBL dump, no coordinate file and no AlphaFold Server output is committed
here. Each source has its own terms of use; confirm them before redistributing
anything derived from them.

## 4. Attribution still to settle

If the control ligand set, or any input underlying it, draws on unpublished data
or guidance from collaborators, they need to be asked before this is shared:

- **Frolova** and **England** (Washington University in St. Louis)

The current control set is built entirely from PubChem structures and published
citations, so as it stands no unpublished input is involved. Re-check this if the
set is extended.

## 5. Organizer terms

This repo was built for the Nucleate PNW × CDL-Seattle Women's Health Research
Acceleration Challenge (December 4–6, 2026). **The organizers' IP terms have not
been received.** Until they are:

- the repository stays **private**;
- it is not shared with organizers, mentors or other teams;
- nothing is published to PyPI, a container registry, or a public release.

## 6. Scope of the committed data

The repository contains the 50-candidate release and its inherited scores.
The full generated pool, model weights, and receptor coordinates are outside
that release.

The pipeline's redaction default records anything it *generates* as a salted hash
plus aggregate properties. `tools/leak_check.py` enforces the rest, against both
the working tree and the full git history.
