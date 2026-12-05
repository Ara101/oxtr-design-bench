# Worked example: OXTR, end to end

Every command here uses public data only and writes nothing outside `out/`.
Run them from the repository root.

## 0. What exists

```bash
oxtr-bench tpp list                 # which profiles, and which can be validated
oxtr-bench controls list -v         # the public control ligands and their conflicts
oxtr-bench backends                 # which docking backends are installed
```

`tpp list` prints a `benchmarkable` column. Exactly one profile says yes. That is
not a gap in the implementation — it is what the public data supports.

## 1. Build the public dataset

```bash
oxtr-bench dataset build --target OXTR --out out/data
```

Fetches ChEMBL at runtime, aggregates to one record per compound, and reports:

- the **assay type mix** — a single pChEMBL value can be the mean of a Ki and an
  EC50, and the per-assay-type means are kept so that mixture can be undone;
- the **direction label coverage** — the fraction of compounds with a curated
  agonist/antagonist mechanism. This number decides whether an agonist profile
  can be benchmarked at all, and on this target it is small.

Also build the counter-targets, since a selectivity margin needs them:

```bash
for t in V1aR V1bR V2R; do oxtr-bench dataset build --target $t --out out/data; done
```

## 2. Run the benchmark

```bash
oxtr-bench bench rediscovery \
    --tpp tpps/tocolytic.yaml \
    --modality small_molecule \
    --split scaffold \
    --dataset out/data/OXTR.json \
    --out out/bench
```

Read `out/bench/bench_report.md`. It opens with a **Limits** section, then the
per-fold table. Three things to look for:

1. **Per-fold rows, no averaged headline.** Fold sizes differ by an order of
   magnitude; one number across them would imply a precision this data lacks.
2. **The circular fold, reported separately.** The inactive receptor structure
   (6TPK) was solved with retosiban, so its diketopiperazine series is excluded
   from the headline — a good score there may be the pocket recognising the
   molecule it was built around.
3. **The similarity baseline column.** Beating random proves nothing. Not
   beating nearest-neighbour-to-training means the model adds nothing to "looks
   like what I already know."

The shipped CLI scorer *is* the nearest-neighbour baseline, so the "beats it"
column is a self-comparison and the manifest says so. Inject a real model
through the library API to measure one.

### What the same command does for a design-only profile

```bash
oxtr-bench bench rediscovery --tpp tpps/labor_induction.yaml --out out/bench-li
```

It runs, writes a report, and produces **no recovery number** — with the reason
and what would change it. The agonist case is the clinically motivating one; it
is kept as a first-class profile precisely so this limitation is visible rather
than quietly worked around.

## 3. Audit the structural setup

Fetch the two receptor structures, derive a box from the inactive co-crystal
ligand, and check the box lands on the pocket in *both* states:

```bash
python -m oxtr_design_bench.docking.fetch_receptor --pdb-id 6TPK -o out/rec/6tpk.pdb
python -m oxtr_design_bench.docking.fetch_receptor --pdb-id 7QVM -o out/rec/7qvm.pdb
python -m oxtr_design_bench.docking.predict_binding_box out/rec/6tpk.pdb -o out/rec/box.json

oxtr-bench audit \
    --tpp tpps/tocolytic.yaml --modality small_molecule \
    --active-pdb out/rec/7qvm.pdb   --active-chain R \
    --inactive-pdb out/rec/6tpk.pdb --inactive-chain A \
    --box out/rec/box.json \
    --train out/data/train.csv --query out/data/query.csv \
    --out out/audit
```

Chain IDs are structure-specific; check them before trusting the result
(`grep ^ATOM out/rec/7qvm.pdb | cut -c22 | sort -u`). If the active-state check
FAILS with a large distance, read which chain the report names as nearest to the
box — in a cryo-EM complex that is usually the G protein, and it means the
"active-state" scores were against a G-protein surface.

`--train`/`--query` are CSVs with a `smiles` column. Checks needing docking
output report **NOT RUN** and name what they would need; the exit status is
non-zero if anything FAILED.

## 4. Peptide mode

```bash
oxtr-bench tpp validate tpps/pph_heat_stable.yaml
```

```python
from oxtr_design_bench.modality import get
from oxtr_design_bench.modality.peptide import OXYTOCIN_SEQ
from oxtr_design_bench.tpp import load_tpp

pep = get("peptide")
tpp = load_tpp("tpps/pph_heat_stable.yaml")
seed = pep.represent({"sequence": OXYTOCIN_SEQ, "name": "oxytocin"})

# Position-wise analogs, including the disulfide -> carba swap that is the
# reason heat-stable carbetocin exists.
analogs = pep.propose(seed, 50, positions=[1, 2, 3, 7],
                      substitutions=["A", "V", "L", "Tyr(OMe)", "Orn"],
                      bridges=["disulfide", "carba"])

gates = tpp.gates_for("peptide")
for a in analogs[:5]:
    print(a.identifier, pep.gates(a, gates).reason(),
          "stability", a.properties["ambient_stability_proxy"],
          "cost", a.properties["spps_cost_units"])

# dock() reports "not run" rather than a score GNINA cannot support at ~1,000 Da.
print(pep.dock(seed, tpp.docking["peptide"]).display())
```

Enumeration is deterministic: the same arguments give the same analogs in the
same order, which is what lets the manifest assert reproducibility.

## 5. Docking, on a cluster

```bash
sbatch --account=<acct> --partition=<part> slurm/setup_gnina.sbatch
export GNINA_BIN=$PWD/bin/gnina
oxtr-bench backends                  # confirm it is seen

SCRATCH_DIR=$PWD/out/dock BOX_FILE=out/rec/box.json \
  sbatch --account=<acct> --partition=<part> --array=0-3 \
         slurm/run_docking_array.sbatch
```

Set `GNINA_SHA256` to a trusted digest for the requested GNINA release and asset
before using the setup script. The offline comparison needs no GNINA binary.
See [the licensing notice](../../NOTICE_TODO.md).

## 6. Verify provenance

```bash
oxtr-bench manifest verify out/bench
oxtr-bench manifest verify out --recursive
```

Recomputes every dataset, model and output hash, checks the run id still follows
from its inputs, and confirms each artifact names that run. It **fails** rather
than warns: a result whose provenance cannot be confirmed is a number of unknown
origin. It also fails if the working tree was dirty at run time, because the
recorded commit then does not describe the code that produced the numbers.

## A note on what is not here

No command in this file generates a candidate molecule. Small-molecule
`propose()` raises `NotImplementedError` and points at an external generator;
nothing in this repo trains a model or ships weights. Real design runs happen
privately, in the lab's own repository, using this framework.
