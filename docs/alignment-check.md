# Was the software even looking at the drug target?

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

---

[Back to the README](../README.md)
