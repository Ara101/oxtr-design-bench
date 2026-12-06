# Validation

Four files, in two pairs. Each pair is a plan committed before its result, and
that order is the evidence. Nothing here was written after seeing the numbers.

## The record

| Written first | Committed | Result | Committed | Gap |
|---|---|---|---|---|
| [PLAN.md](PLAN.md) | `ca99627`, 2026-12-05 10:28 | [verdict.md](verdict.md) | `2f0ffb3`, 10:42 | 14 min |
| [PLAN_control.md](PLAN_control.md) | `d273bb3`, 2026-12-05 15:19 | [control_verdict.md](control_verdict.md) | `f8af81c`, 15:29 | 10 min |

Check it yourself:

```bash
git log --diff-filter=A --follow --format='%h %ad %s' --date=iso -- validation/PLAN.md
git log --diff-filter=A --follow --format='%h %ad %s' --date=iso -- validation/verdict.md
```

The four files were moved from the repository root into this directory on
2026-12-06 to cut the root down. `--follow` walks through the rename, and the
original commits above still hold the files at their old paths, so the order is
checkable either way.

## Why this matters

Every metric in both plans could have been chosen *after* seeing the results in
a way that flatters us. Pick the k where overlap looks worst. Report the
correlation only if it is low. Define "survivor" to suit. Fixing them in advance
is the whole difference between evidence and advocacy, and where a prediction
turned out wrong we report the wrongness instead of changing the metric.

## What each file is

**[PLAN.md](PLAN.md)** fixes the six metrics and eight predictions for comparing
the old fixed-weight ranking against the evidence-tiered one, on the same 50
candidates.

**[verdict.md](verdict.md)** is that comparison. Zero of 50 inside any scoring
model's domain, 33 tied at the top, rank correlation −0.035 with the old order.

**[PLAN_control.md](PLAN_control.md)** fixes the seed, the draw procedure and
four numbered predictions for a control against our own headline, committed
before a single molecule was drawn.

**[control_verdict.md](control_verdict.md)** is that control. **Three of the
four predictions did not hold as stated. One held in full.** The tie turned out
to be about half method and half input set, and the stage we suspected
contributed none of it.

Both results, with their figures and their limits, are collected in
[results/README.md](../results/README.md).
