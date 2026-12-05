# Released shortlist comparison

The offline workflow audits the evidence behind a 50-candidate shortlist for
OXTR research. It reconstructs the legacy fixed-weight composite from the
released score tables and compares it with an evidence-tiered ranking on the
same inputs. This is a retrospective workflow evaluation. The release includes
no measured OXTR activity for these candidates.

Run `oxtr-bench compare --out out/compare` from a clean checkout, then
`oxtr-bench manifest verify out/compare --strict`. The generated verdict,
machine-readable comparison, and manifest are written together. Verification
checks the input and output hashes of the new comparison. The original
counter-screening, ranking, and docking run remains unverified.

## Results

| Metric | Result |
|---|---|
| Candidates inside the affinity applicability domain | 0 of 50, against the supplied 381-entry reference |
| Highest drug-likeness desirability | 33 candidates tied at 1.0 |
| Agreement with the reconstructed legacy composite | Tie-aware Spearman rho = -0.035 over 50 |
| Possible top-5 overlap with the reconstructed composite | 0 to 2 of 5 |
| Possible top-10 overlap with the reconstructed composite | 0 to 5 of 10 |
| Possible top-25 overlap with the reconstructed composite | 10 to 18 of 25 |
| Top-10 overlap against the stored legacy rank, in identifier order for the redesign's ties | 4 of 10 |
| Replicate docking coverage | 20 of 50 |
| Recorded scores meeting the two selectivity-margin cutoffs | 50 at 1.00 log units, 2 at 2.06 log units |

The main failure case is the affinity model's coverage. All 50 predictions
are demoted to Tier C and carry zero ranking weight. The remaining calculations
rank drug-likeness. The 33 tied candidates share first place, and the report
omits top-k probabilities because no ranked objective supplied an uncertainty
interval. A synthesis decision would need additional evidence.

The selectivity counts are arithmetic on inherited scores. The 2.06 cutoff
uses an assumed error scale. The error of the minimum across the three
counter-targets has not been calibrated. Individual selectivity claims
remain unsupported.

## The input set is selected, and that explains half the tie

The 50 candidates are not a sample. They are the end of a three-stage cascade:
25,000 generated, filtered to 7,498 on drug-likeness, cut to 229 on affinity and
RL score, then ranked to the top 50. They were selected on the drug-likeness
signal that the redesigned ranking then scores them with, so the 33-way tie
needs a control before it can be read as a property of the method.
[control_verdict.md](control_verdict.md) runs it — pre-registered, uniform random
draws from all three populations plus a full-population census.

The share of molecules tied at desirability 1.0 runs **34% of the unselected
25,000 → 41% of the 7,498 → 71% of the 229 → 66% of the released 50**. Two
things follow. Selection roughly doubles the tie, so the caveat is real. But a
third of the *unselected* library already maxes out every ranking objective, so
the tie is about half a property of the desirability curves themselves, and the
ranking step that this comparison is about contributed none of it — the 229 were
already 71% tied before the composite ran. Any replacement scoring scheme should
be measured against that 34% baseline, not against this shortlist.

The shortlist's own ranking run has since been traced to a specific run in the
source campaign store, matched by exact reproduction of all 50 recorded composite
scores. The step before it — the rule that chose those 229 molecules — is not
reproducible from the surviving artifacts, and the file that recorded it was
overwritten after the run. That is the remaining provenance gap.

## Evaluation deviations

[The original plan](VALIDATION_PLAN.md) specified top-50 replacement counts
for a 50-candidate input. That cutoff always includes every ranked candidate
when all 50 are rankable. The top-10 ablation is exploratory and uses
identifier order for ties. Dropping synthetic accessibility replaces three
entries under that display convention. Dropping Tier C flags leaves the
shared ranks unchanged.

The source plan already included the numerical docking results used in P5 and
P6. These checks are retrospective. The `rank16` active-minus-inactive mean
passes the two-standard-error heuristic with three pairs. Its conventional
paired 95% interval is approximately -0.668 to +0.021 kcal/mol. This is a
docking-score observation. The genotype comparison operates on the released
score table and its wild-type flags. Verification of the underlying model
constructs requires the source receptor files.

## Failure case for the demo

Start with the released tables and reproduce the comparison. The expected
scientific result is zero affinity predictions eligible for ranking. The
expected integrity result is a passing manifest check on a clean checkout.
In a disposable copy, change the generated verdict or a recorded input and
verify again. A failing hash check identifies the changed artifact. These two
checks show how the workflow handles weak evidence and changed files.
