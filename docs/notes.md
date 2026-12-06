# Notes: ranking redesign

Working notes and the literature behind the evidence-tiered ranking. This file is
scratch, not a result: it records what was considered, what was sourced, and what
is still open. The results are in [verdict.md](../validation/verdict.md) and
[control_verdict.md](../validation/control_verdict.md); the pre-registered plans are
[VALIDATION_PLAN.md](../validation/PLAN.md) and
[VALIDATION_PLAN_control.md](../validation/PLAN_control.md). Where a proposal here
disagrees with those files, those files are the record.

Merged into `main` from `notes/ranking-redesign`. The comparisons with "main"
below describe that branch's state before the merge.

## What this branch changes compared with `main`

- **Base:** `origin/main` at `1f34b4e`, merged into this branch on 2026-12-05. Only `README.md` (added sections and one pointer) and `.gitignore` (one added entry) are main files this branch modifies; everything else it adds is a new file, and the pipeline's code and profiles are main's.
- **What it adds:** the same 14 rankings run on four sets of 50 molecules, and one figure per set. The three control figures (`docs/figures/ranking-combos-control-generated.svg`, `-pool.svg`, `-selective229.svg`) each name the population the 50 were drawn from. The released-50 figure (`docs/figures/ranking-combos.svg`) is kept because it is the set the three controls are compared against. `docs/figures/ranking-comparison-three-way.svg` (legacy, evidence-tiered, SAscore-only on the released 50, rows C01 to C03) is also kept, with its README section "Three ranking procedures side by side".
  - Code: `oxtr_design_bench/triage/combos.py` (the 14 rankings, SMAA, agreement statistics), `tools/admet_predictions.py` (runs ADMET-AI v2, needs `pip install admet-ai`), `tools/make_combos_figure.py`, `tools/make_three_way_figure.py`, `tools/pool_summary.py`.
  - Tests: `tests/test_combos.py`, 40 tests added to main's 183. 223 pass with the local released-50 ADMET table; without it 211 pass and 13 skip (12 for the missing ADMET table, plus main's pre-existing PubChem network skip). The control-draw tests use only committed files and never skip.
  - Data: `data/admet_ai_endpoint_error.csv` (ADMET-AI's reported error per endpoint) and `data/control/admet_ai_v2_*.csv` (predictions for the 150 control molecules: control identifiers and 47 prediction columns, no structures; they are not on `data/shortlist/RELEASED.txt`, so the owner may want them listed or removed). The released-50 table carries shortlist identifiers and is git-ignored. These tables do not repeat what main already holds: the descriptors `data/shortlist/candidates.csv` and `data/control/*_random50.csv` carry as `mw`, `clogp`, `hba`, `hbd`, `qed`, `tpsa` and `pains_pass` are dropped (the repeats matched main to its own rounding; ADMET-AI's `PAINS_alert` disagreed with main's `pains_pass` for 13 of 50 generated molecules, and main's value is the one kept), as is `Lipinski`, which is a function of four of them, and every DrugBank percentile column except the one the ranking reads (each is a transform of the raw column beside it). `tools/admet_predictions.py` applies the same rule when it regenerates the tables.
  - Alternative (not the pipeline): `alternatives/category_rules/` (one patch against main's files, a runner and a README; no copy of any of main's files). It codes the third procedure as a pipeline change; the pipeline here is main's.
  - Docs: the README sections "Three ranking procedures side by side" and "Ranked 14 ways", `docs/oral-drug-terms.md` (what the oral-derived terms do not cover and what leaving them out does), and this file.
- **Removed as redundant with main** (on the request to keep main's material authoritative): ADMET-AI descriptor and PAINS columns, and 51 percentile columns, from the committed prediction tables, with the matching rows of the endpoint-error table (see Data above); the README's restated control provenance (cascade counts, available counts, the 28% sampling fraction), which main's `data/control/README.md` documents; the baseline percentages restated from `validation/control_verdict.md`; the table of the four terms' weights and citations in `docs/oral-drug-terms.md`, which main's three profiles already carry; and, from the alternative, whole copies of seven of main's files, its edit list, its figure and the second script that drew it. Nothing removed was a result: every figure, ranking and number the branch reports is unchanged (all kept cells of the trimmed tables equal their earlier values, and the stale-figure tests pass). main's `validation/control_verdict.md` reports the share of each stage tied at desirability 1.0, starting from the unselected 25,000 generated molecules, and main's `validation/verdict.md` says any replacement scoring scheme should be measured against the unselected figure, not against this shortlist. The numbers are not repeated here.
- **Findings on the control draws** (`data/control/`, uniform random, seed 20261205, released 50 excluded first): C01 uses the legacy order the source run recorded (final rank), never a recomputed one, and is not available for the generated draw. C02 uses main's aggregator with no soft floor and reproduces the tie counts in control_verdict.md. The median predicted safety desirability rises along the cascade (0.458, 0.539, 0.592, 0.621 for generated, pool, 229, released 50), and SAscore alone ties 41, 50, 45 and 39 of 50.
- **Open question for the data owner (not resolved here):** in the 229 and pool control draws the recorded `final_rank` and recorded composite score disagree on order (Spearman -0.62 and -0.79) though they agree exactly for the released 50; 17 of the 50 in the 229 draw have a composite above the lowest composite among the released 50 yet rank below all of them. `tests/test_combos.py` pins this. The README's earlier agreement figures (0.39 to 1.00, 0.88) could not be reproduced from the committed code and were replaced by values computed in `combos.agreement` (0.33 to 1.00, 0.85).
- **Leak check:** the working tree passes `tools/leak_check.py` against a deny-list of the 199 released and control structures. The full history scan, including `--deep`, also passes. An earlier commit's `.gitignore` comment had named the first and last shortlist identifiers as a pattern (no candidate was exposed; the allow-listed shortlist files already carry them). On 2026-12-05 that commit was rewritten to carry the reworded comment, the follow-up commit that only reworded it was dropped, and this branch (only this branch) was force-pushed. No other file content changed, so commit hashes cited before then, such as `a24b9b4`, are now `2787a71`.
- **Kept as a separate ALTERNATIVE, not in the pipeline** (`alternatives/category_rules/`, see its README): the `applies_to`, `hard` and `ranking.soft_floor` profile fields with the `NA` evidence tier; the change that made SAscore the only ranking term and turned QED, solubility and TPSA shape into flags in the three profiles; `triage/control_check.py`; and the tests for those. They were removed from the pipeline in the commit titled "Remove branch material not tied to the three control figures" and restored as a single patch against main's files, which `run_alt.py` applies to a scratch copy of the repo and deletes afterwards; the code is what was tested at `2787a71`, plus a banner. An earlier version also held whole copies of seven of main's files; those were removed as redundant with main. A run of it reproduces the numbers below, and the 254-test suite passes in its scratch copy. (The three-procedures figure, its script and its README section were removed and then restored in adapted form: the third procedure is now SAscore-only ranking computed by `combos.py`, not a pipeline change.) Main's code and profiles are therefore untouched. What those pieces found: under main's four oral-derived terms the five peptide controls (oxytocin, carbetocin, atosiban, barusiban, vasopressin) scored 0 each; with SAscore as the only term and no category rule they got desirabilities of 0.24 to 0.33, a number that means nothing for a peptide; a soft floor of 0.05 never fired on the controls or the 50 under SAscore-only ranking. SAscore-only ranking of the 50 (39 tied at rank 1, 12 distinct scores, Spearman -0.267) is row C03 of the figures, and the alternative's pipeline run gives the same numbers.
- **Not implemented (still proposals):** calibrated prediction intervals (H3), the direction-label rules (I), the validation plan (J), thresholds for non-oral drugs (K). Peptides have no sourced thresholds; that is a gap, not a result.
- **Not changed:** main's code, profiles, data, `AGENTS.md`, the hard gates. The root `validation/verdict.md` and `docs/figures/ranking-comparison.svg` are main's and still describe main's four-term run, which is also what this branch's code produces.
- **Check it yourself:** `git fetch origin && git diff --stat origin/main...notes/ranking-redesign`, then `python3 -m pytest -m "not network"` and `python3 tools/pool_summary.py`.

## Caveat: disagreement is not improvement

Re-ranking the same 50-molecule pool and comparing it with the previous shortlist shows that **the ranking changed**. It does not show that **the new ranking is better**.

- There is no measured OXTR activity for any of the 50 candidates, so nothing in the comparison can be checked against an assay result.
- Low agreement with the old shortlist means the old order depended on evidence that does not support an order. It does not mean the new order finds better compounds.
- The claim the data supports is narrower: the new procedure is **less dependent on unsupported numbers** than the fixed-weight composite. Avoid wording such as "better", "more accurate" or "improved candidates" in the writeup, deck or demo.

## Literature list (weights and model improvement only)

Scope: papers that bear on what the ranking should weigh, and on making it domain-aware and calibrated. Clinical-need and benchmark-design papers are kept out of this file on purpose.

"Read" says how much I actually checked. "Targeted read" means I fetched the open-access full text and extracted specific facts; I did not read every page. "Snippet" means search-result text only. Nothing here has been checked against a paywalled full text.

### A. What to rank on, and how zeros should behave

1. **Bickerton et al., Nat Chem 4:90-98 (2012), QED.** Targeted read (PMC3524573).
   - Eight property desirabilities combined by geometric mean; reference set is 771 oral small-molecule drugs.
   - Three weightings tested: unweighted, max-entropy, and mean of the top 1,000 weight sets. At the Ro5's sensitivity, the mean-weight version had about 48% more specificity.
   - AstraZeneca chemists rated "attractive" compounds at a mean QED of 0.67 vs 0.49 for "unattractive".
   - Limits (authors'): tied to oral drug space, other routes need new reference sets; the benchmark overlaps its training drugs (554 of 771 identical).
   - Repo term: `qed` (weight 0.30). It measures "looks like an oral drug", not OXTR activity.

2. **Wager et al., ACS Chem Neurosci 1:435-449 (2010), CNS MPO.** Targeted read (PMC3368654).
   - Six properties, equal weight, scores **summed** to 0-6, chosen so one poor property does not zero the whole score the way multiplication would.
   - 74% of 119 marketed CNS drugs scored 4 or more vs 60% of 108 Pfizer candidates (p = 0.0275).
   - Authors say it is a holistic tool, not a hard filter; hard cutoffs would exclude many useful compounds (about 30% of fully aligned ones if ClogP were capped at 3).
   - Use for us: precedent that a target-class-specific desirability score is defensible, and that a zero should not be a kill switch. Its thresholds are brain-specific, so the repo rightly does not borrow them.

3. **Ertl & Schuffenhauer, J Cheminform 1:8 (2009), SAscore.** Snippet (PMC3225829).
   - Score 1 (easy) to 10 (hard); fragment contributions from about one million PubChem molecules plus a complexity penalty.
   - Checked against chemists' estimates for 40 molecules, r2 = 0.89. That is agreement with opinion, not with whether synthesis succeeded.
   - Repo term: `synthetic_accessibility` (weight 0.25).

4. **Beyond-rule-of-5 evidence (why a zero on oral thresholds is not proof of failure).** Abstract or summary only; full texts paywalled.
   - DeGoey et al., J Med Chem 61:2636-2651 (2018).
   - Egbert et al., J Med Chem 62:10005-10025 (2019): targets with complex binding surfaces can need bRo5 drugs.
   - Shultz, J Med Chem 62:1701-1714 (2019). **Read only the news summary** (Mullard, Nat Rev Drug Discov 17:777, Nov 2018; PDF supplied by you), not the paper. It reports 409 small molecules approved by the FDA since 1997; the mean molecular mass exceeded 500 Da in both 2016 and 2017; a cut-off rebuilt from orally available drugs approved in the past decade would be above 600 Da; the hydrogen-bond-acceptor limit has also risen. Shultz is quoted as warning against assuming new modalities (degraders, constrained peptides) cannot be oral drugs because they break the rule of 5. The paper is still worth fetching for the actual cut-offs.
   - Repo check (my own run, see chat): oxytocin, carbetocin, atosiban, barusiban and vasopressin all score 0 on the four-term desirability used by the evidence-tiered ranking.

5. **Not read, cited by the repo's profile:** Delaney, J Chem Inf Comput Sci 44:1000-1005 (2004), ESOL (`aqueous_solubility`, weight 0.20); Veber et al., J Med Chem 45:2615-2623 (2002), TPSA and rat oral bioavailability (`oral_absorption_shape`, weight 0.25). Both paywalled.

6. **Sun et al., Acta Pharm Sin B 12:3049-3062 (2022).** Targeted read (PMC9293739).
   - Attributes clinical failure to lack of efficacy (about 40-50%), unmanageable toxicity (about 30%), poor drug-like properties (about 10-15%) and commercial or strategic reasons (about 10%). Figures are from Dowden & Munro 2019 and Harrison 2016 (trials 2010-2017).
   - Use for us: a drug-likeness-only ranking addresses the smallest slice of failures. Efficacy and toxicity need target-specific evidence.

### B. Pareto versus weights

7. **Fromer & Coley, Patterns 4:100678 (2023).** Snippet. Pareto optimization needs no relative-importance weights, and its solution set contains the best answer for every possible weighting.
8. **Yong & Tripp, arXiv:2507.13704 (2025).** Snippet. **Preprint.** Pareto-aware Bayesian optimization (EHVI) beat a fixed-weight scalarized baseline on three molecular tasks. Computational benchmarks only.
9. **Segall, Curr Pharm Des 18:1292-1310 (2012).** Targeted read of the author's preprint. Multiplicative desirability lets a critical property reject a compound; additive does not. Pareto becomes unwieldy at five or more parameters. Author works for the vendor of the software used in the case study; validation is retrospective.

### C. Domain-aware, calibrated ranking (current focus)

10. **Hosni, Gillet & Marchese Robinson, ACS Omega (2026).** Targeted read of the accepted manuscript.
    - Applicability domain by 3-nearest-neighbour Tanimoto distance, z-scored, with a one-tailed p of 5% or less marking "outside".
    - Uncertainty estimates from conformal regression and Venn-ABERS were on average less reliable outside the domain than inside it.
    - On one regression set, inside-domain coverage came close to the 68% minimum expected, and outside-domain coverage was lower in 75% of cases. Effect sizes varied and were often not statistically significant.
    - Use for us: direct support for "out of domain means abstain" rather than "wider interval".

11. **Jin & Candès, JMLR 24(244):1-41 (2023), conformal selection.** Targeted read (arXiv:2210.01408).
    - Builds a shortlist with the share of false selections controlled. On an HIV set of 41,127 compounds the realised false discovery rate was 0.096 at a nominal 0.1.
    - Needs calibration and test molecules to be exchangeable. The authors say the guarantee does not carry over when test molecules differ from calibration ones, and they offer no fix.
    - Use for us: this is the closest published method to "calibrated shortlist". It also warns that our 50 candidates, which sit far from the training data, fall outside its guarantee. Gate by domain first.

12. **Svensson et al., conformal regression for QSAR.** Targeted read of the preprint (UCL repository); journal version not checked.
    - Random forests on 29 ChEMBL-derived datasets; six nonconformity measures, all gave valid error rates.
    - Ensemble standard deviation was most efficient; average interval about 1.6 pIC50 units at 80% confidence, which is wide.
    - Does not test molecules dissimilar to the training set.

13. **Cortés-Ciriano & Bender, arXiv:1908.03569.** Snippet. Review of conformal prediction in drug discovery.
14. **Sahigara et al., Molecules 17:4791-4810 (2012).** Snippet. Compares applicability-domain methods; ties to OECD principle 3 (defined domain of applicability).
15. **RSC Digital Discovery (2024), doi d4dd00056k, cyclic-peptide permeability.** Snippet. Models that did well inside their domain failed in other regions; calibrating with a subset from the new domain improved the reliability/informativeness balance. Relevant to the peptide modality.
15b. **Two more conformal-prediction studies on data shift (snippets only, PMC9068909 and PMC7328444).** PMC9068909 evaluates conformal models on newer time-split and external data using twelve ChEMBL toxicity-related datasets (temporal drift). PMC7328444 compares regression conformal predictors on a scaffold split and a semi-prospective test using ChEMBL25. Both bear on whether a calibrated interval survives a change of chemistry; results not read.
15c. **Svensson et al. preprint (UCL repository).** The preprint's abstract gives an average prediction range of 1.65 pIC50 units at 80% confidence on 29 datasets. I could not locate the journal version in this session, so entry 12 still rests on the preprint.

### C2. How to measure whether a ranking works (feeds section J)

18. **Truchon & Bayly, J Chem Inf Model 47:488-508 (2007), BEDROC.** **Full text read** (PDF supplied by you). Virtual-screening metrics for the "early recognition" problem.
    - ROC area, area under the accumulation curve and average rank of actives all weight a hit at rank 1 the same as one at rank N, so they cannot tell a ranking that puts half the actives first from one that scatters them. Enrichment factor ignores order inside the cutoff and everything after it, and its maximum depends on the number of actives and decoys.
    - BEDROC adds an exponential weight with parameter alpha, bounded 0 to 1. The authors suggest alpha = 20, which puts 80% of the score on the first 8% of the list. Scores at different alpha are not comparable.
    - Statistical error: they give an upper bound on the BEDROC standard deviation of 1/sqrt(8n) for n actives, from simulation under an exponential model (about 0.11 at n = 10, 0.05 at n = 50). They advise at least 50 actives.
    - Saturation: to keep scores comparable across studies, the list needs at least alpha x n / (2 x delta) compounds for a tolerated deviation delta (5% means 20 x n / 0.1; for n = 7 that is 1,400 compounds).
    - They recommend reporting the full rank data, and bootstrap resampling to estimate error.
    - **Use for us:** with 7 independent controls the BEDROC standard deviation could be as high as about 0.13, and the repo's 6 curated public labels give a similar figure. So any BEDROC from the controls is an illustration, not evidence. Report enrichment at k and BEDROC with bootstrap intervals, and say the sample is too small to separate methods. The held-out OXTR series (many more actives) is where a real comparison is possible. Caveat: the 1/sqrt(8n) bound comes from the authors' simulations, not a proof.

### D. Parked (kept, not the focus)

16. Chen & Li, Nat Commun 16 (2025), probabilistic improvement optimization with uncertainty-aware GNNs. Snippet. Computational benchmarks (Tartarus, GuacaMol).
17. Hall & Miller, arXiv:0911.3749, bootstrap rank intervals. Snippet. The standard bootstrap can fail to be consistent for ranks.

### E. Clinical failure evidence (why drug-likeness alone is not enough)

- **Sun et al., Acta Pharm Sin B 12:3049-3062 (2022)** (also entry 6). Clinical failure attributed to lack of efficacy (about 40-50%), unmanageable toxicity (about 30%), poor drug-like properties (about 10-15%) and commercial or strategic reasons (about 10%). Trials 2010-2017. The figures are secondhand: the paper takes them from Dowden & Munro 2019 and Harrison 2016. Targeted read.
- **Waring et al., Nat Rev Drug Discov 14:475-486 (2015).** Abstract only; full text paywalled. **High priority to read.** Pooled attrition data for oral small-molecule candidates from AstraZeneca, Lilly, GSK and Pfizer. Safety and toxicology were the largest sources of failure. It reports the first link between physicochemical properties and clinical safety failures, and suggests further control of physicochemical properties is unlikely to change attrition rates much. This argues against letting drug-likeness dominate a ranking.
- **Harrison, Nat Rev Drug Discov 15:817-818 (2016).** Abstract only. Lack of efficacy accounts for about half of phase II and phase III failures.
- **Dowden & Munro, Nat Rev Drug Discov 18:495-496 (2019).** Supplementary table only. Phase III-to-launch success rose from 49% (2010-2012 cohort) to 62% (2015-2017 cohort). Industry-pipeline data from one commercial database.
- **Hwang et al., JAMA Intern Med (2016), PubMed 27723879.** Abstract only. Of products that failed in phase 3 (entered 1998-2008): 57% inadequate efficacy, 17% safety, 22% commercial reasons.

### F. Labor-and-delivery drug development evidence

I found **no study reporting phase-transition success rates specifically for labor-and-delivery drugs.** What exists is pipeline size, trial-level case histories and trial-registry analyses.

- **Fisk & Atun, PLoS Med 5:e22 (2008).** Targeted read of open text. Only 17 drugs in active development for maternal health indications, under 3% of the cardiovascular pipeline; one new drug class licensed in 20 years. Old (2008); treat as background, not current.
- **Steinberg et al., Am J Obstet Gynecol MFM 3:100253 (2021).** Targeted read. ClinicalTrials.gov, 2007-2020: 4,276 obstetrical trials vs 219,235 non-obstetrical. 7.2% of obstetrical trials were stopped early vs 8.8%, but after adjustment the hazard of early stopping was higher for obstetrics (aHR 1.40). Only 15.3% of completed obstetrical trials reported results within 3 years. This measures early discontinuation, not drug efficacy.
- **"Women and babies are dying from inertia", Am J Obstet Gynecol 225:43-50 (2021).** Abstract. Large development costs with unguaranteed return, reluctance of ethics committees to include pregnant women, and unpredictable regulatory paths.
- **McDougall et al., BMC Pregnancy Childbirth (2023), doi 10.1186/s12884-023-05842-9.** Snippet. Landscape of preterm-birth medicines: 178 candidates, 71 in clinical development, 10 judged high potential against target product profiles. All tocolytics in clinical use except atosiban are repurposed medicines used off-label.
- **Saade et al., retosiban phase III trials, Am J Perinatol (2020), PubMed 32380566.** Abstract. Both trials ended early because of slow recruitment (placebo-controlled: 23 participants, 2.6% of target; atosiban-controlled: 97, 29% of target). An operational failure, not a verdict on the molecule.
- **Cochrane review, Flenady et al., CD004452.pub3 (2014).** Abstract. Oxytocin receptor antagonists (largely atosiban) not shown superior to placebo, betamimetics or calcium channel blockers for prolonging pregnancy or neonatal outcomes; fewer maternal adverse effects. Rechecked 2026-12-05: the Cochrane page still lists this version (14 studies, 2,485 women; published 6 June 2014) and one search surfaced no newer one. That is not an exhaustive check, so confirm on the Cochrane Library before citing as current.
- **Nolasiban IMPLANT 2.** News and registry sources only (company-reported 35.6% vs 28.5% ongoing pregnancy, p = 0.031). Not peer reviewed in what I read. Do not cite as evidence.

### G. Clinical need (for the writeup)

- **Grotegut et al., Am J Obstet Gynecol 217:367.e1-e9 (2017).** Abstract and summary. Oxytocin has a narrow therapeutic index and optimal dosing varies widely; 482 women genotyped at 18 OXTR and 7 GRK6 SNPs; some SNPs nominally associated with maximal infusion rate.
- **Reinl et al., Am J Obstet Gynecol (2017), PMC5644384.** Targeted read. Low-dose group (at most 4 mU/min, n = 83) vs high-dose group (20 mU/min or more, n = 104). Overall variant burden not significantly different (P = 0.48); three predicted-damaging variants found only in the high-dose group. High-dose women had higher adjusted odds of cesarean for first-stage arrest (aOR 5.4). Do not claim variants cause high dosing.
- **Phaneuf et al., J Reprod Fertil 120:91-97 (2000).** Abstract. Myometrial oxytocin receptor concentration fell from a median of 477 fmol/mg protein before labor to about 118-140 after prolonged oxytocin-augmented or induced labor.
- **Grotegut et al., Am J Physiol Endocrinol Metab 300(3) (2011), PMC3064008.** Targeted read. Mouse uterine strips lost contractile response to repeated oxytocin unless beta-arrestin-1 or -2 was absent. The authors propose G-protein-biased ligands as a possible approach; this is a proposal, not a tested result.
- **Willets et al. (PMC5419184).** Snippet. Knocking down GRK6 largely prevented oxytocin-induced receptor desensitization in human myometrial cells.
- **GRK6-knockout mouse study (PMC4814475).** Snippet. Enhanced uterine contractility and term stillbirth. Safety caution: removing desensitization entirely is not automatically safe.

### H. Design decisions (all three are proposals; 1 and 2 were implemented earlier on this branch and later removed, see the top of this file)

1. **Separate scoring categories; thresholds only apply to the class they were derived from.** *Was implemented, since removed from the branch:* `applies_to`, tier `NA`, abstention with a reason.
   - Oral small molecules: QED, SAscore, ESOL solubility and TPSA-shape, as in `labor_induction.yaml`. All four come from oral small-molecule data.
   - Peptides and other non-oral drugs: not scored on those four terms. Reported as "not applicable", not 0, until thresholds with a citation exist. Their own hard gates (length, protease sites and so on) stay.
   - Basis: QED's authors say other routes need new reference sets (entry 1).
   - Evidence from my run: the same four terms gave 0 to oxytocin, carbetocin, atosiban, barusiban and vasopressin.
2. **Zero policy.** *Was implemented, since removed from the branch:* `hard`, `ranking.soft_floor`, floors in score and stability. A zero eliminates a molecule only for a hard requirement with evidence behind it. Soft preferences use a floor above zero, or an additive score (CNS MPO precedent, entry 2). Separating categories fixes misapplied thresholds; it does not by itself fix zeros inside the oral class.
3. **Not implemented.** OXTR-specific evidence ranks only inside the domain, with a calibrated interval; otherwise the molecule abstains** (entries 10-12). Drug-likeness stays as a soft term.

### I. Rules for any new direction labels (agonist or antagonist)

Only expert-curated or peer-reviewed labels. Nothing inferred.

- **Accept:** (a) ChEMBL curated mechanism-of-action records, mapped by the repo's `DIRECTION_FROM_ACTION` table; (b) IUPHAR/BPS Guide to Pharmacology curated interactions that state an action; (c) a peer-reviewed paper reporting functional agonist or antagonist data for that exact compound, checked against the paper's text by a person.
- **Reject:** direction inferred from assay type alone; binding-only data (Ki, Kd); vendor catalog descriptions; preprints (unless flagged and approved).
- **Record for every label:** compound ID (ChEMBL ID and InChIKey), label, source type, source record ID, citation (DOI or PMID), assay description and species, retrieval date, and who verified it.
- **Conflicts:** if two sources disagree, exclude the compound and log both.
- **Report:** counts by source type, and direction-label coverage before and after.
- **Access (checked 2026-12-05):** the workspace shell gets a 403 from both ChEMBL and the Guide to Pharmacology, so a bulk pull cannot run here. Europe PMC through the fetch tool was also rate-limited. Route chosen: fetch individual records by web search and verify them by hand (results in section L); a bulk build on a connected machine can follow.
- **Add a pathway field** (Gq/Ca2+, IP3, beta-arrestin, Gi) to each label record, because direction depends on the pathway (section L, finding 2).

### J. Validation plan (proposed; thresholds to be fixed before anything is run)

**Superseded.** The plan that was actually fixed and run is
[VALIDATION_PLAN.md](../validation/PLAN.md), committed before the comparison; the
control's is [VALIDATION_PLAN_control.md](../validation/PLAN_control.md). What
follows is the proposal they came from, kept for the reasoning.

What the repo already has: `bench rediscovery` with scaffold splits, enrichment at k, a random baseline, a nearest-neighbour similarity baseline, interval-coverage checks and abstention reporting.

| Piece | Proposal |
|---|---|
| Positive test cases | Whole OXTR binder series held out from the public data (the antagonist series is the only fold the repo can validate). The seven independent control ligands (cligosiban, nolasiban, L-368,899, L-367,773, WAY-267464, TC OT 39, LIT-001). |
| Negative controls | Property-matched decoys with no OXTR activity (a drug-likeness-only ranking should score near random). Vasopressin-receptor ligands (should not be called OXTR-selective). Barusiban (highly OXTR-selective, yet it failed to delay delivery clinically): a known limit, since binding does not predict clinical efficacy. Oxytocin vs carbetocin (the bias model could not resolve them): pathway bias cannot rank. An out-of-domain stress test with a whole series removed: the ranker should abstain and no coverage should be claimed. |
| Comparisons | Random; QED only; nearest-neighbour similarity to known actives (hardest); legacy composite; new ranking. |
| Metrics | Recovery and enrichment at k; an early-recognition metric such as BEDROC (alpha = 20, bootstrap intervals; see entry 18 for why ROC area and enrichment alone are not enough and how few actives make BEDROC unreliable); observed vs nominal interval coverage with sampling error; abstention rate; performance on molecules that did not abstain. Agreement with the old shortlist is secondary. |
| Success criterion | Report all metrics with confidence intervals whether or not they favour the new ranking. The new ranking should not lose to the nearest-neighbour baseline on held-out scaffolds, or we say plainly that it does. In-domain coverage should be within sampling error of nominal. Every negative control should behave as predicted. |

What this does not show: agonist function, or clinical benefit. It validates binder rediscovery only.

### K. Thresholds for non-oral drugs (peptides, parenteral): what exists, what does not

Search result: **I found no published, ready-to-use desirability thresholds for peptide or parenteral drugs** comparable to QED for oral small molecules. What exists is descriptive. Reading depth for every item below is snippet or abstract only.

19. **Santos, Ganesan & Emery, ChemMedChem 11:2245-2251 (2016), "Oral administration of peptide-based drugs: Beyond Lipinski's rule."** Abstract only (journal full text not in the university repository). Analyses known peptide drugs and clinical candidates by structure, physicochemical properties and administration route, and says cyclic peptides are not reliably better orally than linear ones. The abstract says the work supports peptide design with new descriptor cut-offs beyond the rule of 5, but I could not see the cut-offs. A third-party summary says 108 compounds were classed as peptide drugs, with molecular mass up to about 1,100 Da; that figure is secondhand. **Worth fetching: it is the closest thing to a peptide reference set.**
20. **Richter, Bhansali & Morris (2012), subcutaneous absorption of biotherapeutics (PMC3385825; journal details not confirmed).** Snippet of the PMC text. Molecules up to about 16 kDa mainly reach blood through capillaries, larger ones through lymph. Across species it finds no correlation between molecular weight and bioavailability, and says mechanistic models are not yet feasible. Takeaway: for injected drugs, molecular weight is not a usable pass/fail threshold.
21. **Leeson et al., J Med Chem 64:7210-7230 (2021), "Target-based evaluation of drug-like properties and ligand efficiencies."** Snippet of the PMC text. Compares 643 small-molecule drugs with comparator compounds against the same targets (ChEMBL 26). For 2010-2020 approvals the median molecular weight, lipophilicity and polar surface area were about the same as the target comparators (448 vs 439 Da; ALogP 3.8 vs 3.9; PSA 90.5 vs 91.4). Drugs differed in potency and ligand efficiency. The authors question a fixed "drug-like" space and suggest judging properties against the target's own comparators. **Direct support for ranking against target-specific reference sets, not universal cut-offs.**
22. **Macrocycle perspective (PMC10150360).** Snippet. Macrocycles mostly sit beyond the rule of 5, yet 30-40% of macrocyclic drugs and clinical candidates are orally bioavailable. Supports not zeroing out large molecules.
23. **Erckes & Steuer, RSC Med Chem (2022), peptide lipophilicity and chromatography (PMC9215158).** Snippet. Background on why most peptides have poor oral permeability (polar, above 500 Da). Not a source of thresholds.
24. **Peptide developability review (PMC4287299, AAPS J).** Snippet. Parenteral is the most common route for peptides; low oral bioavailability is the main limit.

**What this means for the design (proposal, not implemented):**
- Keep peptides as "not applicable" on the four oral terms, as in section H. No sourced threshold exists to put in their place.
- The practical alternative that the literature supports is to build a peptide-specific reference set from approved peptide drugs, score against it, and report it as a separate category. That needs a curated list of approved peptide drugs (item 19 may supply one). Not started.
- Leeson 2021 suggests the same logic for oral small molecules acting on OXTR: compare against known OXTR ligands, not only against all oral drugs.

### L. Direction-label verification log (route b: per-record, peer-reviewed sources)

Scope: the 14 controls that were in `oxtr_design_bench/data/controls_oxtr.json` when this was written (main has since added SSR-126768A and L-371,257, which this review did not cover). **Nothing in the repo was changed.** This table is a proposal for corrections. "Source found" means a peer-reviewed paper that appears to report the pharmacology; I read abstracts or search snippets, not full texts, so every row still needs a person to check the paper before a label is accepted (rule in section I). Retrieved 2026-12-05.

| Compound | Repo label | Peer-reviewed source found | What it supports | Flags |
|---|---|---|---|---|
| oxytocin | agonist | Moy et al., Neuropharmacology 144:301 (2019), PMC7384330 (table); Passoni et al. 2016 (below) | Reference agonist: Ca2+ release EC50 0.30 nM; beta-arrestin EC50 23 nM | Repo cites a cryo-EM paper (Waltenspuehl 2022) that I did not recheck |
| carbetocin | agonist | Passoni et al., J Neuroendocrinol 28(4) (2016), PMID 26751410 | Gq-selective, partial agonist at OXTR/Gq; no beta-arrestin-dependent route; Moy 2019: Ca2+ efficacy 92%, beta-arrestin 32% of oxytocin | **Conflict:** repo says "reported V1aR agonism"; Passoni's abstract says carbetocin activates OXTR but not V1aR or V1bR, where it may act as an antagonist |
| atosiban | antagonist | Griffante et al., J Biol Chem 280:16311 (2005) (title only: acts as a "biased agonist" on cell growth); Kim et al., Mol Pharmacol 91:403 (2017): atosiban alone activated NF-kB | Antagonist for the contraction (Gq) pathway; agonist-like on other pathways | **Label is pathway-dependent.** Repo cites Goodwin 1994 AJOG 170:474; I believe that is a pharmacokinetics paper, not verified |
| barusiban | antagonist | Reinheimer, BMC Pregnancy Childbirth 7(Suppl 1):S15 (2007): monkey model, potency 4x atosiban; Nilsson et al., BJOG 110:1025 (2003); Gimpl et al., Eur J Pharmacol 510:9 (2005) | Selective OXTR antagonist | Repo's Eur J Pharmacol 588:318 and Thornton 2009 citations not found or checked |
| vasopressin | agonist (at OXTR) | Moy 2019 table: Ca2+ EC50 5 nM, efficacy 105% of oxytocin; Passoni 2016 notes oxytocin also activates V1a and V1b | Full agonist at OXTR in a Ca2+ assay | Repo cites UniProt and PubChem, which are not curated pharmacology. Replace with Moy 2019 |
| retosiban | antagonist | Liddle et al., Bioorg Med Chem Lett 18:90 (2008); Borthwick & Liddle, Med Res Rev 31:576 (2011); Brighton et al. 2020 (retosiban reduced basal IP3 in myometrium) | Competitive antagonist; Ki 0.65 nM per secondary summaries | Repo cites Borthwick 2012 J Med Chem 55:783, which appears to be the epelsiban paper. Brighton 2020 suggests inverse-agonist-like behaviour on one pathway |
| epelsiban | antagonist | Borthwick et al., J Med Chem 55:783-796 (2012), doi 10.1021/jm201287w | Antagonist, sub-nanomolar (Ki about 0.13 nM per secondary summaries) | Matches the repo's citation, but the repo uses it for both compounds |
| cligosiban | antagonist | Brown et al., Bioorg Med Chem Lett 20:516 (2010), doi 10.1016/j.bmcl.2009.11.097 (reached via a vendor reference and a probe-listing site, which I did not rely on); Br J Pharmacol 181:2869 (2024), PMID 38676555 (prostate contractility) | OXTR antagonist; Ki 9.5 nM per a database that cites PMID 19963374 (not matched to the paper by me) | Repo cites "Clement et al.", which I could not find |
| nolasiban | antagonist | Kim et al., Mol Pharmacol 91:403 (2017); Kim et al., Sci Rep 9:5792 (2019); Täubel et al., Sci Rep 11 (2021) (states competitive, reversible, Ki 52 nM, citing earlier work) | Antagonist of oxytocin-induced signalling and of PGF2a-induced contractions | Repo cites "Pierson et al., Hum Reprod 32:1199 (2017)"; I could not find it |
| L-368,899 | antagonist | Williams et al., J Med Chem 37:565-571 (1994), doi 10.1021/jm00031a004 (abstract: OT receptor IC50 1.3-15 nM for the series, selective over V1a and V2) | Orally bioavailable antagonist | Repo cites JPET 264:308 (1993), which appears from a reference list to describe L-366,509, a related compound, and J Med Chem 38:4634 (1995), not checked |
| L-367,773 | antagonist | **None found this session** | - | Unverified; repo's Adv Exp Med Biol 395:601 citation not read |
| WAY-267464 | agonist | Ring et al., Neuropharmacology 58:69-77 (2010), PMID 19615387 (abstract: high-affinity, potent, selective agonist vs V1a, V2, V1b); Hicks et al., J Neuroendocrinol 24:1012 (2012) (snippet: weak functional effect at OXTR, none at V1aR) | Agonist at OXTR | **Conflict on selectivity:** repo says it is also a V1aR antagonist; the two papers differ. Direction at OXTR is not in doubt |
| TC OT 39 | agonist | Pitt et al., Bioorg Med Chem Lett 14:4585 (2004), PMID 15357997 (compound 39, EC50 33 nM in a reporter assay); Frantz et al., J Med Chem 53:1546 (2010), PMID 20104850; Moy 2019 table: Ca2+ efficacy 102%, beta-arrestin 51% of oxytocin | Agonist, with less beta-arrestin efficacy than calcium efficacy | **Repo's only citation is a vendor page. Replace with Pitt 2004.** Some sources call it a partial agonist |
| LIT-001 | agonist | Frantz et al., J Med Chem 61:8670-8692 (2018), PMID 30199637 (abstract: centrally active nonpeptide full agonists); Hilfiger et al., Sci Rep 10:3017 (2020) reports EC50 25 nM, Emax 96% (secondhand) | Full agonist at OXTR | Matches the repo |

**Findings that change the plan:**
1. **Citation errors in the repo's controls file are likely.** At least five citations (retosiban, cligosiban, nolasiban, L-368,899, TC OT 39) could not be matched to a paper that supports the label, or point to a related compound. Do not reuse them as label provenance until corrected. Fixing them is a separate change to main; I have not made it.
2. **A single agonist/antagonist label hides the pathway.** Atosiban is an antagonist for contraction but agonist-like on cell growth and NF-kB; retosiban lowers basal IP3; carbetocin is Gq-selective with weaker beta-arrestin efficacy. Since the project's idea is a ligand that favours the contraction signal, **labels should carry the pathway and assay** (Gq/Ca2+, IP3, beta-arrestin, Gi), not only "agonist" or "antagonist". I suggest adding a pathway field to the label record in section I.
3. **Moy et al. 2019 gives a small peer-reviewed bias data set** (Ca2+ and beta-arrestin efficacy for oxytocin, carbetocin, vasopressin and TC OT 39 in one assay system). That makes four compounds with a measured bias profile, which is the only ground truth for "pathway bias" I have found. Too few to train or validate a model on, but usable as an illustration. The paper's title also reports that the synthetic agonists did not reproduce an oxytocin metabolite's prosocial effect in a mouse model, a reminder that receptor activity is not clinical effect.
4. **Bulk coverage is still blocked.** Europe PMC through the fetch tool was rate-limited this session and the shell cannot reach ChEMBL or the Guide to Pharmacology, so the count of labels among the 990 public OXTR compounds has not been raised. Only the 14 controls were checked.

### M. Open-source predictors for each ranked property: reported error and domain

Reading depth: snippets or abstracts only. "Open source" means code or models are publicly downloadable.

| Property (repo term) | Candidate tool | Reported performance | Stated domain / known limits | Notes |
|---|---|---|---|---|
| Drug-likeness (`qed`) | QED, Bickerton 2012; RDKit implementation | Compared with chemist ratings (0.67 vs 0.49) | Oral small molecules; 554 of 771 reference drugs also in training | Deterministic from structure: Tier A in the repo's scheme |
| Synthesizability (`synthetic_accessibility`) | SAscore (Ertl & Schuffenhauer 2009, in RDKit contrib) | r2 = 0.89 vs chemists' estimates for 40 molecules | Fragment statistics from PubChem molecules; agreement with opinion, not with synthesis outcome | Alternatives: RAscore (Thakkar et al., Chem Sci 12:3339, 2021, trained on over 200,000 ChEMBL molecules using AiZynthFinder outcomes; open source); SCScore; SYBA |
| Synthesizability, independent check | J Cheminform (2023), doi 10.1186/s13321-023-00678-z, PMC9840255; first author not confirmed | Tests whether SAscore, SYBA, SCScore and RAscore predict AiZynthFinder retrosynthesis results | Results not read | **Read before trusting SAscore as a feasibility predictor** |

| Solubility (`aqueous_solubility`) | ESOL, Delaney 2004 (paywalled, not read) | Secondhand: fitted on 2,874 molecules, average absolute error 0.83 log units (Ramos & White, arXiv 2307.05318) | Simple linear model on logP-type descriptors | A Sci Data paper (2024, doi 10.1038/s41597-024-03105-6) and a related PMC article (PMC10948805) say recent solubility models perform poorly on a newly curated set and often lack a defined applicability domain (first authors not confirmed here) |
| Oral absorption shape (`oral_absorption_shape`) | TPSA rule, Veber 2002 (paywalled, not read) | - | Rat oral bioavailability, small molecules | A rule of thumb, not a calibrated predictor; Leeson 2021 found PSA did not separate drugs from target comparators |
| ADMET panel (a candidate for a toxicity or absorption flag) | ADMET-AI, Swanson et al., Bioinformatics 40:btae416 (2024) | Best average rank on the Therapeutics Data Commons ADMET leaderboard of 22 datasets (author claim); models trained on 41 TDC datasets; predictions shown as percentiles against approved DrugBank drugs | Domain not defined in the parts I saw | Open-source Python package (v2 retrained; v1 differs). **No applicability-domain output** in what I read |
| Toxicity (`predicted_toxicity`, Tier C) | ProTox, pkCSM, ADMETlab, vNN-ADMET (benchmark, Springer s42452-026-08308-7) | The benchmark reports pronounced gaps between tool-reported and independently measured performance | "Limited generalizability beyond original training domains" | Supports keeping toxicity as a flag only |
| Toxicity, novel chemistry | Weiss et al., NeurIPS 2026 tiny paper | On 569 approved drugs below 0.70 ECFP4 similarity to training data, only one dedicated tool beat chance and none beat approval year | **Short workshop paper, not a full peer-reviewed article; snippet** | Same direction as the entry above. Treat as a pointer |
| Chemistry-wide external validation | Benchmark of twelve QSAR software tools on 17 physicochemical and toxicokinetic properties (PMC11674477; authors not recorded) | External predictivity reported inside the applicability domain across 41 validation sets | Authors emphasise performance inside the domain | Gives the template for "report error only where in domain" |
| OXTR affinity | The repo's own random forest | R2 0.459, RMSE 0.73 log units (per repo) | 0 of 50 candidates inside its domain (nearest-neighbour Tanimoto 0.18-0.20 vs 0.76-0.81 inside training) | **I found no public OXTR-specific predictor with a stated domain.** The repo's own model is the only candidate |

Open items for item (iii): read Skoraczynski 2023 and Llompart 2024 in full; find a public OXTR or vasopressin-receptor activity model, if one exists; check whether ADMET-AI exposes a similarity or uncertainty output.

### N. Papers still to fetch (paywalled or not retrievable here)

Already supplied and read: Truchon & Bayly 2007 (full text); the Nature Reviews Drug Discovery news item covering Shultz (summary only).

Still needed, in priority order:
1. **Waring et al. 2015 (Nat Rev Drug Discov)**: physicochemical properties and attrition; the one most likely to change the argument.
2. **Santos, Ganesan & Emery 2016 (ChemMedChem 11:2245)**: peptide drug property cut-offs.
3. **Shultz 2019 (J Med Chem 62:1701)**: the actual oral-drug cut-offs, to replace the news summary.
4. **Delaney 2004** and **Veber 2002**: the sources of two of the four ranked terms.
5. **DeGoey 2018** and **Egbert 2019** (beyond-rule-of-5).
6. **Brown et al. 2010 (Bioorg Med Chem Lett 20:516)**, **Williams et al. 1994 (J Med Chem 37:565)**, **Liddle et al. 2008 (Bioorg Med Chem Lett 18:90)**: to confirm labels in section L.
7. **Dowden & Munro 2019** main text, **Harrison 2016** and **Phaneuf 2000** (seen as abstracts only).
8. **Griffante et al. 2005 (J Biol Chem 280:16311)** and **Brighton et al. 2020** (retosiban): the pathway-dependence evidence in section L.
