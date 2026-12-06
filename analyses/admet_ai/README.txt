OPTIONAL EXPERIMENTAL ADMET-AI AND JOINT RANKING

This workflow adds local ADMET-AI predictions and an exploratory comparison of
the released 50 molecules and all 16 public reference controls. It reads the
native repository tables directly. It does not replace the default benchmark
commands, evidence-tier rules, original ranking or selection-effect analysis.

The 66-row matrix contains 207 feature/uncertainty columns, with explicit missing
and invalid-value masks. All 41 ADMET endpoints retain five model-member outputs.
Predictions were computed locally; no structures were uploaded. Model weights,
training datasets, receptor coordinates and the private campaign are not vendored.

REPRODUCE THE CACHED ANALYSIS

Use a separate Python 3.11 environment. The historical ADMET-AI version requires
different RDKit/numerics pins from the main benchmark conda environment. The
default benchmark environment/environment.yml is unchanged.

From the repository root:
  python3.11 -m venv .venv-admet
  .venv-admet/bin/python -m pip install -r environment/admet-ai-analysis.txt
  .venv-admet/bin/python analyses/admet_ai/feature_matrix.py
  .venv-admet/bin/python analyses/admet_ai/joint_runner.py
  .venv-admet/bin/python analyses/admet_ai/build_joint_report.py
  .venv-admet/bin/python analyses/admet_ai/verify_joint.py
  .venv-admet/bin/python -m pytest analyses/admet_ai/tests -q

These commands use committed prediction caches without new model/network calls.
Open results/admet_ai/joint66/review.html in a browser for the offline report.
The HTML uses local files; its embedded feature explorer needs no remote service.
The PNG alongside it is also available as a standalone figure. GitHub displays
HTML as source; use a local checkout or download the directory to view it.

RECOMPUTE THE MODEL PREDICTIONS

In the separate environment:
  .venv-admet/bin/python -m pip install -r environment/admet-ai-prediction.txt
  .venv-admet/bin/python analyses/admet_ai/run_admet.py
  .venv-admet/bin/python analyses/admet_ai/feature_matrix.py
  .venv-admet/bin/python analyses/admet_ai/joint_runner.py
  .venv-admet/bin/python analyses/admet_ai/build_joint_report.py
  .venv-admet/bin/python analyses/admet_ai/verify_joint.py --models

run_admet.py --cohort candidates|references|both controls which cache is rebuilt.
Reference inputs are generated from the recorded repository structures; no SMILES
are transcribed from memory. The prediction adapter checks each retained ensemble
mean against the official ADMET-AI Python API. Cached versions and model hashes
record the measurement environment. Model bytes are obtained through the pinned
package installation, not committed here. Numerical environments must be compared
explicitly when rerunning on a different platform.

FILES AND PROVENANCE

analyses/admet_ai/: prediction, matrix, ranking/report code, policy and tests.
data/admet_ai/: two prediction caches, endpoint metadata, generated reference
input, joint feature matrix and feature_manifest.json.
results/admet_ai/joint66/: ranking/sensitivity JSON, all-molecule sorted JSON,
HTML report, figure and run_manifest.json.

The source tables and controls are pinned to the repository base recorded in
policy.json. Manifest paths are repository-relative. Hash checks detect changes
to inputs, code, policy, matrix and reports. They are unsigned consistency records,
not authentication or biological validation. Editing code or policy requires
regenerating the affected artifacts. Original input tables are never overwritten.

SELECTION AND EVIDENCE SCOPE

Only the original released 50 plus the 16 current controls are analyzed. The three
random 50-row draws remain unused. Their labels describe selection stages and
do not establish separate vasopressin-filtered/unfiltered populations.

ADMET and ESOL predictions are explicitly Tier C here: applicability to this
cohort is unestablished. Better prediction performance elsewhere does not make
them measured Tier A evidence. The unavailable 25,000-molecule census has not
been remeasured; this workflow makes no claim to fix the full-library saturation
problem or validate selection enrichment. All reference pharmacology/counter-
target labels remain interpretation metadata, not fitted training labels.

SCALING, SCREENING AND RANKING

One joint 66-row reference cohort is used before screening. The same six common
criteria and weights apply to every row, with three equally weighted blocks:
  hERG, Ames and DILI means, lower preferred, 1/9 each;
  fresh SAScore, lower preferred, 1/3;
  ESOL and ADMET solubility, higher preferred, 1/6 each.

Classifier bounds are [0,1], SA uses its approximate [1,10] scale, and both
solubility estimates share the joint logM range including model members. Fresh
control ESOL uses Delaney's published equation with pinned RDKit descriptors;
this equation reproduces the inherited 50 values within export rounding precision.
Candidate ESOL values are retained, and control predictions are rounded to the
same three decimals. Their distinct provenance is recorded.

The provisional screen holds a row if any hERG/Ames/DILI mean is >=0.8 AND all
five members are >=0.5, or a core prediction is missing/invalid. These research
cutoffs were inherited without tuning to make the references look favorable.
They do not define human toxicity or a safety-cleared complement. Synthesis and
solubility cannot offset a hold. All rows remain visible with hold reasons.

Weighted Sum, vector-normalized TOPSIS, VIKOR (v=0.5) and linear-preference
PROMETHEE II (q=0.05,p=0.20 utility units) enter weighted Borda consensus. Method
weights are WS/TOPSIS 1/6 each and VIKOR/PROMETHEE II 1/3 each. Preference weights
and thresholds are exploratory assumptions. Pareto layers are diagnostic only.
Ties share ranks and top-k cutoff ties receive fractional membership.

Seven sensitivity categories vary models, weights, method weights, scaling,
preference parameters, feature blocks and eligible-row membership. Categories
are summarized separately; balanced top-k support averages categories equally.
Alternative screening policies are reranked separately. Support and rank ranges
are conditional computational sensitivity, not probabilities or confidence
intervals for safety, activity or experimental success.

The checked result has 28 jointly ranked rows (21 candidates, 7 controls), with
38 held (29 candidates, 9 controls). Known pharmacology is not endpoint-matched
hERG/DILI ground truth, so these flags cannot be labelled true or false positives.
Oxytocin, carbetocin and atosiban are not held by this rule; their lower scores
do not establish safety. Peptide transferability of
small-molecule ADMET/ESOL/SA is unestablished, and modality labels are preserved.

Physically invalid natural-unit PK outputs stay raw with validity=false and
zero ranking weight. Negative logS/logD and energy values are not invalid merely
because they are negative. Partial docking/genotype and unsupported historical
efficacy scores remain context, without favorable zero imputation or extra votes.

Experimental safety, OXTR agonism/bias, species-specific V1aR selectivity, exposure
and readiness for rat testing remain unestablished. Independent small-molecule
docking validation remains NOT RUN because no corresponding scores were supplied.

Sources: policy.json and data/admet_ai/endpoint_metadata.json record the primary
method references, endpoint definitions and published dataset-level metrics.
