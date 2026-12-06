"""Checks of joint rather than per-control ranking, identities and missingness."""
import copy
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

from analysis import references, profile_definition, run_profile, screen
from joint_runner import joint_matrix, source_rows, run
from mcda import evaluate
from reference_helpers import validate_references, endpoint_valid
from verify_joint import verify, inside

ROOT=Path(__file__).resolve().parents[3]
CODE=ROOT/"analyses/admet_ai"
RESULTS=ROOT/"results/admet_ai/joint66"
DATA=ROOT/"data/admet_ai"

@pytest.fixture(scope="module")
def policy():return json.loads((CODE/"policy.json").read_text())
@pytest.fixture(scope="module")
def matrix():return json.loads((DATA/"feature_matrix.json").read_text())
@pytest.fixture(scope="module")
def result():return json.loads((RESULTS/"analysis.json").read_text())


def test_joint_membership_is_exactly_previous_50_and_all_16_current_controls(matrix):
    rows=matrix["rows"]
    assert len(rows)==66 and len({r["candidate_id"] for r in rows})==66
    assert {r["candidate_id"] for r in rows if r["row_type"]=="designed_candidate"}=={f"rank{i:02}" for i in range(1,51)}
    raw=source_rows(ROOT/"data/control/controls_reference.csv")
    assert len(raw)==16
    assert {r["candidate_id"] for r in rows if r["row_type"]=="control"}=={"control:"+r["candidate_id"] for r in raw}
    assert {"control:SSR-126768A","control:L-371,257"}<={r["candidate_id"] for r in rows}
    assert len(matrix["feature_dictionary"])==207


def test_current_snapshot_assembles_to_delivered_matrix(policy,matrix):
    assert joint_matrix(policy)==matrix


def test_one_joint_normalisation_references_all_66_not_50_or_per_control(matrix,result):
    base=result["baseline"]
    assert len(base["cohort_ids"])==66
    assert base["reference_scales"]==references(matrix,base["features"])
    all_sol=[r["values"][f] for r in matrix["rows"] for f in ("repo.logs","admet.Solubility_AqSolDB")]
    all_sol += [v for r in matrix["rows"] for v in r["admet_members"]["Solubility_AqSolDB"]]
    assert base["reference_scales"]["repo.logs"]["low"]==min(all_sol)
    assert base["reference_scales"]["repo.logs"]["high"]==max(all_sol)


def test_joint_method_scores_equal_one_manual_eligible_matrix_evaluation(result,policy):
    base=result["baseline"]
    assert len(base["ids"])==28
    direct=evaluate(base["utility_matrix"],base["weights"],policy["method_consensus_weights"],q=.05,p=.2,v=.5)
    assert direct["scores"]==base["scores"]
    assert direct["consensus"]==base["consensus"]
    assert direct["ranks"]==base["ranks"]


def test_marking_a_control_as_candidate_never_changes_its_score_or_gate(matrix,policy):
    definition=profile_definition(policy)
    first=run_profile(matrix,policy,definition,matrix["rows"])
    changed=copy.deepcopy(matrix)
    for r in changed["rows"]:r["row_type"]="designed_candidate";r["reference_metadata"]=None
    second=run_profile(changed,policy,definition,changed["rows"])
    assert first["scores"]==second["scores"]
    assert first["consensus"]==second["consensus"]
    assert first["screening"]==second["screening"]


def test_every_row_accounted_for_and_held_controls_not_forced_back_into_rank(result):
    assert result["summary"]["by_type"]=={"designed_candidate":{"input":50,"ranked":21,"held":29},"control":{"input":16,"ranked":7,"held":9}}
    assert len(result["all_molecules_sorted"])==66
    assert all(r["consensus_rank"] is not None for r in result["all_molecules_sorted"][:28])
    assert all(r["consensus_rank"] is None for r in result["all_molecules_sorted"][28:])
    held={s["candidate_id"] for s in result["baseline"]["screening"] if not s["eligible_for_exploratory_ranking"]}
    assert not held & {r["candidate_id"] for r in result["ranking"]}
    assert len(held)==38


def test_missing_control_genotype_or_historical_scores_stay_null_not_favorable_zeros(matrix):
    controls=[r for r in matrix["rows"] if r["row_type"]=="control"]
    assert all(r["values"]["repo.pred_affinity"] is None and not r["valid"]["repo.pred_affinity"] for r in controls)
    assert all(r["values"]["derived.wt_model_mean_range"] is None and not r["valid"]["derived.wt_model_mean_range"] for r in controls)
    assert all(len(r["admet_members"])==41 and all(len(v)==5 for v in r["admet_members"].values()) for r in controls)


def test_directions_and_bias_labels_do_not_enter_common_criteria(result):
    assert len(result["baseline"]["features"])==6
    assert not set(result["baseline"]["features"]) & {"repo.pred_affinity","repo.bias_score","repo.pred_selectivity_min_counter","derived.delta_mean"}
    assert all(v==0 for v in result["baseline"]["dominance_reversals"].values())


def test_sensitivity_preserves_same_joint_eligible_set_except_omitted_row(result):
    expected=set(result["baseline"]["ids"])
    for group,records in result["robustness"]["scenario_rankings"].items():
        for record in records:
            ids=set(record["ids"])
            assert ids<=expected
            assert len(ids)==len(expected)-(group=="candidate_set")


def test_esol_is_new_control_calculation_and_matches_original_rounding(matrix):
    assert matrix["esol_crosscheck"]["max_absolute_difference_vs_inherited_50"]<.0005
    assert matrix["esol_crosscheck"]["candidate_values_changed"] is False
    raw=source_rows(ROOT/"data/control/controls_reference.csv")
    assert all(not r["logs"] for r in raw)
    assert all(r["values"]["repo.logs"] is not None for r in matrix["rows"])


def test_safety_hold_cannot_be_rescued_by_reference_name_or_material_scores(matrix,policy):
    row=copy.deepcopy(next(r for r in matrix["rows"] if r["display_name"]=="oxytocin"))
    for endpoint in ("hERG","AMES","DILI"):
        row["admet_members"][endpoint]=[.99]*5;row["values"]["admet."+endpoint]=.99
    row["values"]["structure.sascore"]=1;row["values"]["repo.logs"]=0
    assert not screen(row,policy)["eligible_for_exploratory_ranking"]
    row["valid"]["admet.hERG"]=False
    assert screen(row,policy)["hold_reasons"][0]["reason"]=="missing_or_invalid_prediction"


def test_reference_identifier_change_is_caught(matrix):
    doc=json.loads((ROOT/"oxtr_design_bench/data/controls_oxtr.json").read_text())
    doc["controls"][0]["inchikey"]="wrong"
    with pytest.raises(ValueError,match="identity"):
        validate_references(doc,matrix["rows"][:50])


@pytest.mark.parametrize("endpoint,values,expected",[("hERG",[1.01]*5,False),("Half_Life_Obach",[-1]*5,False),("Solubility_AqSolDB",[-5]*5,True)])
def test_endpoint_qc_respects_units_not_blanket_negative_clipping(endpoint,values,expected):
    spec={"id":endpoint,"task_type":"classification" if endpoint=="hERG" else "regression"}
    assert endpoint_valid({"members":values,"mean":np.mean(values)},spec)==expected


@pytest.mark.parametrize("name",["analyses/admet_ai/policy.json","data/control/controls_reference.csv","results/admet_ai/joint66/analysis.json","results/admet_ai/joint66/review.html","analyses/admet_ai/joint_runner.py"])
def test_joint_manifest_detects_changed_policy_input_output_or_code(tmp_path,name):
    clone=tmp_path/"bundle"
    shutil.copytree(ROOT,clone,ignore=shutil.ignore_patterns("__pycache__",".pytest_cache",".mpl-cache",".git"))
    assert verify(clone)["status"]=="verified"
    p=clone/name;p.write_bytes(p.read_bytes()+b"\n")
    with pytest.raises(ValueError,match="SHA-256 mismatch"):verify(clone)


def test_manifest_paths_and_output_cannot_escape_or_overwrite_inputs(tmp_path):
    with pytest.raises(ValueError,match="escapes"):inside(tmp_path,"../unrelated")
    with pytest.raises(ValueError,match="outside source inputs"):run(out=ROOT/"data/shortlist/overwrite")
