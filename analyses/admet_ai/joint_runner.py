"""Experimental joint ranking of the released 50 plus 16 public references."""
import argparse
import json
from pathlib import Path
import numpy as np
from analysis import profile_definition,run_profile,sensitivity,ranked_table,correlations
from feature_matrix import ROOT,REPO,DATA,load_matrix,source_rows,build_matrix as joint_matrix
from provenance import write_manifest
RESULTS=REPO/'results/admet_ai/joint66'
def save(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')

def run(policy_path=ROOT/"policy.json",out=RESULTS):
    policy_path,out=Path(policy_path).resolve(),Path(out).resolve()
    if any(out == p or p in out.parents for p in ((REPO/"data/shortlist").resolve(),(REPO/"data/control").resolve(),(REPO/"oxtr_design_bench").resolve(),ROOT.resolve())):
        raise ValueError("Output must be outside source inputs and code")
    policy=json.loads(policy_path.read_text())
    matrix=load_matrix()
    if policy != json.loads((ROOT/"policy.json").read_text()):
        raise ValueError("Rebuild the feature matrix after changing the declared policy")
    definition=profile_definition(policy)
    base=run_profile(matrix,policy,definition,matrix["rows"])
    robust=sensitivity(matrix,policy,definition,matrix["rows"],base,np.random.default_rng(policy["random_seed"]))
    ranked=ranked_table(matrix,base,robust)
    lookup={r["candidate_id"]:r for r in matrix["rows"]}
    for row in ranked:
        source=lookup[row["candidate_id"]]
        row.update({k:source[k] for k in ("row_type","display_name","modality")})
    screenings=[]
    for s in base["screening"]:
        r=lookup[s["candidate_id"]]
        screenings.append({**s,**{k:r[k] for k in ("row_type","display_name","modality","smiles")}})
    base["screening"]=screenings
    ordered_all=[]
    rank_by_id={r["candidate_id"]:r for r in ranked}
    for row in ranked:
        ordered_all.append({**row,"screening_status":"eligible_with_unresolved_safety"})
    for s in screenings:
        if s["candidate_id"] not in rank_by_id:
            ordered_all.append({**s,"consensus_rank":None,"consensus_score":None,"screening_status":s["status"]})
    by_type={}
    for kind in ("designed_candidate","control"):
        group=[s for s in screenings if s["row_type"]==kind]
        by_type[kind]={"input":len(group),"ranked":sum(s["candidate_id"] in rank_by_id for s in group),
                       "held":sum(not s["eligible_for_exploratory_ranking"] for s in group)}
    summary={"joint_input_rows":len(matrix["rows"]),"feature_count":len(matrix["feature_dictionary"]),"ranked_joint_rows":len(ranked),
             "held_rows":sum(not s["eligible_for_exploratory_ranking"] for s in screenings),
             "withheld_missing_ranking_features":len(base["withheld_missing_features"]),"by_type":by_type}
    result={"schema":"oxtr-joint-analysis-v0.6","policy":policy,"summary":summary,
            "baseline":base,"ranking":ranked,"all_molecules_sorted":ordered_all,"robustness":robust,
            "feature_correlations":correlations(matrix,definition["features"]),
            "scope":"One shared normalization, screening and four-method consensus cohort. Markers identify controls but never change their feature weights or screening decisions.",
            "partial_feature_note":"Replicated docking, genotype summaries and historical affinity/bias remain in the matrix as context. Their incomplete coverage cannot support one complete joint ranking without imputation.",
            "interpretation":"Computational priorities and conditional sensitivity only. No calibrated human safety, functional OXTR activity, species selectivity or readiness for rat testing established."}
    out.mkdir(parents=True,exist_ok=True)
    save(out/"analysis.json",result)
    save(out/"ranked_molecules.json",{"schema":"oxtr-joint-ranked-v0.6","summary":summary,"eligible_joint_order":ranked,
                                      "all_molecules_sorted":ordered_all,"note":"Held rows follow ranked rows with rank=null; reference controls are labelled and not forced into or out of the order."})
    inputs=[DATA/"feature_matrix.json",DATA/"feature_manifest.json",ROOT/"policy.json"]
    sources=[ROOT/n for n in ("joint_runner.py","analysis.py","mcda.py","provenance.py","feature_matrix.py")]
    write_manifest(out/"run_manifest.json",inputs,sources,[out/n for n in ("analysis.json","ranked_molecules.json")],kind="admet-joint-ranking")
    print(json.dumps(summary,indent=2))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=RESULTS)
    args=p.parse_args();run(out=args.out)
