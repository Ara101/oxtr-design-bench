"""Render the one-cohort joint analysis as an offline scientific review."""
from __future__ import annotations

import argparse
import html
import json
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parents[1]
DATA=REPO/"data/admet_ai"
RESULTS=REPO/"results/admet_ai/joint66"
os.environ.setdefault("MPLCONFIGDIR",str(ROOT/".mpl-cache"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from assemble import sha256
from mcda import METHODS


def e(value):return html.escape(str(value),quote=True)
def num(value,digits=3):return "—" if value is None else f"{value:.{digits}f}"
def table(headers,rows,ident):
    return '<div class="scroll"><table id="'+ident+'"><thead><tr>'+''.join('<th>'+e(x)+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+x+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table></div>'


def build(out=RESULTS):
    out=Path(out)
    a=json.loads((out/"analysis.json").read_text());m=json.loads((DATA/"feature_matrix.json").read_text())
    inventory=json.loads((ROOT/"source_inventory.json").read_text())
    p=a["policy"];summary=a["summary"];base=a["baseline"];ranked=a["ranking"]
    lookup={r["candidate_id"]:r for r in m["rows"]};ranks={r["candidate_id"]:r for r in ranked}
    screening={s["candidate_id"]:s for s in base["screening"]}
    n=len(ranked)
    fig,axes=plt.subplots(1,2,figsize=(12,max(7,.31*n+2)),gridspec_kw={"width_ratios":[1,1.2]})
    if n:
        values=np.array([[r["methods"][method]["rank"] for method in METHODS] for r in ranked])
        axes[0].imshow(values,cmap="viridis_r",aspect="auto",vmin=1,vmax=max(2,n))
        labels=[r["display_name"]+(' [ref]' if r["row_type"]=="control" else '') for r in ranked]
        for i in range(n):
            for j in range(4):axes[0].text(j,i,num(values[i,j],1),ha="center",va="center",fontsize=7,color="white" if values[i,j]>.55*n else "#17342e")
        axes[0].set(xticks=range(4),xticklabels=["Weighted\nsum","TOPSIS","VIKOR","PROMETHEE\nII"],yticks=range(n),yticklabels=labels,
                    title="Individual-method ranks\nOne joint eligible cohort")
        y=np.arange(n);colors=["#b56c18" if r["row_type"]=="control" else "#174f3d" for r in ranked]
        axes[1].hlines(y,[r["scenario_rank_min"] for r in ranked],[r["scenario_rank_max"] for r in ranked],color="#a4b7ae",linewidth=3)
        axes[1].scatter([r["consensus_rank"] for r in ranked],y,color=colors,s=24,zorder=3)
        axes[1].set(yticks=y,yticklabels=labels,xlim=(0,n+1),xlabel="Joint consensus position",
                    title="Conditional sensitivity ranges\nDots = baseline; amber = reference control")
        axes[1].invert_yaxis();axes[1].grid(axis="x",alpha=.15)
        for ax in axes:ax.tick_params(axis="y",labelsize=8)
    else:
        for ax in axes:ax.text(.5,.5,"No eligible rows",ha="center");ax.axis("off")
    fig.suptitle(f"Joint OXTR analysis: {summary['joint_input_rows']} input rows",fontsize=15)
    fig.text(.5,.015,"Reference labels do not establish safety or OXTR efficacy. Ranges are sensitivity ranges, not confidence intervals.",ha="center",fontsize=8)
    fig.tight_layout(rect=(0,.04,1,.95));fig.savefig(out/"joint_consensus.png",dpi=180);plt.close(fig)

    ranking_rows=[]
    for r in ranked:
        v=r["ranking_raw_values"];source=lookup[r["candidate_id"]]
        role=source["reference_metadata"]["role"] if source["row_type"]=="control" else "designed candidate"
        detail='<details><summary>SMILES / flags</summary><code>'+e(r["smiles"])+'</code><ul>'+''.join('<li>'+e(f)+'</li>' for f in r["flags"])+'</ul></details>'
        ranking_rows.append([str(r["consensus_rank"]),'<strong>'+e(r["display_name"])+'</strong>',e(r["row_type"]),e(r["modality"]),e(role),num(r["consensus_score"]),
                             *[num(r["methods"][method]["rank"],1) for method in METHODS],num(r["balanced_top_k_support"]["3"]),num(r["balanced_top_k_support"]["5"]),
                             num(r["scenario_rank_min"],1)+'–'+num(r["scenario_rank_max"],1),*[num(v['admet.'+x]) for x in ("hERG","AMES","DILI")],
                             num(v["structure.sascore"]),num(v["repo.logs"]),num(v["admet.Solubility_AqSolDB"]),detail])
    ranking_table=table(["Joint rank","Molecule","Row type","Modality","Source role","Borda score","WS rank","TOPSIS rank","VIKOR rank","PROMETHEE rank","Balanced top-3","Balanced top-5","Scenario rank range","hERG","Ames","DILI","SA ↓","ESOL logM ↑","ADMET logM ↑","Review"],ranking_rows,"jointRanking")
    control_rows=[]
    for source in m["rows"]:
        if source["row_type"]!="control":continue
        cid=source["candidate_id"];s=screening[cid];r=ranks.get(cid);meta=source["reference_metadata"]
        reasons='; '.join(x["endpoint"]+': '+x["reason"] for x in s["hold_reasons"]) or "Eligible; safety unresolved"
        control_rows.append([e(source["display_name"]),e(source["modality"]),e(meta["direction"]),e(meta["role"]),e(meta["structure_conflict"]),str(r["consensus_rank"]) if r else "Held — no rank",e(reasons),e(meta["pubchem_cid"])])
    control_table=table(["Reference","Modality","Source direction","Source role","Structure conflict","Position in joint rank","Screening","PubChem CID"],control_rows,"controlAudit")
    held_rows=[]
    for s in base["screening"]:
        if s["eligible_for_exploratory_ranking"]:continue
        reasons='; '.join(x["endpoint"]+': '+x["reason"]+' (mean '+num(x.get("mean"))+', min member '+num(x.get("minimum_member"))+')' for x in s["hold_reasons"])
        held_rows.append([e(s["display_name"]),e(s["row_type"]),e(s["modality"]),e(reasons)])
    held_table=table(["Molecule","Row type","Modality","Reason held"],held_rows,"heldRows")
    feature_table=table(["Criterion","Weight","Preference","Low anchor","High anchor","Reference basis"],
                        [[e(f),num(w,4),e(base["reference_scales"][f]["direction"]),num(base["reference_scales"][f]["low"]),num(base["reference_scales"][f]["high"]),e(base["reference_scales"][f]["basis"])] for f,w in zip(base["features"],base["weights"])],"criteria")
    robust_table=table(["Sensitivity category","Runs","Median rank correlation vs baseline"],[[e(k),str(v["scenario_count"]),num(v["median_spearman_vs_default"])] for k,v in a["robustness"]["groups"].items()],"sensitivity")
    thresholds=table(["Mean threshold","Eligible joint rows","Held/withheld"],[[num(r["threshold"],1),str(r["eligible_count"]),str(summary["joint_input_rows"]-r["eligible_count"])] for r in a["robustness"]["screening_sensitivity"]],"screeningThresholds")
    qc=[]
    for endpoint in ("Half_Life_Obach","VDss_Lombardo","Clearance_Hepatocyte_AZ","Clearance_Microsome_AZ","PPBR_AZ"):
        f="admet."+endpoint
        qc.append([e(endpoint),str(sum(not r["valid"].get(f) for r in m["rows"] if r["row_type"]=="designed_candidate")),str(sum(not r["valid"].get(f) for r in m["rows"] if r["row_type"]=="control")),"Context; zero ranking weight"])
    qc_table=table(["Endpoint with invalid mean/member","Among 50 candidates","Among 16 controls","Treatment"],qc,"predictionQC")
    sources='<ul>'+''.join('<li><a href="'+e(url)+'">'+e(name)+'</a></li>' for name,url in p["sources"].items())+'<li><a href="https://doi.org/10.1021/ci034243x">Delaney ESOL</a></li></ul>'
    payload=json.dumps({"rows":m["rows"],"dictionary":m["feature_dictionary"],"screening":screening,
                        "ranks":{cid:r["consensus_rank"] for cid,r in ranks.items()}},allow_nan=False).replace('</','<\\/')
    page='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Joint OXTR 66-row analysis</title>
<style>body{font:15px/1.55 system-ui,sans-serif;color:#243b31;background:#fafbf9;max-width:1300px;margin:32px auto;padding:0 22px}h1{font-size:31px;line-height:1.2}h2{margin-top:36px}.notice{background:#fff0d7;border-left:5px solid #af7424;padding:16px}.panel{background:#e9f1eb;padding:15px;border-radius:7px}.scroll{overflow:auto;border:1px solid #d6e0d8;border-radius:6px}table{border-collapse:collapse;background:#fff;width:100%;font-size:13px}th,td{padding:9px 11px;text-align:left;vertical-align:top;border-bottom:1px solid #dfe5df}thead{background:#e6efe7}td{font-variant-numeric:tabular-nums}a{color:#12618a}select{font:inherit;padding:7px;max-width:100%}.invalid{background:#fff1e6;color:#963d20}details ul{min-width:240px}code{overflow-wrap:anywhere}img{width:100%;height:auto}.small{font-size:13px;color:#567060}</style>
<h1>Joint OXTR ranking: 50 candidates + 16 reference controls</h1>
<p>Experimental ADMET-AI workflow • latest source pinned to <a href="https://github.com/Ara101/oxtr-design-bench/commit/1f34b4e9293920735d4b5edf15d3583ce1e1265e">1f34b4e</a> • one joint cohort • no candidate uploads</p>
<div class="notice">This compares computational safety/feasibility criteria. Experimental human safety, functional OXTR activity, species-specific vasopressin selectivity and readiness for rat testing remain unestablished. Peptide reference placements also reflect the unvalidated transfer of small-molecule ADMET/ESOL/SA measures to peptides.</div>
<p class="panel">INPUT_ROWS input rows and FEATURE_COUNT feature/uncertainty columns. JOINT_RANKED ranked together after screening: CAND_RANKED candidates + REF_RANKED controls. HELD_ROWS held: CAND_HELD candidates + REF_HELD controls. Held rows have no consensus rank.</p>
<h2>Input set and what changed</h2>
<p>The candidate inputs are the six released shortlist tables. All 16 rows of the separate <code>data/control/controls_reference.csv</code> are included, with structures checked against the latest <code>controls_oxtr.json</code>. The new SSR-126768A and L-371,257 controls are included. The reference CSV and JSON both contain 16 controls.</p>
<p>The updated repository also supplies three 50-row random draws: generated_random50, pool_random50 and selective229_random50. None enters this run. They represent stages of the selection cascade; the files do not establish separate vasopressin-filtered and unfiltered populations. The selected 50 are exactly the previous released shortlist.</p>
<p>All rows share one pre-screening reference scale, one screening policy, the same six common criteria, all four methods and one consensus. Row type, modality and known pharmacology are labels for interpretation; they do not change weights or override a screening hold. The benchmark default evidence-ranking workflow is unchanged.</p>
<h2>Joint ranked order</h2>
JOINT_TABLE
<p class="small">The original IDs rank01–rank50 identify molecules; the joint rank is the new position. Borda score 1 means first in every included method, not certainty of experimental success. Ties share competition ranks; top-k cutoff ties have fractional membership. Scenario ranges are conditional sensitivity ranges, not confidence intervals.</p>
<img src="joint_consensus.png" alt="One joint eligible ranking with method ranks and sensitivity ranges; controls are labelled ref">
<h2>All 16 reference controls: sanity-check view</h2>
CONTROL_TABLE
<p>Nine reference controls are held by the same provisional model rule. These are model signals, not demonstrated human toxicity. There are no supplied endpoint-matched experimental safety labels from which to estimate false-positive rates, sensitivity, specificity or calibrated thresholds. Parameters were not adjusted to make the known controls look favorable.</p>
<p>Oxytocin, carbetocin and atosiban appear within the same eligible order as the designed molecules. Agonists and antagonists need not separate in an ADMET/SA/solubility ranking: no common validated potency or functional-bias measurement is available. Co-crystal and scaffold-analog labels are preserved. The available inherited docking records cover only four peptides; independent small-molecule docking validation remains NOT RUN.</p>
<h2>Criteria, shared scaling and consensus</h2>
FEATURE_TABLE
<p>Residual toxicity, synthesis and solubility each receive one third of the feature weight. The solubility block is split between ESOL and ADMET-AI. Classifier bounds are 0–1; SA uses 1–10; solubility uses a shared range across the full joint input cohort and cached model members before screening. Other columns remain context, including partial docking/genotype records and unsupported historical affinity/bias scores. Missing values stay null with explicit validity masks.</p>
<p>Repo control ESOL values were blank. Fresh values use the published Delaney equation and the pinned RDKit descriptors, rounded to the same three decimals as the inherited candidate table. This equation reproduces all 50 candidate ESOL values within 0.0005 logM; candidate values were retained. All 41 ADMET endpoints use the same model bytes and versions across candidates and controls. Control ensemble means match the official Python prediction API exactly.</p>
<p>Weighted Sum uses benefit utilities directly; TOPSIS applies vector normalization; VIKOR forms range-normalized eligible-cohort regret (v=0.5); PROMETHEE II uses linear preference with q=0.05 and p=0.20 utility units. Weighted Borda consensus gives WS/TOPSIS 1/6 each and VIKOR/PROMETHEE II 1/3 each. Pareto layers are diagnostic, without an extra vote. These preferences and the toxicity rule are declared exploratory assumptions. ADMET/ESOL predictions have Tier C status here because applicability is unestablished; they do not change the benchmark default evidence ranking. The unavailable 25,000-molecule selection baseline was not remeasured.</p>
<h2>Screening and sensitivity</h2>
<p><strong>Endpoint meanings:</strong> hERG predicts the blocker class for a cardiac potassium channel; Ames predicts mutagenicity in a bacterial mutation assay; DILI predicts the drug-induced liver-injury class. These are binary-classifier outputs learned from different labelled datasets. Their definitions are documented by <a href="https://tdcommons.ai/single_pred_tasks/tox/">Therapeutics Data Commons</a>.</p>
<p>A score of 0.9 expresses model support for the positive class. It is not an observed injury rate, percent channel inhibition or a dose-specific risk estimate for these compounds. The calculation receives molecular structure without dose, formulation or rat exposure. Five-member agreement shows ensemble consistency; related models can share errors.</p>
<p>A row is held if any hERG/Ames/DILI mean is ≥0.8 and every one of its five members is ≥0.5. Missing or invalid core predictions also hold. The cutoffs are not calibrated human-risk thresholds. Synthesis and solubility cannot rescue a held row.</p>
THRESHOLDS
SENSITIVITY_TABLE
<p>Model, feature-weight, method-group-weight, scaling, preference-parameter, feature-block and leave-one-row-out scenarios are summarized separately. Balanced top-k support averages the categories equally. Ranking sensitivity retains baseline eligibility; alternative screening policies are saved separately and never vote held rows back into the primary order. These frequencies are not probabilities of safety or activity.</p>
<h2>Held rows</h2>
HELD_TABLE
<h2>Prediction output quality</h2>
QC_TABLE
<p>Physically invalid natural-unit PK outputs are retained with validity=false and have zero ranking weight. No zero clipping or favorable missing-value substitution is used. Negative log-solubility and free-energy values are not invalid merely because they are negative.</p>
<h2>Inspect the complete joint matrix</h2>
<p><select id="feature" aria-label="Matrix feature"></select></p><p class="panel" id="featureInfo"></p>
<div class="scroll"><table id="matrixExplorer"><thead><tr><th>Molecule</th><th>Row type</th><th>Modality</th><th>Raw value</th><th>Valid</th><th>Screening</th><th>Joint rank</th></tr></thead><tbody id="matrixRows"></tbody></table></div>
<h2>Files and reproducibility</h2>
<p><a href="ranked_molecules.json">Joint sorted molecules, including held rows</a> • <a href="../../../data/admet_ai/feature_matrix.json">Full joint matrix</a> • <a href="analysis.json">Method and sensitivity outputs</a> • <a href="../../../analyses/admet_ai/policy.json">Frozen policy</a> • <a href="../../../analyses/admet_ai/source_inventory.json">Repository set inventory</a> • <a href="../../../analyses/admet_ai/README.txt">Run instructions</a></p>
SOURCES
<script>const data=PAYLOAD;const select=document.getElementById('feature');for(const name of Object.keys(data.dictionary).sort()){const o=document.createElement('option');o.value=name;o.textContent=name;select.append(o)}select.value='repo.logs';function update(){const f=select.value;const spec=data.dictionary[f];document.getElementById('featureInfo').textContent=`Source: ${spec.source}; units: ${spec.units}; role: ${spec.role}. ${spec.control_row_source||''}`;const body=document.getElementById('matrixRows');body.replaceChildren();for(const r of data.rows){const tr=document.createElement('tr');const raw=r.values[f];const display=typeof raw==='number'?raw.toPrecision(7):raw==null?'Missing':Array.isArray(raw)?raw.join('; '):String(raw);for(const value of [r.display_name,r.row_type,r.modality,display,r.valid[f]?'Yes':'No / unavailable',data.screening[r.candidate_id].status,data.ranks[r.candidate_id]??'—']){const td=document.createElement('td');td.textContent=String(value);if(!r.valid[f])td.className='invalid';tr.append(td)}body.append(tr)}}select.addEventListener('change',update);update();</script></html>'''
    mapping={"INPUT_ROWS":str(summary["joint_input_rows"]),"FEATURE_COUNT":str(summary["feature_count"]),"JOINT_RANKED":str(summary["ranked_joint_rows"]),"CAND_RANKED":str(summary["by_type"]["designed_candidate"]["ranked"]),"REF_RANKED":str(summary["by_type"]["control"]["ranked"]),"HELD_ROWS":str(summary["held_rows"]),"CAND_HELD":str(summary["by_type"]["designed_candidate"]["held"]),"REF_HELD":str(summary["by_type"]["control"]["held"]),"JOINT_TABLE":ranking_table,"CONTROL_TABLE":control_table,"FEATURE_TABLE":feature_table,"THRESHOLDS":thresholds,"SENSITIVITY_TABLE":robust_table,"HELD_TABLE":held_table,"QC_TABLE":qc_table,"SOURCES":sources,"PAYLOAD":payload}
    for key,value in mapping.items():page=page.replace(key,value)
    (out/"review.html").write_text(page)
    manifest=json.loads((out/"run_manifest.json").read_text())
    manifest["source_code_sha256"]["analyses/admet_ai/build_joint_report.py"]=sha256(__file__)
    for name in ("review.html","joint_consensus.png"):manifest["output_sha256"][name]=sha256(out/name)
    (out/"run_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps({"report":str(out/"review.html"),"joint_input_rows":summary["joint_input_rows"]}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,default=RESULTS);build(p.parse_args().out)
