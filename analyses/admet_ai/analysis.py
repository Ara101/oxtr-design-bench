"""Screen, normalize, rank, aggregate and assess computational sensitivity."""
from __future__ import annotations

import copy
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

from mcda import METHODS, evaluate, consensus, top_k_membership


def screen(row, policy, threshold=None):
    spec = policy["screening"]
    threshold = spec["hold_mean_threshold"] if threshold is None else threshold
    holds, uncertain = [], []
    for endpoint in spec["endpoints"]:
        name = "admet." + endpoint
        members = row["admet_members"].get(endpoint)
        if not row["valid"].get(name, False) or members is None or len(members) != 5:
            holds.append({"endpoint": endpoint, "reason": "missing_or_invalid_prediction"})
            continue
        values = np.asarray(members, dtype=float)
        if not np.isfinite(values).all() or (values < 0).any() or (values > 1).any():
            holds.append({"endpoint": endpoint, "reason": "missing_or_invalid_prediction"})
            continue
        if values.mean() >= threshold and values.min() >= spec["all_members_positive_threshold"]:
            holds.append({"endpoint": endpoint, "reason": "persistent_high_model_signal",
                          "mean": float(values.mean()), "minimum_member": float(values.min())})
        elif values.max() >= spec["all_members_positive_threshold"]:
            uncertain.append(endpoint)
    return {"candidate_id": row["candidate_id"], "eligible_for_exploratory_ranking": not holds,
            "status": "held_for_model_concern_or_missing_prediction" if holds else "eligible_with_unresolved_safety",
            "hold_reasons": holds, "discordant_or_positive_endpoints_for_review": uncertain,
            "threshold": threshold, "human_safety": "unknown", "ADMET_applicability": "unknown"}


def feature_value(row, name, model="mean"):
    if name.startswith("admet.") and name.count(".") == 1:
        endpoint = name.split(".")[1]
        if model.startswith("member_"):
            return float(row["admet_members"][endpoint][int(model.split("_")[1])])
        if model == "max_liability":
            members = row["admet_members"][endpoint]
            return float(min(members) if endpoint == "Solubility_AqSolDB" else max(members))
    return row["values"].get(name)


def references(matrix, features):
    rows, dd = matrix["rows"], matrix["feature_dictionary"]
    sol_values = [r["values"][name] for r in rows for name in ("repo.logs", "admet.Solubility_AqSolDB")
                  if r["valid"].get(name)]
    # Include the full cached solubility-member range in the frozen reference;
    # all references are set before any model-based exclusion or ranking.
    sol_values += [v for r in rows if r["valid"].get("admet.Solubility_AqSolDB")
                   for v in r["admet_members"]["Solubility_AqSolDB"] if np.isfinite(v)]
    result = {}
    for feature in features:
        if dd[feature]["direction"] not in ("minimize", "maximize"):
            raise ValueError("No defined preference direction: " + feature)
        observed = [r["values"][feature] for r in rows if r["valid"].get(feature)]
        if not observed:
            raise ValueError("No valid reference values: " + feature)
        low, high, basis = min(observed), max(observed), "original source cohort observed range"
        if feature == "structure.sascore":
            low, high, basis = 1., 10., "published approximate SA scale; linear preference is an assumption"
        elif feature in ("repo.logs", "admet.Solubility_AqSolDB"):
            low, high, basis = min(sol_values), max(sol_values), "shared original-cohort ESOL/AqSolDB/member logM range"
        elif feature.startswith("admet.") and dd[feature].get("task_type") == "classification":
            low, high, basis = 0., 1., "classifier output bounds; not a calibrated risk scale"
        result[feature] = {"low": float(low), "high": float(high), "direction": dd[feature]["direction"], "basis": basis}
    return result


def utilities(rows, reference_rows, features, refs, scaling="anchored", model="mean"):
    output = np.zeros((len(rows), len(features)), dtype=float)
    clipped = []
    for j, feature in enumerate(features):
        observed = {r["candidate_id"]: feature_value(r, feature, model) for r in reference_rows if r["valid"].get(feature)}
        values = np.asarray([feature_value(r, feature, model) for r in rows], dtype=float)
        if not np.isfinite(values).all() or any(not r["valid"].get(feature) for r in rows):
            raise ValueError("Missing/invalid ranking feature: " + feature)
        sign = 1 if refs[feature]["direction"] == "maximize" else -1
        if scaling == "fractional_rank":
            keys = sorted(observed)
            oriented = np.array([observed[k] for k in keys]) * sign
            transformed = (rankdata(oriented, method="average") - 1) / (len(keys) - 1) if len(keys) > 1 else np.full(len(keys), .5)
            mapping = dict(zip(keys, transformed))
            output[:, j] = [mapping[r["candidate_id"]] for r in rows]
        else:
            if scaling == "anchored":
                low, high = refs[feature]["low"], refs[feature]["high"]
            elif scaling == "cohort_minmax":
                low, high = min(observed.values()), max(observed.values())
            else:
                raise ValueError("Unknown scaling " + scaling)
            raw = (values - low) / (high - low) if high - low > 1e-12 else np.full(len(values), .5)
            clipped += [{"candidate_id": rows[i]["candidate_id"], "feature": feature, "value": float(values[i])}
                        for i in np.flatnonzero((raw < -1e-12) | (raw > 1 + 1e-12))]
            output[:, j] = np.clip(raw if sign > 0 else 1 - raw, 0, 1)
    return output, clipped


def profile_definition(policy, structural=False, historical=False):
    blocks = copy.deepcopy(policy["main_features"])
    masses = dict(policy["block_weights"])
    within = {block: {f: 1 / len(features) for f in features} for block, features in blocks.items()}
    if structural:
        block = policy["structural_profile"]
        within["structural"] = dict(block["features"])
        blocks["structural"] = list(within["structural"])
        masses = {k: v * (1 - block["structural_weight"]) for k, v in masses.items()}
        masses["structural"] = block["structural_weight"]
    if historical:
        block = policy["historical_stress"]
        blocks["unsupported_historical"] = block["features"]
        within["unsupported_historical"] = {f: 1 / len(block["features"]) for f in block["features"]}
        masses = {k: v * (1 - block["weight"]) for k, v in masses.items()}
        masses["unsupported_historical"] = block["weight"]
    features = [f for b in blocks for f in blocks[b]]
    weights = [masses[b] * within[b][f] for b in blocks for f in blocks[b]]
    return {"blocks": blocks, "masses": masses, "within": within, "features": features, "weights": weights}


def dominance_reversals(u, ranks):
    u = np.asarray(u)
    if len(u) == 0:
        return 0
    dominates = (u[:, None] >= u[None, :]).all(axis=2) & (u[:, None] > u[None, :]).any(axis=2)
    rank = np.asarray(ranks)
    return int((dominates & (rank[:, None] > rank[None, :])).sum())


def run_profile(matrix, policy, definition, cohort, threshold=None, model="mean", scaling=None,
                weights=None, method_weights=None, q=None, p=None, v=None, omit_ids=()):
    features = definition["features"]
    for feature in features:
        role = matrix["feature_dictionary"][feature]["role"]
        if role == "historical_stress_only" and "unsupported_historical" not in definition["blocks"]:
            raise ValueError("Unsupported historical feature cannot enter the primary ranking")
        if role == "structural_profile_only" and "structural" not in definition["blocks"]:
            raise ValueError("Partial structural feature requires the separate structural profile")
    refs = references(matrix, features)
    screened = {r["candidate_id"]: screen(r, policy, threshold) for r in cohort}
    eligible, withheld = [], []
    for row in cohort:
        cid = row["candidate_id"]
        if cid in omit_ids:
            continue
        if not screened[cid]["eligible_for_exploratory_ranking"]:
            continue
        missing = [f for f in features if not row["valid"].get(f)]
        if missing:
            withheld.append({"candidate_id": cid, "missing_ranking_features": missing})
        else:
            eligible.append(row)
    ids = [r["candidate_id"] for r in eligible]
    u, clipped = utilities(eligible, matrix["rows"], features, refs,
                           scaling or policy["baseline_scaling"], model)
    result = evaluate(u, definition["weights"] if weights is None else weights,
                      policy["method_consensus_weights"] if method_weights is None else method_weights,
                      q=policy["promethee"]["q"] if q is None else q,
                      p=policy["promethee"]["p"] if p is None else p,
                      v=policy["vikor"]["v"] if v is None else v,
                      tolerance=policy["numerical_tie_tolerance"])
    result.update({"ids": ids, "cohort_ids": [r["candidate_id"] for r in cohort], "screening": list(screened.values()),
                   "withheld_missing_features": withheld, "features": features,
                   "weights": definition["weights"] if weights is None else list(map(float, weights)),
                   "feature_blocks": definition["blocks"], "block_weights": definition["masses"],
                   "reference_scales": refs, "scaling": scaling or policy["baseline_scaling"],
                   "prediction_scenario": model, "utility_matrix": u.tolist(), "clipped_reference_values": clipped})
    result["method_settings"] = {"consensus_weights": policy["method_consensus_weights"] if method_weights is None else method_weights,
                                "q": policy["promethee"]["q"] if q is None else q,
                                "p": policy["promethee"]["p"] if p is None else p,
                                "v": policy["vikor"]["v"] if v is None else v}
    result["dominance_reversals"] = {m: dominance_reversals(u, result["ranks"][m]) for m in METHODS}
    result["dominance_reversals"]["consensus"] = dominance_reversals(u, result["consensus"]["rank"])
    result["vikor_diagnostics"]["compromise_candidate_ids"] = [ids[i] for i in result["vikor_diagnostics"].get("compromise_indices", [])]
    return result


def compact(result, label):
    return {"label": label, "ids": result["ids"], "rank": result["consensus"]["rank"],
            "midrank": result["consensus"]["midrank"], "score": result["consensus"]["score"],
            "method_ranks": result["ranks"], "dominance_reversals": result["dominance_reversals"],
            "feature_weights": result["weights"], "method_settings": result["method_settings"],
            "prediction_scenario": result["prediction_scenario"], "scaling": result["scaling"]}


def summarise_scenarios(base, groups, top_k):
    summaries = {}
    for group, records in groups.items():
        by_id = {}
        for cid in base["ids"]:
            values, supports, scores = [], {str(k): [] for k in top_k}, []
            for record in records:
                if cid not in record["ids"]:
                    continue
                i = record["ids"].index(cid)
                values.append(record["midrank"][i])
                scores.append(record["score"][i])
                for k in top_k:
                    supports[str(k)].append(float(top_k_membership(record["midrank"], k)[i]))
            by_id[cid] = {"available_scenarios": len(values), "rank_min": min(values) if values else None,
                          "rank_max": max(values) if values else None, "rank_median": float(np.median(values)) if values else None,
                          "rank_q25": float(np.quantile(values, .25)) if values else None,
                          "rank_q75": float(np.quantile(values, .75)) if values else None,
                          "top_k_fraction": {k: float(np.mean(v)) if v else None for k, v in supports.items()},
                          "mean_borda_score": float(np.mean(scores)) if scores else None}
        rhos, retained = [], []
        for record in records:
            common = [cid for cid in base["ids"] if cid in record["ids"]]
            if len(common) >= 3:
                a = [base["consensus"]["midrank"][base["ids"].index(cid)] for cid in common]
                b = [record["midrank"][record["ids"].index(cid)] for cid in common]
                rho = spearmanr(a, b).statistic
                if np.isfinite(rho):
                    rhos.append(float(rho))
            if base["ids"]:
                k = min(10, len(base["ids"]))
                base_top = top_k_membership(base["consensus"]["midrank"], k)
                sample_top = top_k_membership(record["midrank"], k)
                retained.append(sum(min(float(base_top[base["ids"].index(cid)]), float(sample_top[record["ids"].index(cid)])) for cid in common))
        summaries[group] = {"scenario_count": len(records), "candidates": by_id,
                            "median_spearman_vs_default": float(np.median(rhos)) if rhos else None,
                            "median_default_top10_retained": float(np.median(retained)) if retained else None}
    return summaries


def sensitivity(matrix, policy, definition, cohort, base, rng, structural=False):
    groups = {k: [] for k in ("model", "feature_weights", "family_weights", "normalisation", "method_parameters", "feature_blocks", "candidate_set")}

    def add(group, label, **kwargs):
        result = run_profile(matrix, policy, definition, cohort, **kwargs)
        if result["ids"] != base["ids"] and group != "candidate_set":
            raise ValueError("A ranking sensitivity scenario changed eligibility unexpectedly")
        groups[group].append(compact(result, label))

    for name in ("mean", "max_liability", *(f"member_{i}" for i in range(5))):
        add("model", name, model=name)
    for name in policy["sensitivity_scaling"]:
        add("normalisation", name, scaling=name)
    for q, p in policy["promethee"]["sensitivity_pairs"]:
        for v in policy["vikor"]["sensitivity_v"]:
            add("method_parameters", f"q={q},p={p},v={v}", q=q, p=p, v=v)
    block_names = list(definition["blocks"])
    masses = np.array([definition["masses"][b] for b in block_names])
    for draw in range(policy["weight_draws"]):
        drawn = rng.dirichlet(30 * masses)
        weights = []
        for b, mass in zip(block_names, drawn):
            within = np.array([definition["within"][b][f] for f in definition["blocks"][b]])
            within = rng.dirichlet(12 * within) if len(within) > 1 else within
            weights.extend(mass * within)
        add("feature_weights", f"draw_{draw}", weights=weights)
    for draw in range(policy["family_weight_draws"]):
        a, b, c = rng.dirichlet([6., 6., 6.])
        weights = {"weighted_sum": a / 2, "topsis": a / 2, "vikor": b, "promethee_ii": c}
        # Same feature-method outputs, different consensus preferences only.
        alt = consensus(base["ranks"], weights, policy["numerical_tie_tolerance"])
        groups["family_weights"].append({"label": f"draw_{draw}", "ids": base["ids"], **alt,
                                           "method_ranks": base["ranks"], "dominance_reversals": {"consensus": dominance_reversals(base["utility_matrix"], alt["rank"])}})
        groups["family_weights"][-1]["consensus_weights"] = {k: float(v) for k, v in weights.items()}
    for block in block_names:
        weights = [0 if f in definition["blocks"][block] else w for f, w in zip(definition["features"], definition["weights"])]
        add("feature_blocks", "omit_" + block, weights=weights)
    if len(definition["blocks"].get("solubility", [])) == 2:
        # Test each solubility model alone without giving the block extra mass.
        for dropped in definition["blocks"]["solubility"]:
            weights = list(definition["weights"])
            target_mass = sum(weights[definition["features"].index(f)] for f in definition["blocks"]["solubility"])
            for f in definition["blocks"]["solubility"]:
                weights[definition["features"].index(f)] = 0 if f == dropped else target_mass
            add("feature_blocks", "omit_" + dropped, weights=weights)
    for cid in base["ids"]:
        add("candidate_set", "omit_" + cid, omit_ids=(cid,))
    screening_runs = []
    for threshold in policy["screening"]["sensitivity_mean_thresholds"]:
        result = run_profile(matrix, policy, definition, cohort, threshold=threshold)
        screening_runs.append({"threshold": threshold, "eligible_count": len(result["ids"]),
                               "eligible_ids": result["ids"], "conditional_consensus": compact(result, f"threshold_{threshold}"),
                               "note": "Different eligibility policies; never pooled into the baseline ranking or used to vote held compounds back in."})
    return {"groups": summarise_scenarios(base, groups, policy["top_k"]), "scenario_rankings": groups,
            "screening_sensitivity": screening_runs,
            "top_k_informative": {str(k): len(base["ids"]) > k for k in policy["top_k"]},
            "interpretation": "Conditional computational sensitivity, not probabilities of safety, OXTR activity or experimental success. Weight-draw distributions are design choices, not learned posteriors. Categories are reported separately to avoid overweighting numerous similar scenarios."}


def ranked_table(matrix, base, robustness):
    lookup = {r["candidate_id"]: r for r in matrix["rows"]}
    result = []
    for i, cid in enumerate(base["ids"]):
        row = lookup[cid]
        groups = [g["candidates"][cid] for g in robustness["groups"].values() if g["candidates"][cid]["available_scenarios"]]
        result.append({"candidate_id": cid, "smiles": row["smiles"], "canonical_smiles": row["canonical_smiles"],
                       "consensus_rank": base["consensus"]["rank"][i],
                       "consensus_score": base["consensus"]["score"][i],
                       "methods": {m: {"rank": base["ranks"][m][i], "native_score": base["scores"][m][i]} for m in METHODS},
                       "pareto_layer": base["pareto_layer"][i],
                       "scenario_rank_min": min(g["rank_min"] for g in groups) if groups else None,
                       "scenario_rank_max": max(g["rank_max"] for g in groups) if groups else None,
                       "balanced_top_k_support": {str(k): float(np.mean([g["top_k_fraction"][str(k)] for g in groups])) if groups else None for k in (3, 5, 10)},
                       "core_toxicity_mean": {e: row["values"]["admet." + e] for e in ("hERG", "AMES", "DILI")},
                       "ranking_raw_values": {f: row["values"][f] for f in base["features"]},
                       "structural_complete": row["structural_complete"], "flags": row["flags"],
                       "weighted_sum_contributions": {f: float(base["utility_matrix"][i][j] * base["weights"][j]) for j, f in enumerate(base["features"])},
                       "experimental_safety": "unknown", "rat_readiness": "not established"})
    return sorted(result, key=lambda r: (r["consensus_rank"], r["candidate_id"]))


def correlations(matrix, features):
    output = []
    for i, a in enumerate(features):
        for b in features[i+1:]:
            pairs = [(r["values"][a], r["values"][b]) for r in matrix["rows"] if r["valid"].get(a) and r["valid"].get(b)]
            rho = None
            if len(pairs) >= 3:
                x, y = np.array(pairs).T
                if np.ptp(x) > 0 and np.ptp(y) > 0:
                    rho = float(spearmanr(x, y).statistic)
            output.append({"feature_a": a, "feature_b": b, "n": len(pairs), "spearman": rho})
    return output


def analyze(matrix, policy):
    rng = np.random.default_rng(policy["random_seed"])
    main_def = profile_definition(policy)
    main = run_profile(matrix, policy, main_def, matrix["rows"])
    robust_main = sensitivity(matrix, policy, main_def, matrix["rows"], main, rng)
    structural_cohort = [r for r in matrix["rows"] if r["structural_complete"]]
    structural_def = profile_definition(policy, structural=True)
    structural = run_profile(matrix, policy, structural_def, structural_cohort)
    robust_struct = sensitivity(matrix, policy, structural_def, structural_cohort, structural, rng, structural=True)
    historical = run_profile(matrix, policy, profile_definition(policy, historical=True), matrix["rows"])
    historical["contributes_to_primary_consensus"] = False
    historical["warning"] = policy["historical_stress"]["label"]
    selected = list(dict.fromkeys(main_def["features"] + structural_def["features"] + policy["historical_stress"]["features"]
                                 + ["structure.qed_context_only", "structure.clogp_rdkit", "structure.mw", "structure.tpsa"]))
    count_invalid = Counter(x["feature"] for x in matrix["qc_findings"] if x["value"] is not None)
    return {"schema": "oxtr-combined-analysis-v0.4", "policy": policy,
            "summary": {"candidate_count": len(matrix["rows"]), "feature_count": len(matrix["feature_dictionary"]),
                        "primary_eligible_count": len(main["ids"]),
                        "primary_held_count": sum(not r["eligible_for_exploratory_ranking"] for r in main["screening"]),
                        "primary_withheld_missing_features_count": len(main["withheld_missing_features"]),
                        "structural_evidence_count": len(structural_cohort), "structural_eligible_count": len(structural["ids"]),
                        "affinity_reference_in_domain_count": sum(r["affinity_domain"]["affinity_reference_in_domain"] for r in matrix["rows"]),
                        "invalid_prediction_counts_any_member_or_mean": dict(count_invalid)},
            "main": {"baseline": main, "ranking": ranked_table(matrix, main, robust_main), "robustness": robust_main,
                     "scope": "Common-feature exploratory safety/feasibility consensus; repository ESOL and fresh SA included. No validated OXTR potency criterion available for all 50."},
            "structural": {"baseline": structural, "ranking": ranked_table(matrix, structural, robust_struct), "robustness": robust_struct,
                           "scope": policy["structural_profile"]["label"]},
            "unsupported_historical_stress": historical, "feature_correlations": correlations(matrix, selected),
            "global_interpretation": "No measured outcomes are available for these candidates. Agreement assesses mathematical robustness only. Excluded and unknown values never become favorable zeros."}
