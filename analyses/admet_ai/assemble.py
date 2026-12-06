"""Join the frozen repository bundle to local ADMET predictions with QC masks."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from scipy.stats import t


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def finite(value):
    if value is None or value == "":
        return None
    try:
        x = float(value)
    except (ValueError, TypeError):
        return None
    return x if math.isfinite(x) else None


def unique_rows(rows, expected_ids=None):
    ids = [r["candidate_id"] for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate candidate IDs in source table")
    if expected_ids is not None and set(ids) != set(expected_ids):
        raise ValueError("Source table candidate-ID set mismatch")
    return dict(zip(ids, rows))


def paired_docking(rows, candidate_ids):
    pairs = defaultdict(dict)
    for row in rows:
        cid, state, conformer = row["candidate_id"], row["state"], row["conformer"]
        if cid not in candidate_ids or state not in ("active", "inactive") or not conformer:
            raise ValueError("Unknown or missing docking replicate key")
        key = cid, conformer
        if state in pairs[key]:
            raise ValueError("Duplicate docking replicate key")
        value = finite(row["affinity"])
        if value is None:
            raise ValueError("Non-finite docking replicate")
        pairs[key][state] = value
    by_id, bad = defaultdict(list), set()
    for (cid, conformer), states in sorted(pairs.items()):
        if set(states) != {"active", "inactive"}:
            bad.add(cid)
        else:
            by_id[cid].append(states["active"] - states["inactive"])
    result = {}
    for cid in sorted(set(by_id) | bad):
        values = by_id[cid]
        n = len(values)
        if cid in bad or n < 2:
            result[cid] = {"paired_n": n, "paired_complete": False}
            continue
        mean, sd = float(np.mean(values)), float(np.std(values, ddof=1))
        half = float(t.ppf(.975, n - 1) * sd / math.sqrt(n)) if np.ptp(values) > 1e-12 else None
        result[cid] = {"paired_n": n, "paired_complete": True, "delta_mean": mean,
                       "delta_sd": sd, "delta_ci95_low": mean - half if half is not None else None,
                       "delta_ci95_high": mean + half if half is not None else None,
                       "active_sign_count": sum(v < 0 for v in values)}
    return result


def genotype_metrics(rows, candidate_ids):
    models, flags, seen = defaultdict(list), {}, set()
    for row in rows:
        cid, genotype, model, conformer = (row[k] for k in ("candidate_id", "genotype", "model", "conformer"))
        key = cid, genotype, model
        record_key = *key, conformer
        if cid not in candidate_ids or not genotype or not model or not conformer:
            raise ValueError("Unknown or missing genotype key")
        if record_key in seen:
            raise ValueError("Duplicate genotype replicate key")
        seen.add(record_key)
        raw_flag = str(row["is_wildtype_sample"]).lower()
        if raw_flag not in ("true", "false", "1", "0"):
            raise ValueError("Invalid wild-type flag")
        flag = raw_flag in ("true", "1")
        if key in flags and flags[key] != flag:
            raise ValueError("Inconsistent wild-type flags")
        flags[key] = flag
        value = finite(row["affinity"])
        if value is None:
            raise ValueError("Non-finite genotype replicate")
        models[key].append(value)
    grouped = defaultdict(list)
    for key, values in models.items():
        grouped[key[0]].append((key[1], float(np.mean(values)), flags[key], len(values)))
    result = {}
    for cid, entries in grouped.items():
        wt = [mean for _, mean, flag, _ in entries if flag]
        other = defaultdict(list)
        for genotype, mean, flag, _ in entries:
            if not flag:
                other[genotype].append(mean)
        result[cid] = {"wt_model_mean_range": max(wt) - min(wt) if len(wt) >= 2 else None,
                       "wt_flagged_model_count": len(wt),
                       "model_replicates_complete": all(n == 3 for _, _, _, n in entries),
                       "max_variant_mean_shift": max(abs(np.mean(v) - np.mean(wt)) for v in other.values()) if wt and other else None}
    return result


def affinity_domain(candidates, reference):
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
    train = []
    for row in reference:
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            raise ValueError("Invalid affinity-reference structure")
        train.append(generator.GetFingerprint(mol))
    if len(train) < 2:
        raise ValueError("Insufficient affinity-reference structures")
    distances = [max(DataStructs.BulkTanimotoSimilarity(fp, train[:i] + train[i+1:]))
                 for i, fp in enumerate(train)]
    floor = float(np.quantile(distances, .05))
    by_id = {}
    for cid, row in candidates.items():
        fp = generator.GetFingerprint(Chem.MolFromSmiles(row["smiles"]))
        similarity = max(DataStructs.BulkTanimotoSimilarity(fp, train))
        by_id[cid] = {"affinity_reference_similarity": similarity,
                      "affinity_reference_in_domain": similarity >= floor}
    return {"reference_count": len(train), "similarity_floor": floor,
            "fingerprint": "RDKit Morgan radius 3, 2048 bits; reference leave-one-out NN 5th percentile",
            "scope": "Repository affinity reference only; this is NOT an ADMET applicability-domain test.",
            "candidates": by_id}


def assemble(repo, cache_path, metadata_path, policy):
    repo, cache_path = Path(repo).resolve(), Path(cache_path).resolve()
    root = repo / "data/shortlist"
    paths = {n: root / n for n in ("candidates.csv", "predicted.csv", "dualstate_replicates.csv",
                                   "genotype.csv", "controls.csv", "train_oxtr.csv")}
    tables = {n: read_csv(p) for n, p in paths.items()}
    candidates = unique_rows(tables["candidates.csv"])
    if len(candidates) != policy["candidate_count"]:
        raise ValueError("Frozen candidate count changed; explicitly revise the policy")
    predicted = unique_rows(tables["predicted.csv"], candidates)
    canonical = {}
    for cid, row in candidates.items():
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            raise ValueError("Invalid candidate SMILES")
        canonical[cid] = Chem.MolToSmiles(mol, isomericSmiles=True)
    if len(set(canonical.values())) != len(canonical):
        raise ValueError("Duplicate canonical candidate structures")
    cache = json.loads(cache_path.read_text())
    if cache["versions"]["admet-ai"] != policy["admet_ai_version"]:
        raise ValueError("ADMET version does not match the frozen policy")
    cached = unique_rows(cache["candidates"], candidates)
    expected_structures = [{"candidate_id": cid, "smiles": candidates[cid]["smiles"]} for cid in sorted(candidates)]
    structure_hash = hashlib.sha256(json.dumps(expected_structures, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if structure_hash != cache["candidate_structures_sha256"]:
        raise ValueError("Cached prediction input identity hash mismatch")
    for cid, row in cached.items():
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None or Chem.MolToSmiles(mol, isomericSmiles=True) != canonical[cid]:
            raise ValueError("Cached prediction structure mismatch")
    metadata_doc = json.loads(Path(metadata_path).read_text())
    metadata = {r["id"]: r for r in metadata_doc["endpoint_metadata"]}
    all_endpoints = (set().union(*(r["admet"].keys() for r in cached.values()))
                     | set(policy["screening"]["endpoints"]) | {"Solubility_AqSolDB"})
    if all_endpoints - set(metadata):
        raise ValueError("Cached endpoint lacks units and task metadata")
    paired = paired_docking(tables["dualstate_replicates.csv"], candidates)
    genotypes = genotype_metrics(tables["genotype.csv"], candidates)
    domain = affinity_domain(candidates, tables["train_oxtr.csv"])
    dictionary = {}

    def define(name, source, units="dimensionless", role="context", direction=None, evidence="descriptive", **extra):
        dictionary[name] = {"name": name, "source": source, "units": units, "role": role,
                            "direction": direction, "evidence": evidence, **extra}

    for key in candidates[next(iter(candidates))]:
        if key in ("candidate_id", "smiles"):
            continue
        role = "main_ranking" if key == "logs" else "context"
        define("repo." + key, "candidates.csv", "log10(mol/L)" if key == "logs" else "source units",
               role, "maximize" if key == "logs" else None,
               "Inherited ESOL estimate; source computation not regenerated" if key == "logs" else "inherited descriptor/composite",
               note="Legacy composites/ranks and duplicate descriptors are never additional independent votes.")
    for key in predicted[next(iter(predicted))]:
        if key != "candidate_id":
            define("repo." + key, "predicted.csv", "source units", "historical_stress_only" if "repo." + key in policy["historical_stress"]["features"] else "context",
                   "maximize" if "repo." + key in policy["historical_stress"]["features"] else None,
                   "Historical prediction: affinity out-of-domain; selectivity non-reproducible; pathway-bias validation unresolved.")
    for key in cached[next(iter(cached))]["structure"]:
        role = "main_ranking" if key == "sascore" else "review_flag" if key in ("pains_alerts", "brenk_alerts", "unassigned_stereocenters", "lipophilic_low_polarity_3_75_flag") else "context"
        define("structure." + key, "Fresh structure calculations in cached compute_measures.py", "1 easy to 10 difficult" if key == "sascore" else "descriptor-specific",
               role, "minimize" if key == "sascore" else None, "deterministic given algorithm and version")
    for endpoint, spec in sorted(metadata.items()):
        if endpoint not in all_endpoints:
            continue
        role = "main_ranking" if endpoint in (*policy["screening"]["endpoints"], "Solubility_AqSolDB") else "context"
        direction = "minimize" if endpoint in policy["screening"]["endpoints"] else "maximize" if endpoint == "Solubility_AqSolDB" else None
        define("admet." + endpoint, "ADMET-AI " + policy["admet_ai_version"], spec["units"], role, direction,
               "Unvalidated for these candidates; applicability unknown", task_type=spec["task_type"],
               species=spec["species"], reference_url=spec["url"], minimum=spec["minimum"], maximum=spec["maximum"],
               published_dataset_metrics={k: spec[k] for k in ("AUROC", "AUPRC", "R^2", "MAE")},
               screening=endpoint in policy["screening"]["endpoints"],
               note="Classifier score is not a calibrated individual risk. Dataset metrics do not validate these candidate predictions.")
        for suffix in ("sd_disagreement", "min_member", "max_member"):
            define("admet." + endpoint + "." + suffix, "Five ADMET-AI model members", spec["units"], "uncertainty_context",
                   evidence="Model disagreement; not a confidence interval")
    for key, units in {"delta_mean": "docking score difference, active minus inactive", "delta_sd": "docking score difference",
                       "delta_ci95_low": "docking score difference", "delta_ci95_high": "docking score difference",
                       "paired_n": "paired conformer count", "active_sign_count": "paired conformer count",
                       "wt_model_mean_range": "docking score", "wt_flagged_model_count": "model count",
                       "max_variant_mean_shift": "docking score"}.items():
        define("derived." + key, "Paired docking/genotype tables", units,
               "structural_profile_only" if "derived." + key in policy["structural_profile"]["features"] else "context",
               "minimize" if "derived." + key in policy["structural_profile"]["features"] else None,
               "Exploratory inherited docking; scoring geometry/provenance and receptor constructs unverified",
               note="Paired CIs assume independent normal conformer differences; no docking-model error or multiplicity correction. WT metrics consume flags, without verifying receptor sequence.")
    result, qa = [], []
    nonnegative_pk = {"Half_Life_Obach", "VDss_Lombardo", "Clearance_Hepatocyte_AZ", "Clearance_Microsome_AZ"}
    for cid in sorted(candidates):
        source, cached_row = candidates[cid], cached[cid]
        values, validity, flags = {}, {}, []

        def put(name, value, valid=True, reason=None):
            values[name], validity[name] = value, bool(valid)
            if not valid:
                qa.append({"candidate_id": cid, "feature": name, "value": value, "issue": reason or "missing"})

        for table_row in (source, predicted[cid]):
            for key, raw in table_row.items():
                if key in ("candidate_id", "smiles"):
                    continue
                value = (str(raw).lower() == "true" if str(raw).lower() in ("true", "false") else None) if key == "pains_pass" else finite(raw)
                put("repo." + key, value, value is not None, "missing_or_nonfinite")
        for key, value in cached_row["structure"].items():
            put("structure." + key, value, value is not None)
        if cached_row["structure"].get("unassigned_stereocenters", 0):
            flags.append("unspecified_potential_stereochemistry: chemical identity review")
        if cached_row["structure"].get("pains_alerts") or cached_row["structure"].get("brenk_alerts"):
            flags.append("structural_alert: chemistry/assay review")
        if cached_row["structure"].get("lipophilic_low_polarity_3_75_flag"):
            flags.append("3/75 lipophilicity/polarity context flag")
        for endpoint in sorted(all_endpoints):
            if endpoint not in cached_row["admet"]:
                put("admet." + endpoint, None, False, "missing_prediction")
                for suffix in ("sd_disagreement", "min_member", "max_member"):
                    put("admet." + endpoint + "." + suffix, None, False, "missing_prediction")
                continue
            data = cached_row["admet"][endpoint]
            spec = metadata[endpoint]
            members = [finite(x) for x in data["members"]]
            mean = finite(data["mean"])
            good = len(members) == 5 and all(x is not None for x in members) and mean is not None
            if good and not np.isclose(np.mean(members), mean, atol=1e-10, rtol=0):
                raise ValueError("Cached model mean differs from its five member outputs")
            if spec["task_type"] == "classification":
                good = good and all(0 <= x <= 1 for x in members)
            if endpoint in nonnegative_pk:
                good = good and mean >= 0 and all(x >= 0 for x in members)
            if endpoint == "PPBR_AZ":
                good = good and 0 <= mean <= 100 and all(0 <= x <= 100 for x in members)
            put("admet." + endpoint, mean, good,
                "invalid_member_or_mean_for_declared_units; raw prediction retained, not clipped or scored")
            for suffix in ("sd_disagreement", "min_member", "max_member"):
                value = finite(data[suffix])
                put("admet." + endpoint + "." + suffix, value, value is not None)
        d, g = paired.get(cid, {}), genotypes.get(cid, {})
        for key in ("delta_mean", "delta_sd", "delta_ci95_low", "delta_ci95_high", "paired_n", "active_sign_count"):
            value = d.get(key)
            put("derived." + key, value, value is not None, "not_available; never imputed as zero")
        for key in ("wt_model_mean_range", "wt_flagged_model_count", "max_variant_mean_shift"):
            value = g.get(key)
            put("derived." + key, value, value is not None, "not_available; never imputed as zero")
        complete = d.get("paired_complete", False) and d.get("paired_n", 0) >= 3 and g.get("model_replicates_complete", False) and g.get("wt_flagged_model_count", 0) >= 2
        flags += ["ADMET applicability unknown", "experimental safety unknown", "functional OXTR activity unknown"]
        if not domain["candidates"][cid]["affinity_reference_in_domain"]:
            flags.append("historical affinity outside supplied reference domain")
        if not complete:
            flags.append("replicated structural evidence unavailable/incomplete")
        result.append({"candidate_id": cid, "smiles": source["smiles"], "canonical_smiles": canonical[cid],
                       "values": values, "valid": validity, "admet_members": {e: x["members"] for e, x in cached_row["admet"].items()},
                       "structural_complete": bool(complete), "flags": flags,
                       "affinity_domain": domain["candidates"][cid], "experimental_safety": "unknown", "rat_readiness": "not established"})
    return {"schema": "oxtr-combined-feature-matrix-v0.4", "rows": result,
            "feature_dictionary": dictionary, "qc_findings": qa, "affinity_domain": domain,
            "input_hashes": {str(p.relative_to(repo)): sha256(p) for p in paths.values()},
            "cached_measure_sha256": sha256(cache_path), "cached_model_provenance": {k: cache[k] for k in ("versions", "model_sha256", "public_api_max_absolute_difference", "candidate_structures_sha256")},
            "rdkit_for_affinity_domain": rdBase.rdkitVersion,
            "reference_controls": {"row_count": len(tables["controls.csv"]), "role": "Context only; inherited peptide controls are not directly comparable to these small molecules."},
            "notes": ["Raw invalid numeric predictions are retained with validity=false; no zero clipping or favorable imputation.",
                      "No candidate was uploaded and no external candidate data were added.",
                      "All 41 ADMET endpoints are present; only declared eligible features participate in each profile."]}
