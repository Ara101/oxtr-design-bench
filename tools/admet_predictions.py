"""Run ADMET-AI v2 on the released candidates and store the predictions as a table.

Needs `pip install admet-ai` (pulls torch), so it is NOT part of the offline test
path. Run it once; the ranking code reads the committed CSV and needs neither
torch nor a network.

    python tools/admet_predictions.py \
        --candidates data/shortlist/candidates.csv \
        --out data/shortlist/admet_ai_v2.csv \
        --error-out data/admet_ai_endpoint_error.csv

The same script runs on the three control draws in data/control/ (lines starting
with "#" are skipped); --error-out is then left out, because the endpoint error
table does not depend on the molecules:

    python tools/admet_predictions.py \
        --candidates data/control/pool_random50.csv \
        --out data/control/admet_ai_v2_pool_random50.csv

Two things are written:

  1. One row per candidate (identifier only, no structure): every ADMET-AI endpoint
     and a domain check. Columns that repeat what the repo already holds are dropped
     (see slim_columns): the descriptors and alerts that main's candidate and control
     tables already carry, and every DrugBank percentile except the one the ranking
     reads, since each percentile is a transform of the raw column beside it.
  2. The endpoint metadata ADMET-AI ships (task type, reported AUROC / AUPRC / R^2 /
     MAE on its own test split), so the reported error travels with the predictions.

Domain check, and what it is not. A molecule is "in domain" when its mean Tanimoto
distance to its 3 nearest neighbours in the DrugBank-approved reference set that
ships with ADMET-AI is not unusually large, judged against that reference set's own
leave-one-out distances (one-tailed, 95th percentile; the k=3 Morgan radius-2
1024-bit recipe of Hosni, Gillet and Marchese Robinson, ACS Omega 2026). This is
a WEAKER check than comparing a molecule with each ADMET-AI model's own training
data: that data (the TDC datasets) was not available offline, and DrugBank
approved drugs are not the training set of any single endpoint.
"""
from __future__ import annotations

import argparse
import csv
import importlib.metadata as md
from pathlib import Path

import numpy as np

# Descriptor and alert columns ADMET-AI adds that main's data/shortlist/candidates.csv and
# data/control/*_random50.csv already carry under other names (mw, clogp, hba, hbd, qed,
# tpsa, pains_pass). Main's values are the authoritative ones; ADMET-AI's PAINS_alert
# even disagrees with main's pains_pass for some molecules. Lipinski is a function of
# four of them.
MAIN_HAS = ("molecular_weight", "logP", "hydrogen_bond_acceptors",
            "hydrogen_bond_donors", "Lipinski", "QED", "tpsa", "PAINS_alert")
# ADMET-AI also writes "<endpoint>_drugbank_approved_percentile" for every endpoint. Each
# is a transform of the raw column kept beside it; only this one is read (combos.CTRL).
PERCENTILE_SUFFIX = "_drugbank_approved_percentile"
KEEP_PERCENTILE = ("Clearance_Hepatocyte_AZ" + PERCENTILE_SUFFIX,)

K = 3
RADIUS = 2
NBITS = 1024
ALPHA = 0.05


def slim_columns(columns):
    """The columns to write: everything except what main already holds and the
    percentile columns that only restate a raw column."""
    return [c for c in columns
            if c not in MAIN_HAS
            and not (c.endswith(PERCENTILE_SUFFIX) and c not in KEEP_PERCENTILE)]


def _read_rows(path: str) -> list[dict[str, str]]:
    """CSV rows, skipping the leading '#' comment lines the control draws carry."""
    with open(path, newline="", encoding="utf-8") as fh:
        lines = [ln for ln in fh if not ln.lstrip().startswith("#")]
    return list(csv.DictReader(lines))


def _fps(smiles: list[str]):
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)
    return [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def knn_distance(query_fps, ref_fps, k: int = K, exclude_self: bool = False
                 ) -> np.ndarray:
    from rdkit import DataStructs
    out = []
    for fp in query_fps:
        sims = np.asarray(DataStructs.BulkTanimotoSimilarity(fp, ref_fps))
        if exclude_self:
            sims = np.sort(sims)[::-1][1:k + 1]       # drop the identical entry
        else:
            sims = np.sort(sims)[::-1][:k]
        out.append(float(np.mean(1.0 - sims)))
    return np.asarray(out)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--error-out", default=None,
                    help="also write the endpoint error table (shortlist run only)")
    args = ap.parse_args(argv)

    import admet_ai
    from admet_ai import ADMETModel

    res = Path(admet_ai.__file__).parent / "resources" / "data"
    cands = _read_rows(args.candidates)
    ids = [c["candidate_id"] for c in cands]
    smiles = [c["smiles"] for c in cands]

    model = ADMETModel()
    preds = model.predict(smiles=smiles)          # DataFrame, one row per SMILES
    preds.insert(0, "candidate_id", ids)

    # Domain check against the DrugBank-approved reference set shipped with the package.
    with open(res / "drugbank_approved.csv", newline="", encoding="utf-8") as fh:
        ref_smiles = [r["smiles"] for r in csv.DictReader(fh)]
    ref_fps = _fps(ref_smiles)
    null = knn_distance(ref_fps, ref_fps, exclude_self=True)
    cutoff = float(np.quantile(null, 1.0 - ALPHA))
    dist = knn_distance(_fps(smiles), ref_fps)
    preds["drugbank_knn3_distance"] = np.round(dist, 4)
    preds["drugbank_in_domain"] = dist <= cutoff
    preds.attrs["cutoff"] = cutoff

    assert "smiles" not in {c.lower() for c in preds.columns}, "structures must not be written"
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    preds[slim_columns(preds.columns)].to_csv(args.out, index=False)

    if args.error_out:
        # Reported error, copied from the package, plus how the check was calibrated.
        with open(res / "admet.csv", newline="", encoding="utf-8") as fh:
            meta = list(csv.DictReader(fh))
        meta = [r for r in meta if r["id"] not in MAIN_HAS]
        for r in meta:
            r["admet_ai_version"] = md.version("admet-ai")
        meta.append({"category": "Domain check", "id": "drugbank_knn3_distance",
                     "name": f"DrugBank kNN domain cutoff (k={K}, Morgan r={RADIUS}, "
                             f"{NBITS} bits, 95th percentile of reference LOO)",
                     "task_type": "domain", "units": "Tanimoto distance",
                     "minimum": "", "maximum": f"{cutoff:.4f}",
                     "admet_ai_version": md.version("admet-ai")})
        with open(args.error_out, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(meta[0].keys()) +
                               [k for k in meta[-1] if k not in meta[0]])
            w.writeheader()
            w.writerows(meta)

    n_in = int(preds["drugbank_in_domain"].sum())
    print(f"{len(ids)} candidates; {n_in} inside the DrugBank domain "
          f"(cutoff {cutoff:.4f}); admet-ai {md.version('admet-ai')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
