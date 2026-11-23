"""
The rediscovery benchmark: would this method have found a series it had not seen?

HOW IT WORKS. Hold out a whole Murcko scaffold. Fit on everything else. Ask how
much of the held-out series lands in the top k, against two baselines: random,
and nearest-neighbour similarity to the training set. Report per fold, with its
n, its calibration and its abstention rate.

WHAT IT CAN AND CANNOT MEASURE. It measures rediscovery of BINDERS. It cannot
measure rediscovery of agonists, because public pChEMBL values aggregate pKi,
pKd, pIC50 and pEC50 -- a binding constant and a functional potency averaged
together, with mechanism discarded. A TPP whose
``rediscovery_validation.available`` is false is refused here rather than being
run and quietly reported as if the number transferred.

WHY THE NEAREST-NEIGHBOUR BASELINE MATTERS MOST. Random is easy to beat and
proves nothing. Similarity-to-training is the baseline that hurts: if a model
cannot beat "score every molecule by how much it looks like what I already
know", it has learned nothing transferable, and on a scaffold-held-out split
that baseline is deliberately handicapped -- which makes losing to it
informative.

SUCCESS IS HONEST REPORTING, NOT A HIGH NUMBER. A negative result with
calibrated uncertainty and a stated abstention rate is a valid headline, and on
a dataset of roughly ten usable folds it is the likelier one.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Sequence

import numpy as np

from . import calibration, splits


@dataclass
class FoldResult:
    fold: str
    kind: str
    circular: bool
    n_test: int
    n_train: int
    n_actives: int
    recovery_at_k: dict[int, float | None] = field(default_factory=dict)
    enrichment_at_k: dict[int, float | None] = field(default_factory=dict)
    baseline_random_at_k: dict[int, float | None] = field(default_factory=dict)
    baseline_similarity_at_k: dict[int, float | None] = field(default_factory=dict)
    beats_similarity: bool | None = None
    calibration: dict[str, Any] | None = None
    abstention_rate: float | None = None
    k_covers_fraction: float | None = None
    circular_reason: str = ""
    messages: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        return {
            "fold": self.fold, "kind": self.kind, "circular": self.circular,
            "circular_reason": self.circular_reason,
            "n_test": self.n_test, "n_train": self.n_train,
            "n_actives": self.n_actives,
            "recovery_at_k": {str(k): v for k, v in self.recovery_at_k.items()},
            "enrichment_at_k": {str(k): v for k, v in self.enrichment_at_k.items()},
            "baseline_random_at_k": {str(k): v
                                     for k, v in self.baseline_random_at_k.items()},
            "baseline_similarity_at_k": {str(k): v
                                         for k, v in self.baseline_similarity_at_k.items()},
            "beats_similarity_baseline": self.beats_similarity,
            "k_covers_fraction_of_fold": self.k_covers_fraction,
            "abstention_rate": self.abstention_rate,
            "calibration": self.calibration,
            "messages": self.messages,
        }


@dataclass
class RediscoveryReport:
    tpp: str = ""
    modality: str = ""
    split: str = ""
    verdict: str = "NOT_RUN"
    available: bool = True
    unavailable_reason: str = ""
    dataset: dict[str, Any] = field(default_factory=dict)
    split_report: dict[str, Any] = field(default_factory=dict)
    folds: list[FoldResult] = field(default_factory=list)
    circular_folds: list[FoldResult] = field(default_factory=list)
    in_domain_split: dict[str, Any] = field(default_factory=dict)
    messages: list[str] = field(default_factory=list)
    ks: tuple[int, ...] = (5, 10, 25)

    def as_dict(self) -> dict[str, Any]:
        return {
            "benchmark": "rediscovery",
            "tpp": self.tpp, "modality": self.modality, "split": self.split,
            "verdict": self.verdict,
            "rediscovery_validation_available": self.available,
            "unavailable_reason": self.unavailable_reason,
            "dataset": self.dataset,
            "split": self.split_report,
            "k_values": list(self.ks),
            "folds": [f.as_dict() for f in self.folds],
            "circular_folds_reported_separately": [f.as_dict()
                                                   for f in self.circular_folds],
            "in_domain_out_of_domain": self.in_domain_split,
            "headline": self.headline(),
            "messages": self.messages,
        }

    def headline(self) -> dict[str, Any]:
        """Deliberately NOT a single averaged recovery number.

        Averaging across folds of n=10 to n=100 into one figure would imply a
        precision the data does not have. The headline is the distribution plus
        the count of folds that beat the similarity baseline.
        """
        usable = [f for f in self.folds if not f.circular]
        if not usable:
            return {"note": "no usable (non-circular) fold produced a result"}
        k = self.ks[1] if len(self.ks) > 1 else self.ks[0]
        scored = [f for f in usable if f.recovery_at_k.get(k) is not None]
        # Folds where the top-k covers half the fold or more are reported, but
        # kept out of the headline distribution: their recovery is arithmetic.
        informative = [f for f in scored
                       if (f.k_covers_fraction or 0.0) < 0.5]
        vals = [f.recovery_at_k[k] for f in informative]
        beat = [f.beats_similarity for f in informative
                if f.beats_similarity is not None]
        return {
            "n_usable_folds": len(usable),
            # Three counts, because they differ and the differences matter: a
            # fold with no active member has no recovery value, and a fold the
            # top-k mostly covers has one that is arithmetic rather than earned.
            "n_folds_without_actives": len(usable) - len(scored),
            "n_folds_where_k_covers_half_or_more": len(scored) - len(informative),
            "n_folds_in_this_distribution": len(informative),
            f"recovery_at_{k}_per_fold": [round(v, 4) for v in vals],
            f"recovery_at_{k}_median": round(float(np.median(vals)), 4) if vals else None,
            f"recovery_at_{k}_range": ([round(min(vals), 4), round(max(vals), 4)]
                                       if vals else None),
            "folds_beating_similarity_baseline": f"{sum(beat)}/{len(beat)}"
            if beat else None,
            "note": ("reported per fold on purpose: fold sizes differ by an order of "
                     "magnitude, so a single averaged number would imply a precision "
                     "this dataset does not have. Folds whose size is at or below "
                     f"k={k} are excluded from this distribution because recovery "
                     "there is arithmetic, not ranking quality -- see their "
                     "enrichment factors in the per-fold table"),
        }


# ---------------------------------------------------------------------------
def _fmt_ef(value: float | None) -> str:
    return "not estimable" if value is None else f"EF={value:.2f}"


def recovery_at_k(ranking: Sequence[int], actives: set[int], k: int) -> float | None:
    """Fraction of actives recovered in the top k of a ranking."""
    if not actives:
        return None
    top = set(ranking[:k])
    return round(len(top & actives) / len(actives), 4)


def enrichment_at_k(ranking: Sequence[int], actives: set[int], k: int,
                    n_total: int) -> float | None:
    """Recovery divided by the rate expected from a random ranking."""
    if not actives or not n_total or k <= 0:
        return None
    expected = min(k, n_total) / n_total * len(actives)
    if expected <= 0:
        return None
    got = len(set(ranking[:k]) & actives)
    return round(got / expected, 4)


def similarity_baseline(modality, train_entities: Sequence,
                        test_entities: Sequence) -> list[float | None]:
    """Score every test molecule by its similarity to the training set.

    The baseline that matters. On a scaffold-held-out split it is handicapped by
    construction, so a method that cannot beat it has not learned anything that
    transfers between series.
    """
    if hasattr(modality, "fingerprints"):
        from rdkit import DataStructs
        train_fps, _ = modality.fingerprints(train_entities)
        if not train_fps:
            return [None] * len(test_entities)
        out: list[float | None] = []
        test_fps, kept = modality.fingerprints(test_entities)
        scores = {kept[i]: max(DataStructs.BulkTanimotoSimilarity(fp, train_fps))
                  for i, fp in enumerate(test_fps)}
        for i in range(len(test_entities)):
            out.append(float(scores[i]) if i in scores else None)
        return out
    # Sequence modalities: fall back to the modality's own domain metric.
    out2: list[float | None] = []
    for ent in test_entities:
        res = modality.domain_distance(ent, train_entities)
        out2.append(res.distance)
    return out2


def _rank(scores: Sequence[float | None], descending: bool = True) -> list[int]:
    """Indices ordered best-first. Abstentions rank last, never at the top.

    An abstention is not a low score and must not be sorted as one, but it also
    cannot occupy a position a measurement earned. Placing them last, in input
    order, keeps the ranking deterministic.
    """
    answered = [(i, float(s)) for i, s in enumerate(scores) if s is not None]
    answered.sort(key=lambda t: (-t[1] if descending else t[1], t[0]))
    abstained = [i for i, s in enumerate(scores) if s is None]
    return [i for i, _ in answered] + abstained


def run(tpp,
        modality,
        entities: Sequence,
        activity: Sequence[float],
        scorer: Callable[[Sequence, Sequence, Sequence], tuple[list, Any]],
        ks: Sequence[int] = (5, 10, 25),
        active_threshold: float | None = None,
        min_fold_size: int = 10,
        circular_reference: dict[str, str] | None = None,
        split: str = "scaffold",
        in_domain_flags: Sequence[bool | None] | None = None,
        random_seed: int = 42) -> RediscoveryReport:
    """Run the benchmark.

    ``scorer(train_entities, train_activity, test_entities)`` returns
    ``(scores, info)`` where ``scores`` may contain None for abstentions and
    ``info`` may carry 'sigma' or 'intervals' for the calibration assessment. The
    scorer is injected rather than fixed, so the bench measures whatever model is
    plugged in instead of being coupled to one.

    A TPP that declares rediscovery validation unavailable is REFUSED. That is
    the point of the field: the pipeline still runs for such a profile, but it
    does not get to produce a benchmark number.
    """
    rep = RediscoveryReport(tpp=tpp.name, modality=modality.name, split=split,
                            ks=tuple(ks))
    rv = tpp.rediscovery_validation
    if not rv.available:
        rep.available = False
        rep.unavailable_reason = rv.reason
        rep.verdict = "UNAVAILABLE"
        rep.messages.append(
            f"TPP {tpp.name!r} declares rediscovery validation unavailable: "
            f"{rv.reason}")
        rep.messages.append(
            "No rediscovery number is produced for this profile. The pipeline's "
            "other stages -- gates, applicability domain, audit, triage, "
            "abstention, manifest -- still run and still report. What does not "
            "exist is a validation number, and quoting one from another profile's "
            "folds would be a claim this data cannot support.")
        if rv.notes:
            rep.messages.append(f"To change that: {rv.notes}")
        return rep

    act = np.asarray(activity, dtype=float)
    if len(act) != len(entities):
        raise ValueError("activity and entities differ in length")

    if active_threshold is None:
        # Top tertile of the measured distribution. Reported, never silent: a
        # recovery number means nothing without the definition of "active".
        active_threshold = float(np.nanpercentile(act, 66.7))
    rep.dataset = {
        "n_compounds": len(entities),
        "activity_median": round(float(np.nanmedian(act)), 3),
        "activity_range": [round(float(np.nanmin(act)), 3),
                           round(float(np.nanmax(act)), 3)],
        "active_threshold": round(float(active_threshold), 3),
        "active_threshold_basis": "top tertile of measured pActivity unless given",
        "n_active": int((act >= active_threshold).sum()),
    }

    # -- build folds ------------------------------------------------------
    if split == "scaffold":
        structures = [e.structure or "" for e in entities]
        sr = splits.scaffold_split(structures, min_fold_size=min_fold_size,
                                   circular_reference=circular_reference)
    elif split == "leave-one-analog-out":
        parents = [e.properties.get("parent") for e in entities]
        sr = splits.leave_one_analog_out(
            [e.identifier for e in entities],
            parents if all(p is not None for p in parents) else None)
    elif split == "random":
        sr = splits.random_split(len(entities), seed=random_seed)
    else:
        raise ValueError(f"unknown split {split!r}")
    rep.split_report = sr.as_dict()
    rep.messages.extend(sr.messages)

    if not sr.folds:
        rep.verdict = "NOT_RUN"
        rep.messages.append("no folds, so no benchmark ran")
        return rep

    # -- per fold ---------------------------------------------------------
    rng = np.random.default_rng(random_seed)
    for fold in sr.folds:
        train = [entities[i] for i in fold.train_idx]
        train_act = [float(act[i]) for i in fold.train_idx]
        test = [entities[i] for i in fold.test_idx]
        test_act = np.array([float(act[i]) for i in fold.test_idx])
        actives = {i for i, v in enumerate(test_act) if v >= active_threshold}

        fr = FoldResult(fold=fold.name, kind=fold.kind, circular=fold.circular,
                        circular_reason=fold.circular_reason,
                        n_test=fold.n_test, n_train=fold.n_train,
                        n_actives=len(actives))

        if not actives:
            fr.messages.append(
                f"no member of this fold reaches the active threshold "
                f"({active_threshold:.2f}), so recovery is undefined here. The fold "
                f"is reported with n and skipped, not counted as a zero.")
            (rep.circular_folds if fold.circular else rep.folds).append(fr)
            continue

        scores, info = scorer(train, train_act, test)
        scores = list(scores)
        if len(scores) != len(test):
            raise ValueError(f"scorer returned {len(scores)} scores for "
                             f"{len(test)} test molecules in fold {fold.name}")
        n_abstain = sum(1 for s in scores if s is None)
        fr.abstention_rate = round(n_abstain / len(test), 4)

        ranking = _rank(scores)
        base_sim = similarity_baseline(modality, train, test)
        sim_ranking = _rank(base_sim)

        for k in ks:
            kk = min(int(k), len(test))
            fr.recovery_at_k[int(k)] = recovery_at_k(ranking, actives, kk)
            fr.enrichment_at_k[int(k)] = enrichment_at_k(ranking, actives, kk, len(test))
            fr.baseline_similarity_at_k[int(k)] = recovery_at_k(sim_ranking, actives, kk)
            # Random baseline by expectation, not by one draw.
            fr.baseline_random_at_k[int(k)] = round(min(kk, len(test)) / len(test), 4)

        # A top-k that covers most of a fold recovers nearly everything whatever
        # the ranking is: taking 10 of 11 molecules finds 10/11 of the actives by
        # arithmetic. Small folds therefore produce flattering recovery numbers
        # that say nothing about ranking quality, and the enrichment factor --
        # which divides by what a random ranking would get -- is the only
        # meaningful figure for them. Flagged rather than suppressed, because the
        # fold is still worth reporting with its n.
        kref_cov = int(ks[1]) if len(ks) > 1 else int(ks[0])
        fr.k_covers_fraction = round(min(kref_cov, len(test)) / len(test), 3)
        if fr.k_covers_fraction >= 0.5:
            fr.messages.append(
                f"k={kref_cov} covers {100 * fr.k_covers_fraction:.0f}% of this "
                f"fold's {len(test)} molecules, so recovery@{kref_cov} is high by "
                f"arithmetic and is not evidence of ranking quality. Read the "
                f"enrichment factor "
                f"({_fmt_ef(fr.enrichment_at_k.get(kref_cov))}) instead.")

        kref = int(ks[1]) if len(ks) > 1 else int(ks[0])
        got, sim = fr.recovery_at_k.get(kref), fr.baseline_similarity_at_k.get(kref)
        if got is not None and sim is not None:
            fr.beats_similarity = bool(got > sim)
            if not fr.beats_similarity:
                fr.messages.append(
                    f"does not beat the similarity-to-training baseline at k={kref} "
                    f"({got:.2f} vs {sim:.2f}). On a held-out series that means the "
                    f"model adds nothing to 'looks like what I already know'.")

        if n_abstain == len(test):
            fr.messages.append(
                "the model abstained on every member of this fold. Held-out series "
                "are out of domain by construction, so this is the expected result "
                "for a strict domain gate -- and it is why the abstention rate is "
                "reported beside every recovery number.")
        else:
            cal = calibration.assess(
                measured=[v for i, v in enumerate(test_act) if scores[i] is not None],
                prediction=[s for s in scores if s is not None],
                sigma=(info or {}).get("sigma"),
                intervals=(info or {}).get("intervals"),
                n_total=len(test))
            cal.n_total = len(test)
            cal.n_answered = len(test) - n_abstain
            fr.calibration = cal.as_dict()

        (rep.circular_folds if fold.circular else rep.folds).append(fr)

    # -- in-domain / out-of-domain breakdown ------------------------------
    if in_domain_flags is not None and len(in_domain_flags) == len(entities):
        inside = [i for i, f in enumerate(in_domain_flags) if f is True]
        rep.in_domain_split = {
            "n_in_domain": len(inside),
            "n_out_of_domain": len(entities) - len(inside),
            "fraction_in_domain": round(len(inside) / len(entities), 4),
            "note": ("every result above is reported over whatever the model would "
                     "answer about; this is how much of the dataset that was"),
        }

    # -- verdict ----------------------------------------------------------
    usable = [f for f in rep.folds if f.recovery_at_k]
    # The verdict rests only on folds where the top-k does NOT cover most of the
    # fold. In a fold of 11 scored at k=10, recovery is arithmetic and would let
    # any method and any baseline tie at 1.0, which says nothing either way.
    informative_folds = [f for f in usable if (f.k_covers_fraction or 0.0) < 0.5]
    if not usable:
        rep.verdict = "NOT_RUN"
        rep.messages.append("no non-circular fold produced a usable result")
    elif not informative_folds:
        rep.verdict = "INCONCLUSIVE"
        rep.messages.append(
            f"all {len(usable)} scored fold(s) are small enough that the top-k "
            f"covers half or more of them, so recovery is arithmetic there and no "
            f"comparison against the baseline is informative. Lower k, or report "
            f"the enrichment factors instead.")
    else:
        beat = [f.beats_similarity for f in informative_folds
                if f.beats_similarity is not None]
        if beat and sum(beat) == len(beat):
            rep.verdict = "BEATS_BASELINE"
        elif beat and sum(beat) == 0:
            rep.verdict = "NO_BETTER_THAN_BASELINE"
            rep.messages.append(
                "no fold beats similarity-to-training. That is a real result and "
                "the honest headline: on held-out series this method does not "
                "improve on nearest-neighbour recall.")
        elif beat:
            rep.verdict = "MIXED"
            rep.messages.append(
                f"{sum(beat)} of {len(beat)} folds beat the similarity baseline. "
                f"Report the per-fold table; the mixed result is the finding.")
        else:
            rep.verdict = "INCONCLUSIVE"

        abst = [f.abstention_rate for f in usable if f.abstention_rate is not None]
        if abst and min(abst) > 0.5:
            rep.messages.append(
                f"every fold abstained on more than half its members (lowest "
                f"{100 * min(abst):.0f}%). The recovery numbers describe a minority "
                f"of each held-out series.")

    if rep.circular_folds:
        rep.messages.append(
            f"{len(rep.circular_folds)} fold(s) are reported separately as circular "
            f"and are excluded from the headline. A receptor structure was solved "
            f"with a member of those series, so a good score there may be structural "
            f"memorization rather than generalization.")
    if not rv.direction_label_required:
        rep.messages.append(
            "WHAT THIS MEASURES: rediscovery of OXTR BINDERS. The public labels "
            "aggregate pKi, pKd, pIC50 and pEC50, so mechanism is averaged away and "
            "no claim about agonist or antagonist direction follows from these "
            "numbers.")
    return rep
