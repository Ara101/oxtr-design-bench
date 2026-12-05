"""
Triage: rank what the evidence can rank, abstain on the rest, and never both.

    evidence  the evidence-tiered procedure: desirability + Pareto + stability
    rank      the earlier interval/domain-gated ranker it builds on
    legacy    the fixed-weight composite being replaced, kept only so the
              before/after comparison can be measured rather than asserted

Tier C evidence -- out-of-domain, unvalidated or non-reproducible -- gates and
flags, and never carries a weight. The TPP loader enforces that.
"""
from __future__ import annotations

from . import evidence, legacy, rank
from .rank import Prediction, TriageReport, TriageRow, selectivity_margin

__all__ = ["evidence", "legacy", "rank", "Prediction", "TriageReport",
           "TriageRow", "selectivity_margin"]
