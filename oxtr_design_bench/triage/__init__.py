"""
Triage: rank what can be ranked, abstain on the rest, and never both.

No named molecule gets a number without an interval and a domain status. Out of
domain means abstain, not a wider interval. A flag is never a ranker. A
selectivity margin assembled from two runs is refused.
"""
from __future__ import annotations

from . import rank
from .rank import Prediction, TriageReport, TriageRow, selectivity_margin

__all__ = ["rank", "Prediction", "TriageReport", "TriageRow",
           "selectivity_margin"]
