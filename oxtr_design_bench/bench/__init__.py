"""
The benchmark: hold out whole series, and report what cannot be measured.

    splits        scaffold-held-out folds, with the circular series marked
    rediscovery   would the method have found a series it had not seen?
    calibration   does a 90% interval cover 90% of measured values?

Success here is honest reporting, not a high recovery number. A negative result
with calibrated uncertainty and a stated abstention rate is a valid headline.
"""
from __future__ import annotations

from . import calibration, rediscovery, splits

__all__ = ["calibration", "rediscovery", "splits"]
