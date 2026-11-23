"""
Provenance: every number can name the run that produced it.

    manifest  record code, config, datasets, models, tools, seeds and outputs
    verify    recompute every hash and FAIL on disagreement
"""
from __future__ import annotations

from . import manifest, verify
from .manifest import MANIFEST_NAME, RunRecorder

__all__ = ["manifest", "verify", "MANIFEST_NAME", "RunRecorder"]
