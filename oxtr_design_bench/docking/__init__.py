"""
Docking: external tools, dispatched by config, honest when absent.

    fetch_receptor       public structures fetched at runtime, never vendored
    predict_binding_box  derive a box and state how much to trust it
    runners              the backend registry; 'none' reports "not run"

Docking stays external. If a tool is missing the output says which checks did
not run; no score is ever fabricated or substituted from another backend.
"""
from __future__ import annotations

from . import fetch_receptor, predict_binding_box, runners

__all__ = ["fetch_receptor", "predict_binding_box", "runners"]
