"""
oxtr_design_bench -- a design-and-triage bench for oxytocin receptor ligands that
measures how far to trust itself at every stage.

The package is modality-agnostic and target-agnostic by construction. Nothing
about OXTR is hard-coded here: objectives, gates, counter-targets, control
ligands and receptor structures all come from a target product profile in
``tpps/`` and from ``oxtr_design_bench/data/``.
"""
from __future__ import annotations

__version__ = "0.1.0"

__all__ = ["__version__"]
