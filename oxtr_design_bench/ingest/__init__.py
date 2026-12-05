"""
Ingestion: reshape real score files into the audit functions' signatures.

The audit functions are modality- and project-agnostic, taking plain mappings.
That is what makes them reusable, and it is why a project-specific reader has to
live somewhere. These adapters are that somewhere; none of them modifies an
audit function.
"""
from __future__ import annotations

from . import shortlist
from .shortlist import Shortlist, load

__all__ = ["shortlist", "Shortlist", "load"]
