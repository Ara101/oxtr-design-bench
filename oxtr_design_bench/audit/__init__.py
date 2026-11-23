"""
The audit: five checks that each catch a way a modelling result can be
confidently wrong, plus the size-confound utility that gates consensus claims.

    alignment        is the search box on the pocket, in BOTH states?
    controls         do known ligands behave, and are they allowed to say so?
    replicates       is the effect bigger than the method's own noise?
    null_models      how big an "effect" appears with no cause at all?
    applicability    is the model allowed to speak about this molecule?
    receptor_checks  has the receptor file quietly stopped being the target?
    size_confound    do two methods agree, or do both just read molecular size?

Every check returns a verdict of PASS, WARN, FAIL or NOT_RUN. NOT_RUN is a
first-class outcome: a check that could not run has not passed, and the report
says which ones did not rather than omitting them.
"""
from __future__ import annotations

from . import (alignment, applicability, controls, null_models, receptor_checks,
               replicates, size_confound)

__all__ = ["alignment", "applicability", "controls", "null_models",
           "receptor_checks", "replicates", "size_confound"]
