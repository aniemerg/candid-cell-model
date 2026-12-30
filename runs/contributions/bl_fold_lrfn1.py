"""Disulfide transfer to human LRFN1 (Q9P244).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 1 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 1 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_lrfn1 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "LRFN1", (1 / (U * T),), 1 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
