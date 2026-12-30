"""Disulfide transfer to human MPZL2 (O60487).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 1 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 1 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_mpzl2 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "MPZL2", (0.5 / (U * T),), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
