"""Disulfide transfer to human SORT1 (Q99523).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 8 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 5 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_sort1 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "SORT1", (1 / (U * T),), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
