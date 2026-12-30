"""Disulfide transfer to human ADGRL4 (Q9HBW9).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 8 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 8 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_adgrl4 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "ADGRL4", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
