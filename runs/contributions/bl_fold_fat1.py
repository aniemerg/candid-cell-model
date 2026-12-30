"""Disulfide transfer to human FAT1 (Q14517).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 16 unambiguous intrachain annotations, 0 have publication
evidence, 16 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_fat1 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "FAT1", (0.5 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
