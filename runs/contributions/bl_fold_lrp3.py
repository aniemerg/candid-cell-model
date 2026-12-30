"""Disulfide transfer to human LRP3 (O75074).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 15 unambiguous intrachain annotations, 0 have publication
evidence, 15 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_lrp3 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "LRP3", (0.5 / (U * T), 0.5 / (U * T)), 0.25 / T, 0.5 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
