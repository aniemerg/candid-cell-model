"""Disulfide transfer to human PLBD2 (Q8NHP8).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 2 unambiguous intrachain annotations, 0 have publication
evidence, 2 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_plbd2 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "PLBD2", (0.5 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
