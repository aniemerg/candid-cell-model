"""Disulfide transfer to human SORCS3 (Q9UPU3).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 6 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 6 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 3 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_sorcs3 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "SORCS3", (0.5 / (U * T), 1 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
