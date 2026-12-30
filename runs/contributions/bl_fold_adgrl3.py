"""Disulfide transfer to human ADGRL3 (Q9HAR2).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 7 unambiguous intrachain annotations, 5 have publication
evidence, 0 use similarity and 2 use annotation rules.
PMID 26235030.
Include 4 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_adgrl3 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "ADGRL3", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
