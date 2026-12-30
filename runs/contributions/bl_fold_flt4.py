"""Disulfide transfer to human FLT4 (P35916).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 7 unambiguous intrachain annotations, 4 have publication
evidence, 0 use similarity and 3 use annotation rules.
PMID 23878260.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_flt4 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "FLT4", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
