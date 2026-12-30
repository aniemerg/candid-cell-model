"""Disulfide transfer to human MEP1B (Q16820).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 6 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 3 use annotation rules.
PMID 22988105.
Include 3 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_mep1b import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "MEP1B", (1 / (U * T), 1 / (U * T), 1 / (U * T)), 1 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
