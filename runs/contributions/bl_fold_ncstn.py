"""Disulfide transfer to human NCSTN (Q92542).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 5 unambiguous intrachain annotations, 5 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 25043039, 25918421, 26280335, 26623517.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_ncstn import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "NCSTN", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0.25 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
