"""Disulfide transfer to human ICAM5 (Q9UMF0).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 10 unambiguous intrachain annotations, 5 have publication
evidence, 0 use similarity and 5 use annotation rules.
PMID 18691975, 25004970.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_icam5 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "ICAM5", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 2 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
