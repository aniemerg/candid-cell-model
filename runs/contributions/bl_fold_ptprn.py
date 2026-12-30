"""Disulfide transfer to human PTPRN (Q16849).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 1 unambiguous intrachain annotations, 1 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 26836020.
Include 1 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_ptprn import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "PTPRN", (1 / (U * T),), 0.25 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
