"""Disulfide transfer to human ITIH2 (P19823).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 2 unambiguous intrachain annotations, 2 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 9425062.
Include 2 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_itih2 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "ITIH2", (1 / (U * T), 1 / (U * T)), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
