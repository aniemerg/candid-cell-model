"""Disulfide transfer to human PLA2G15 (Q8NCC3).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 1 unambiguous intrachain annotations, 1 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 25727495.
Include 1 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_pla2g15 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "PLA2G15", (1 / (U * T),), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
