"""Disulfide transfer to human ERO1A (Q96HE7).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 4 unambiguous intrachain annotations, 4 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 20834232.
Include 4 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_ero1a import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "ERO1A", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
