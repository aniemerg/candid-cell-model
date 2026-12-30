"""Disulfide transfer to human NELL1 (Q92832).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 18 unambiguous intrachain annotations, 9 have publication
evidence, 0 use similarity and 9 use annotation rules.
PMID 32198364.
Include 1 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_nell1 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "NELL1", (0.5 / (U * T),), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
