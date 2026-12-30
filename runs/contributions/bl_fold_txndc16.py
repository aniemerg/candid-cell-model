"""Disulfide transfer to human TXNDC16 (Q9P2K2).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 1 unambiguous intrachain annotations, 1 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 21359175.
Include 1 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_txndc16 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "TXNDC16", (1 / (U * T),), 0 / T, 0 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
