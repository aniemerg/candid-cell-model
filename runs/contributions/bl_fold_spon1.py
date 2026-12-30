"""Disulfide transfer to human SPON1 (Q9HCB6).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 17 unambiguous intrachain annotations, 5 have publication
evidence, 0 use similarity and 12 use annotation rules.
PMID 18602404, 19020352, 21569239.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_spon1 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "SPON1", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
