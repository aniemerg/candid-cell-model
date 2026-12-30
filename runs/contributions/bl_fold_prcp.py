"""Disulfide transfer to human PRCP (P42785).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 4 unambiguous intrachain annotations, 4 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 20540760.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_prcp import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "PRCP", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0.25 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
