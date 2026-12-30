"""Disulfide transfer to human SPINT1 (O43278).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 9 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 6 use annotation rules.
PMID 15713485.
Include 3 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_spint1 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "SPINT1", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
