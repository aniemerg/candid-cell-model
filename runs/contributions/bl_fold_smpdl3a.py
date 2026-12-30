"""Disulfide transfer to human SMPDL3A (Q92484).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 2 have publication
evidence, 0 use similarity and 1 use annotation rules.
PMID 26783088.
Include 2 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_smpdl3a import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "SMPDL3A", (0.5 / (U * T), 0.5 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
