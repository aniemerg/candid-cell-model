"""Disulfide transfer to human OIT3 (Q8WWZ8).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 8 unambiguous intrachain annotations, 0 have publication
evidence, 3 use similarity and 5 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_oit3 import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "OIT3", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
