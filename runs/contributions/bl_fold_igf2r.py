"""Disulfide transfer to human IGF2R (P11717).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 59 unambiguous intrachain annotations, 17 have publication
evidence, 0 use similarity and 42 use annotation rules.
PMID 18046459.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_igf2r import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "IGF2R", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
