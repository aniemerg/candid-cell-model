"""Disulfide transfer to human GCGR (P47871).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 3 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 22908259, 28514451, 32193322, 38346960.
Include 3 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

Retain both glycan outcomes with their original production and exit.
"""

from cellmodel import T, U
from runs.contributions.bl_ost_gcgr import client
from runs.er_oxidation import oxidation

folding = oxidation(
    "GCGR", (1 / (U * T), 0.5 / (U * T), 0.25 / (U * T)), 0.5 / T, 1 / T,
    prior=client,
)
parts = folding.parts
start = folding.start
