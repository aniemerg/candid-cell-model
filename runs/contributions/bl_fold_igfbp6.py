"""Disulfide transfer to human IGFBP6 (P24592).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 8 unambiguous intrachain annotations, 8 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 10329650.
Include 4 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000167779, 0.9 nCPM. Use length 240 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "IGFBP6", (0.5 / (U * T), 1 / (U * T), 1 / (U * T), 2 / (U * T)), 0 / T, 0 / T,
    baseline=0.9 * U / 1_000_000, completion=(400 / 240) / T,
)
parts = folding.parts
start = folding.start
