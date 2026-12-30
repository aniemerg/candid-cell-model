"""Disulfide transfer to human FST (P19883).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 18 unambiguous intrachain annotations, 18 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 16198295, 17409095, 19644449, 28257634.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000134363, 88.5 nCPM. Use length 344 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "FST", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 1 / T,
    baseline=88.5 * U / 1_000_000, completion=(400 / 344) / T,
)
parts = folding.parts
start = folding.start
