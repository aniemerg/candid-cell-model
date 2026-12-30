"""Disulfide transfer to human CCN2 (P29279).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 11 unambiguous intrachain annotations, 0 have publication
evidence, 5 use similarity and 6 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000118523, 35.9 nCPM. Use length 349 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CCN2", (1 / (U * T), 1 / (U * T), 2 / (U * T), 2 / (U * T)), 0 / T, 0 / T,
    baseline=35.9 * U / 1_000_000, completion=(400 / 349) / T,
)
parts = folding.parts
start = folding.start
