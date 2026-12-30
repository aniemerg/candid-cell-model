"""Disulfide transfer to human PLA2G2C (Q5R387).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 4 unambiguous intrachain annotations, 0 have publication
evidence, 3 use similarity and 1 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000187980, 0.7 nCPM. Use length 149 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "PLA2G2C", (1 / (U * T),), 0 / T, 0 / T,
    baseline=0.7 * U / 1_000_000, completion=(400 / 149) / T,
)
parts = folding.parts
start = folding.start
