"""Disulfide transfer to human LCN12 (Q6JVE5).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 1 unambiguous intrachain annotations, 0 have publication
evidence, 1 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000184925, 14.7 nCPM. Use length 192 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "LCN12", (1 / (U * T),), 0 / T, 0 / T,
    baseline=14.7 * U / 1_000_000, completion=(400 / 192) / T,
)
parts = folding.parts
start = folding.start
