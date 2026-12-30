"""Disulfide transfer to human PRSS57 (Q6UWY2).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 4 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 4 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000185198, 0.1 nCPM. Use length 283 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "PRSS57", (1 / (U * T),), 0.25 / T, 2 / T,
    baseline=0.1 * U / 1_000_000, completion=(400 / 283) / T,
)
parts = folding.parts
start = folding.start
