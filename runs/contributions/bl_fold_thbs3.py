"""Disulfide transfer to human THBS3 (P49746).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 21 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 21 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000169231, 7.1 nCPM. Use length 956 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "THBS3", (1 / (U * T),), 0 / T, 0 / T,
    baseline=7.1 * U / 1_000_000, completion=(400 / 956) / T,
)
parts = folding.parts
start = folding.start
