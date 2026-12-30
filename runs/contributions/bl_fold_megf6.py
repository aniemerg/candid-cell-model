"""Disulfide transfer to human MEGF6 (O75095).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 72 unambiguous intrachain annotations, 0 have publication
evidence, 69 use similarity and 3 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000162591, 1.5 nCPM. Use length 1541 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "MEGF6", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 1 / T,
    baseline=1.5 * U / 1_000_000, completion=(400 / 1541) / T,
)
parts = folding.parts
start = folding.start
