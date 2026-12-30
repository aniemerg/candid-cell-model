"""Disulfide transfer to human PSPN (O60542).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 0 have publication
evidence, 3 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000125650, 3.2 nCPM. Use length 156 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "PSPN", (0.5 / (U * T),), 0 / T, 0 / T,
    baseline=3.2 * U / 1_000_000, completion=(400 / 156) / T,
)
parts = folding.parts
start = folding.start
