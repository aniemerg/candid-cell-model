"""Disulfide transfer to human MFAP3L (O75121).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 1 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 1 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000198948, 78.3 nCPM. Use length 409 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "MFAP3L", (1 / (U * T),), 0 / T, 0 / T,
    baseline=78.3 * U / 1_000_000, completion=(400 / 409) / T,
)
parts = folding.parts
start = folding.start
