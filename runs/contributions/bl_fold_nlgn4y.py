"""Disulfide transfer to human NLGN4Y (Q8NFZ3).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 3 unambiguous intrachain annotations, 0 have publication
evidence, 3 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 3 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000165246, 3.3 nCPM. Use length 816 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "NLGN4Y", (0.5 / (U * T), 1 / (U * T), 2 / (U * T)), 0 / T, 0 / T,
    baseline=3.3 * U / 1_000_000, completion=(400 / 816) / T,
)
parts = folding.parts
start = folding.start
