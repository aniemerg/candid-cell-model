"""Disulfide transfer to human CELSR3 (Q9NYQ7).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 29 unambiguous intrachain annotations, 0 have publication
evidence, 27 use similarity and 2 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000008300, 0.4 nCPM. Use length 3312 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CELSR3", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    baseline=0.4 * U / 1_000_000, completion=(400 / 3312) / T,
)
parts = folding.parts
start = folding.start
