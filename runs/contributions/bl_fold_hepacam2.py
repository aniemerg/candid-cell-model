"""Disulfide transfer to human HEPACAM2 (A8MVW5).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 2 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 2 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000188175, 0.1 nCPM. Use length 462 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "HEPACAM2", (0.5 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    baseline=0.1 * U / 1_000_000, completion=(400 / 462) / T,
)
parts = folding.parts
start = folding.start
