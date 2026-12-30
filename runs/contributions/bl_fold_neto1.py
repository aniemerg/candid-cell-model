"""Disulfide transfer to human NETO1 (Q8TDF5).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 7 unambiguous intrachain annotations, 0 have publication
evidence, 7 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000166342, 0.5 nCPM. Use length 533 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "NETO1", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.5 * U / 1_000_000, completion=(400 / 533) / T,
)
parts = folding.parts
start = folding.start
