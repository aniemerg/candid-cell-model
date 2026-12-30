"""Disulfide transfer to human SEMA6C (Q9H3T2).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 8 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 8 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000143434, 6.8 nCPM. Use length 930 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "SEMA6C", (0.5 / (U * T), 0.5 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=6.8 * U / 1_000_000, completion=(400 / 930) / T,
)
parts = folding.parts
start = folding.start
