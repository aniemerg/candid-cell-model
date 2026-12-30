"""Disulfide transfer to human IGSF9 (Q9P2J2).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 5 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 5 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000085552, 29.6 nCPM. Use length 1179 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "IGSF9", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=29.6 * U / 1_000_000, completion=(400 / 1179) / T,
)
parts = folding.parts
start = folding.start
