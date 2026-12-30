"""Disulfide transfer to human CNTNAP3B (Q96NU0).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 11 unambiguous intrachain annotations, 0 have publication
evidence, 11 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000154529, 9 nCPM. Use length 1288 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CNTNAP3B", (0.5 / (U * T),), 0.25 / T, 1 / T,
    baseline=9 * U / 1_000_000, completion=(400 / 1288) / T,
)
parts = folding.parts
start = folding.start
