"""Disulfide transfer to human CATSPERD (Q86XM0).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 7 unambiguous intrachain annotations, 0 have publication
evidence, 7 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000174898, 0.2 nCPM. Use length 798 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CATSPERD", (0.5 / (U * T), 1 / (U * T), 1 / (U * T), 2 / (U * T)), 0.25 / T, 1 / T,
    baseline=0.2 * U / 1_000_000, completion=(400 / 798) / T,
)
parts = folding.parts
start = folding.start
