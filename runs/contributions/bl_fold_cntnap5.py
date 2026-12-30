"""Disulfide transfer to human CNTNAP5 (Q8WYK1).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 11 unambiguous intrachain annotations, 0 have publication
evidence, 11 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000155052, 0.6 nCPM. Use length 1306 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CNTNAP5", (0.5 / (U * T), 1 / (U * T), 1 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.6 * U / 1_000_000, completion=(400 / 1306) / T,
)
parts = folding.parts
start = folding.start
