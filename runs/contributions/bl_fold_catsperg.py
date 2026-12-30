"""Disulfide transfer to human CATSPERG (Q6ZRH7).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 9 unambiguous intrachain annotations, 0 have publication
evidence, 9 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000099338, 2.2 nCPM. Use length 1159 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CATSPERG", (1 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=2.2 * U / 1_000_000, completion=(400 / 1159) / T,
)
parts = folding.parts
start = folding.start
