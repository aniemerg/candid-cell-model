"""Disulfide transfer to human TMEM81 (Q6P7N7).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 1 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 1 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000174529, 1.3 nCPM. Use length 255 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "TMEM81", (0.5 / (U * T),), 0.25 / T, 1 / T,
    baseline=1.3 * U / 1_000_000, completion=(400 / 255) / T,
)
parts = folding.parts
start = folding.start
