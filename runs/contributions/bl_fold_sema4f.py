"""Disulfide transfer to human SEMA4F (O95754).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 7 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 7 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 3 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000135622, 0.6 nCPM. Use length 770 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "SEMA4F", (1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 1 / T,
    baseline=0.6 * U / 1_000_000, completion=(400 / 770) / T,
)
parts = folding.parts
start = folding.start
