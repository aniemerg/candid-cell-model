"""Disulfide transfer to human SORCS2 (Q96PQ0).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 7 unambiguous intrachain annotations, 0 have publication
evidence, 1 use similarity and 6 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 1 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000184985, 9.9 nCPM. Use length 1159 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "SORCS2", (1 / (U * T),), 0.5 / T, 1 / T,
    baseline=9.9 * U / 1_000_000, completion=(400 / 1159) / T,
)
parts = folding.parts
start = folding.start
