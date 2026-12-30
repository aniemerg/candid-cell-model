"""Disulfide transfer to human CRB2 (Q5IJ48).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 48 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 48 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000148204, 0.1 nCPM. Use length 1285 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CRB2", (0.25 / (U * T), 0.5 / (U * T), 1 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.1 * U / 1_000_000, completion=(400 / 1285) / T,
)
parts = folding.parts
start = folding.start
