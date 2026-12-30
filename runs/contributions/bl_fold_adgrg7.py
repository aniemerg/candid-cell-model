"""Disulfide transfer to human ADGRG7 (Q96K78).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 2 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 2 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000144820, 76.3 nCPM. Use length 797 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "ADGRG7", (1 / (U * T), 0.5 / (U * T)), 0.25 / T, 1 / T,
    baseline=76.3 * U / 1_000_000, completion=(400 / 797) / T,
)
parts = folding.parts
start = folding.start
