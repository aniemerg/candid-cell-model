"""Disulfide transfer to human THSD7A (Q9UPZ6).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 31 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 31 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000005108, 11.2 nCPM. Use length 1657 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "THSD7A", (0.5 / (U * T), 0.5 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 0.5 / T,
    baseline=11.2 * U / 1_000_000, completion=(400 / 1657) / T,
)
parts = folding.parts
start = folding.start
