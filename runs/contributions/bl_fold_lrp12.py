"""Disulfide transfer to human LRP12 (Q9Y561).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 18 unambiguous intrachain annotations, 0 have publication
evidence, 18 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000147650, 0.8 nCPM. Use length 859 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "LRP12", (0.5 / (U * T), 1 / (U * T)), 0.25 / T, 0.5 / T,
    baseline=0.8 * U / 1_000_000, completion=(400 / 859) / T,
)
parts = folding.parts
start = folding.start
