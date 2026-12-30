"""Disulfide transfer to human TMEFF2 (Q9UIK5).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 9 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 9 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000144339, 1 nCPM. Use length 374 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "TMEFF2", (0.5 / (U * T), 1 / (U * T), 1 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=1 * U / 1_000_000, completion=(400 / 374) / T,
)
parts = folding.parts
start = folding.start
