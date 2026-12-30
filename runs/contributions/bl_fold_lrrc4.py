"""Disulfide transfer to human LRRC4 (Q9HBW1).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 5 unambiguous intrachain annotations, 5 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 21946559.
Include 3 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000128594, 0.1 nCPM. Use length 653 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "LRRC4", (1 / (U * T), 2 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.1 * U / 1_000_000, completion=(400 / 653) / T,
)
parts = folding.parts
start = folding.start
