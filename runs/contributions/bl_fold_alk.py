"""Disulfide transfer to human ALK (Q9UM73).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 6 unambiguous intrachain annotations, 6 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 34819673.
Include 4 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000171094, 0.6 nCPM. Use length 1620 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "ALK", (1 / (U * T), 1 / (U * T), 1 / (U * T), 2 / (U * T)), 0 / T, 0 / T,
    baseline=0.6 * U / 1_000_000, completion=(400 / 1620) / T,
)
parts = folding.parts
start = folding.start
