"""Disulfide transfer to human BACE2 (Q9Y5Z0).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 3 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 16305800.
Include 3 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000182240, 1.3 nCPM. Use length 518 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "BACE2", (1 / (U * T), 1 / (U * T), 1 / (U * T)), 0 / T, 0 / T,
    baseline=1.3 * U / 1_000_000, completion=(400 / 518) / T,
)
parts = folding.parts
start = folding.start
