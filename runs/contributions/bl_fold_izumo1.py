"""Disulfide transfer to human IZUMO1 (Q8IYV9).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 5 unambiguous intrachain annotations, 5 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 27309808, 27309818.
Include 4 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000182264, 0 nCPM. Use length 350 for the assumed translation delay.
Supply RNA to engage this conditional route.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "IZUMO1", (0.25 / (U * T), 0.5 / (U * T), 1 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=0 * U / 1_000_000, completion=(400 / 350) / T,
)
parts = folding.parts
start = folding.start
