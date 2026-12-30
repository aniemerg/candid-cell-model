"""Disulfide transfer to human CDNF (Q49AH0).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 19258449.
Include 3 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000185267, 13.9 nCPM. Use length 187 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CDNF", (1 / (U * T), 1 / (U * T), 1 / (U * T)), 0 / T, 0 / T,
    baseline=13.9 * U / 1_000_000, completion=(400 / 187) / T,
)
parts = folding.parts
start = folding.start
