"""Disulfide transfer to human CST1 (P01037).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 2 unambiguous intrachain annotations, 2 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 20189825.
Include 2 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000170373, 0.2 nCPM. Use length 141 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CST1", (1 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    baseline=0.2 * U / 1_000_000, completion=(400 / 141) / T,
)
parts = folding.parts
start = folding.start
