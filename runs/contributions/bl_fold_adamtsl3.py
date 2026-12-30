"""Disulfide transfer to human ADAMTSL3 (P82987).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 12 unambiguous intrachain annotations, 0 have publication
evidence, 12 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000156218, 109 nCPM. Use length 1691 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "ADAMTSL3", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0 / T, 0 / T,
    baseline=109 * U / 1_000_000, completion=(400 / 1691) / T,
)
parts = folding.parts
start = folding.start
