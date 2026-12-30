"""Disulfide transfer to human TFF3 (Q07654).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 3 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 3 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000160180, 2.4 nCPM. Use length 80 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "TFF3", (1 / (U * T), 1 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    baseline=2.4 * U / 1_000_000, completion=(400 / 80) / T,
)
parts = folding.parts
start = folding.start
