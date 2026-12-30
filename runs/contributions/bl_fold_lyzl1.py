"""Disulfide transfer to human LYZL1 (Q6UWQ5).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 4 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 4 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000120563, 0.4 nCPM. Use length 148 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "LYZL1", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    baseline=0.4 * U / 1_000_000, completion=(400 / 148) / T,
)
parts = folding.parts
start = folding.start
