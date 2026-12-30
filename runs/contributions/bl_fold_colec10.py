"""Disulfide transfer to human COLEC10 (Q9Y6Z7).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 2 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 2 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000184374, 0.3 nCPM. Use length 277 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "COLEC10", (0.5 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.3 * U / 1_000_000, completion=(400 / 277) / T,
)
parts = folding.parts
start = folding.start
