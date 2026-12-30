"""Disulfide transfer to human HABP2 (Q14520).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 18 unambiguous intrachain annotations, 0 have publication
evidence, 6 use similarity and 12 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000148702, 253.8 nCPM. Use length 560 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "HABP2", (0.5 / (U * T), 1 / (U * T), 2 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=253.8 * U / 1_000_000, completion=(400 / 560) / T,
)
parts = folding.parts
start = folding.start
