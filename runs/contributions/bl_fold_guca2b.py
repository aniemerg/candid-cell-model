"""Disulfide transfer to human GUCA2B (Q16661).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 2 unambiguous intrachain annotations, 0 have publication
evidence, 1 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000044012, 2.3 nCPM. Use length 112 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "GUCA2B", (0.5 / (U * T), 1 / (U * T)), 0.25 / T, 0.5 / T,
    baseline=2.3 * U / 1_000_000, completion=(400 / 112) / T,
)
parts = folding.parts
start = folding.start
