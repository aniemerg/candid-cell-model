"""Disulfide transfer to human METRN (Q9UJH8).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 5 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 5 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000103260, 48.7 nCPM. Use length 293 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "METRN", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0.5 / T, 0.5 / T,
    baseline=48.7 * U / 1_000_000, completion=(400 / 293) / T,
)
parts = folding.parts
start = folding.start
