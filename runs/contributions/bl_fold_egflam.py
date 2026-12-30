"""Disulfide transfer to human EGFLAM (Q63HQ2).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 11 unambiguous intrachain annotations, 0 have publication
evidence, 11 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000164318, 0.2 nCPM. Use length 1017 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "EGFLAM", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 1 / T,
    baseline=0.2 * U / 1_000_000, completion=(400 / 1017) / T,
)
parts = folding.parts
start = folding.start
