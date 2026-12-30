"""Disulfide transfer to human EGFL7 (Q9UHF1).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 9 unambiguous intrachain annotations, 0 have publication
evidence, 9 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000172889, 15.3 nCPM. Use length 273 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "EGFL7", (0.25 / (U * T), 0.5 / (U * T), 1 / (U * T), 2 / (U * T)), 0 / T, 0 / T,
    baseline=15.3 * U / 1_000_000, completion=(400 / 273) / T,
)
parts = folding.parts
start = folding.start
