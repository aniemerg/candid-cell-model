"""Disulfide transfer to human SSC4D (Q8WTU2).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 12 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 12 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000146700, 4 nCPM. Use length 575 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "SSC4D", (1 / (U * T), 1 / (U * T), 2 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=4 * U / 1_000_000, completion=(400 / 575) / T,
)
parts = folding.parts
start = folding.start
