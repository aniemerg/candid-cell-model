"""Disulfide transfer to human ADAMTSL2 (Q86TH1).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 3 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 3 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000197859, 1.7 nCPM. Use length 951 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "ADAMTSL2", (0.5 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=1.7 * U / 1_000_000, completion=(400 / 951) / T,
)
parts = folding.parts
start = folding.start
