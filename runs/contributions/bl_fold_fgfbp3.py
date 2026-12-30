"""Disulfide transfer to human FGFBP3 (Q8TAT2).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 0 have publication
evidence, 3 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 3 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000174721, 1.5 nCPM. Use length 258 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "FGFBP3", (1 / (U * T), 0.5 / (U * T), 0.25 / (U * T)), 0.5 / T, 1 / T,
    baseline=1.5 * U / 1_000_000, completion=(400 / 258) / T,
)
parts = folding.parts
start = folding.start
