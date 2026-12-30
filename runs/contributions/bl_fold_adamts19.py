"""Disulfide transfer to human ADAMTS19 (Q8TE59).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 14 unambiguous intrachain annotations, 0 have publication
evidence, 14 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000145808, 0.1 nCPM. Use length 1213 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "ADAMTS19", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    baseline=0.1 * U / 1_000_000, completion=(400 / 1213) / T,
)
parts = folding.parts
start = folding.start
