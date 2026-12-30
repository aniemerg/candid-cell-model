"""Disulfide transfer to human MATN2 (O00339).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 30 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 30 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000132561, 18.5 nCPM. Use length 956 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.contributions.l09_turnover import shared_draws
from runs.er_oxidation import oxidation

folding = oxidation(
    "MATN2", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=18.5 * U / 1_000_000, completion=(400 / 956) / T,
)
parts = folding.parts
start = folding.start

parts = (*parts, *shared_draws(folding.endpoints[0]))
