"""Disulfide transfer to human MATN4 (O95460).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 12 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 12 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000124159, 0.2 nCPM. Use length 622 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.contributions.l09_turnover import shared_draws
from runs.er_oxidation import oxidation

folding = oxidation(
    "MATN4", (0.25 / (U * T), 0.5 / (U * T), 1 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.2 * U / 1_000_000, completion=(400 / 622) / T,
)
parts = folding.parts
start = folding.start

parts = (*parts, *shared_draws(folding.endpoints[0]))
