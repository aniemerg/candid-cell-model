"""Disulfide transfer to human WIF1 (Q9Y5W5).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 15 unambiguous intrachain annotations, 1 have publication
evidence, 14 use similarity and 0 use annotation rules.
PMID 16476441.
Include 1 with publication evidence and 3 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000156076, 0 nCPM. Use length 379 for the assumed translation delay.
Supply RNA to engage this conditional route.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "WIF1", (1 / (U * T), 2 / (U * T), 1 / (U * T), 0.5 / (U * T)), 0.5 / T, 1 / T,
    baseline=0 * U / 1_000_000, completion=(400 / 379) / T,
)
parts = folding.parts
start = folding.start
