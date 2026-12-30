"""Disulfide transfer to human GUCA2A (Q02747).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 12707255.
Include 3 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000197273, 0 nCPM. Use length 115 for the assumed translation delay.
Supply RNA to engage this conditional route.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "GUCA2A", (1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 1 / T,
    baseline=0 * U / 1_000_000, completion=(400 / 115) / T,
)
parts = folding.parts
start = folding.start
