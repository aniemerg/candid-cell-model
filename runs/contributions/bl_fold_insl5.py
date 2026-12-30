"""Disulfide transfer to human INSL5 (Q9Y5Q6).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 1 unambiguous intrachain annotations, 1 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 18576448.
Include 1 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000172410, 0 nCPM. Use length 135 for the assumed translation delay.
Supply RNA to engage this conditional route.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "INSL5", (1 / (U * T),), 0 / T, 0 / T,
    baseline=0 * U / 1_000_000, completion=(400 / 135) / T,
)
parts = folding.parts
start = folding.start
