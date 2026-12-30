"""Disulfide transfer to human PGA4 (P0DJD7).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 3 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 7663352.
Include 3 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000229183, 0 nCPM. Use length 388 for the assumed translation delay.
Supply RNA to engage this conditional route.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "PGA4", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0 / T, 0 / T,
    baseline=0 * U / 1_000_000, completion=(400 / 388) / T,
)
parts = folding.parts
start = folding.start
