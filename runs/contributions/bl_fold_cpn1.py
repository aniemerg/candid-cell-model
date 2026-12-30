"""Disulfide transfer to human CPN1 (P15169).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 2 unambiguous intrachain annotations, 2 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 17157876.
Include 2 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000120054, 50.8 nCPM. Use length 458 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CPN1", (1 / (U * T), 2 / (U * T)), 0.5 / T, 1 / T,
    baseline=50.8 * U / 1_000_000, completion=(400 / 458) / T,
)
parts = folding.parts
start = folding.start
