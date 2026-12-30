"""Disulfide transfer to human SFTPB (P07988).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 9 unambiguous intrachain annotations, 3 have publication
evidence, 0 use similarity and 6 use annotation rules.
PMID 1568474.
Include 3 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000168878, 0 nCPM. Use length 381 for the assumed translation delay.
Supply RNA to engage this conditional route.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "SFTPB", (0.5 / (U * T), 1 / (U * T), 0.5 / (U * T)), 0.25 / T, 1 / T,
    baseline=0 * U / 1_000_000, completion=(400 / 381) / T,
)
parts = folding.parts
start = folding.start
