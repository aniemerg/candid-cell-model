"""Disulfide transfer to human MSMB (P08118).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 4 unambiguous intrachain annotations, 4 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 20184897.
Include 4 with publication evidence and 0 inferred steps.
Use the bimolecular limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000263639, 2.6 nCPM. Use length 114 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "MSMB", (0.5 / (U * T), 1 / (U * T), 1 / (U * T), 2 / (U * T)), 0 / T, 0 / T,
    baseline=2.6 * U / 1_000_000, completion=(400 / 114) / T,
)
parts = folding.parts
start = folding.start
