"""Disulfide transfer to human ADM2 (Q7Z4H4).

Reviewed UniProtKB 2026_04, post-cleavage chain.
Of 1 unambiguous intrachain annotations, 1 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 32296767.
Include 1 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000128165, 1.3 nCPM. Use length 148 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "ADM2", (0.5 / (U * T),), 0.25 / T, 1 / T,
    baseline=1.3 * U / 1_000_000, completion=(400 / 148) / T,
)
parts = folding.parts
start = folding.start
