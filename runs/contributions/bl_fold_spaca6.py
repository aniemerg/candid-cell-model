"""Disulfide transfer to human SPACA6 (W5XKT8).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 6 unambiguous intrachain annotations, 6 have publication
evidence, 0 use similarity and 0 use annotation rules.
PMID 36115925.
Include 3 with publication evidence and 0 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000182310, 0.2 nCPM. Use length 324 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "SPACA6", (0.5 / (U * T), 0.5 / (U * T), 0.5 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.2 * U / 1_000_000, completion=(400 / 324) / T,
)
parts = folding.parts
start = folding.start
