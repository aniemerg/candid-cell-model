"""Disulfide transfer to human GRM8 (O00222).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 8 unambiguous intrachain annotations, 0 have publication
evidence, 8 use similarity and 0 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 2 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000179603, 19.5 nCPM. Use length 908 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "GRM8", (0.25 / (U * T), 0.25 / (U * T)), 0.25 / T, 1 / T,
    baseline=19.5 * U / 1_000_000, completion=(400 / 908) / T,
)
parts = folding.parts
start = folding.start
