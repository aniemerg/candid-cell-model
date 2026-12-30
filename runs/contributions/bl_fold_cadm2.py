"""Disulfide transfer to human CADM2 (Q8N3J6).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 3 unambiguous intrachain annotations, 0 have publication
evidence, 0 use similarity and 3 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 3 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000175161, 1.5 nCPM. Use length 435 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "CADM2", (1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.25 / T, 1 / T,
    baseline=1.5 * U / 1_000_000, completion=(400 / 435) / T,
)
parts = folding.parts
start = folding.start
