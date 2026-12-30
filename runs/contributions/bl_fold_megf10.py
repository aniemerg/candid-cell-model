"""Disulfide transfer to human MEGF10 (Q96KG7).

Reviewed UniProtKB 2026_04, preceding lumen-facing region.
Of 48 unambiguous intrachain annotations, 0 have publication
evidence, 45 use similarity and 3 use annotation rules.
The selected bonds are hypotheses.
Include 0 with publication evidence and 4 inferred steps.
Use the encounter limit with assumed rates and common PDIA1.
These states count exchanged equivalents, without specifying bond order.

HPA hepatocytes ENSG00000145794, 0.8 nCPM. Use length 1140 for the assumed translation delay.
"""

from cellmodel import T, U
from runs.er_oxidation import oxidation

folding = oxidation(
    "MEGF10", (1 / (U * T), 1 / (U * T), 1 / (U * T), 1 / (U * T)), 0.5 / T, 1 / T,
    baseline=0.8 * U / 1_000_000, completion=(400 / 1140) / T,
)
parts = folding.parts
start = folding.start
