"""CTDSPL supplies the same nuclear SMAD1 export cargo as CTDSP2.

OPM-O15194-Q15797. PMID 16882717 reports activity of human SCP3
in Xenopus, with endogenous human cell evidence strongest for SCP1
and SCP2. Extrapolate the C-terminal reaction only. Reuse nuclear
CTDSPL from RB1 turnover. No change in linker phosphorylation assumed.

At equal receptor input vary CTDSPL and compare CBP capture and
Ran-dependent recycling. One trimer returns one still-phosphorylated
SMAD1 and one SMAD4 immediately. The edited chain releases two Pi
and requires separate transport before BMPR1B can use it again.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l06_ctdspl import active
from runs.contributions.l07_ctdsp2 import SmadReset, heterotrimer, cargo, smad1_p, smad4, phosphate_c


class ScpThreeReset(SmadReset):
    source = "Borrow SCP2 0.5/(U T) single-chain reset for free mixed trimers."


parts: tuple[Component, ...] = (
    ScpThreeReset(enzyme=active, mixed=heterotrimer, reset=cargo, remaining=smad1_p,
                  partner=smad4, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}
