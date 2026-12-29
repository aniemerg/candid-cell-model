"""Assembled FIG4 returns early endosomal PI(3,5)P2 to PI3P.

At matched early PI3P and PIKfyve compare the early PI3P kept for SARA,
KIF16B and PI 3-kinase cycling with PI(3,5)P2 carried to late membranes
and PI5P made by MTMR2, with and without assembled PIKfyve-VAC14-FIG4.
Each event keeps one lipid backbone and releases one phosphate.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount
from runs.contributions.l09_fig4 import assembled, switch
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_early_mtmr2 import pair
from runs.contributions.l11_inpp4a import product


class EarlyFivePhosphatase(Component):
    source = (
        "R-HSA-1676174 Q92562 RHEA:32955 at the early endosome "
        "membrane. PMID 17556371 (measured, HEK293, COS and in vitro): "
        "Sac3 forms a stable ternary complex with ArPIKfyve and "
        "PIKfyve, prefers PtdIns(3,5)P2 in vitro, its knockdown raises "
        "PtdIns(3,5)P2 and expressed Sac3 sits on EEA1-positive early "
        "endosomes. PMID 18950639 ArPIKfyve scaffolds the triad. Use "
        "the l09_fig4 assembled 1:5:1 unit as the only active form "
        "with its shared hydrolysis parameter. Assume the complex "
        "samples early and late membranes alike, as l11_early_mtmr2 "
        "assumes for free PIKfyve. Assembly, supply and loss stay in "
        "l09_fig4. Dilute mass action. Other 5-phosphorylated lipids "
        "are left out. The catalyst is retained. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    remove = cycle(rate=switch.hydrolysis * enzyme * bis,
                   per_cycle=[move(1, bis, mono), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    EarlyFivePhosphatase(enzyme=assembled, bis=pair, mono=product,
                         pi=phosphate_c).named("l11_early_fig4_pi35p2"),
)
# No new stock. The early PI(3,5)P2 policy is published by its owner, l11_early_mtmr2.
start: dict[Stock, Quantity] = {}
