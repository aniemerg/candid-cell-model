"""R-HSA-9929535. Nuclear cyclin A2-CDK1 primes WEE1 before cyclin B1 can.

Supply WEE1 with Tyr15-inhibited cyclin B1-CDK1 and compare WEE1
disposal in l06_wee1_turnover and the active cyclin B1-CDK1 left for
RNMT with and without nuclear cyclin A2-CDK1. WEE1 holds cyclin B1-CDK1
inactive, so the cyclin B1 route there cannot start its own priming.
Cyclin A2-CDK1 supplies the first mark. WEE1 can inhibit it in turn in
l10_cdc25a_ccna, where CDC25A restores it. PLK1 then adds the second
mark and SCF-BTRC removes WEE1. Each mark uses one ATP and the kinase
is retained. No new stock. The primed form keeps its catalytic activity
until capture, as l06_wee1_turnover assumes. Implemented and
parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l06_wee1 import active as wee1, adp_c, atp_c
from runs.contributions.l06_wee1_turnover import DegronTransfer, primed
from runs.contributions.l11_ccna_export import nuclear as ccna_cdk1


class CyclinAStarterMark(DegronTransfer):
    source = (
        "Reactome R-HSA-9929535, P30291 with P20248 and P06493. "
        "Deibler and Kirschner 2010 Mol Cell 37:753 (PMID 20347419), "
        "human somatic cell extract: cyclin A promotes WEE1 "
        "phosphorylation, which weakens the WEE1 negative feedback and "
        "primes mitotic entry through cyclin B. Pagliuca et al. 2011 "
        "(PMID 21816347): WEE1 is a key cyclin A substrate. Neither "
        "gives a site-resolved rate. "
        "Borrowed: the l06_wee1_turnover unit-input 1/T ATP transfer, "
        "so the two cyclins are equivalent per unit amount. "
        "Assumed: the cyclin A mark is the same Ser123 degron priming "
        "that cyclin B1-CDK1 makes (PMID 15070733). A direct loss of "
        "WEE1 catalytic activity on marking is not represented."
    )


parts: tuple[Component, ...] = (
    CyclinAStarterMark(enzyme=ccna_cdk1, competent=wee1, inhibited=primed, donor=atp_c,
                       spent=adp_c).named("l10_ccna2_cdk1_wee1_s123"),
)
start: dict[Stock, Quantity] = {}
