"""OmniPath P54619 to P13807. At equal alpha2 and beta2
input vary gamma1 supply. Compare extension through basal
GYG1-GYS1 and glucose 6-P responsive phosphorylated complexes.
Retain one synthase complex and spend one ATP per mark.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_gamma1 import active, amp, atp_c, adp_c
from runs.contributions.l10_ampk import complex_gys1, inhibited


class GammaOneBrake(AMPKInput):
    source = (
        "PMID 22233421 AMPK on recombinant GYS1, PMID 17038425 "
        "human muscle alpha2-beta2-gamma1. Gamma1 is regulatory, "
        "alpha2 catalytic. Conditional trimer assignment. Retain "
        "l10_ampk 0.4/(U² T) basal and l05_gamma1 tenfold AMP "
        "ceiling with shared upstream activation and loss."
    )


parts: tuple[Component, ...] = (
    GammaOneBrake(trimer=active, kinase=complex_gys1, marked=inhibited,
                  atp=atp_c, adp=adp_c, signal=amp, boost=9),
)
start: dict[Stock, Quantity] = {}
