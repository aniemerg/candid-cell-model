"""OmniPath P54619-O75385. PMID 21205641 supports AMPK-dependent
ULK1 phosphorylation in nutrient stress. Select the optional
LKB1-activated alpha2-beta2-gamma1 trimer. Gamma1 senses AMP and
alpha2 catalyzes transfer. Share the resting complex with mTOR
and other AMPK trimers. Keep the downstream autophosphorylation
and two-phosphate reset in l09_ulk.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_gamma1 import active, amp, atp_c, adp_c
from runs.contributions.l09_ulk import resting, pre_loop


class GammaOnePriming(AMPKInput):
    source = (
        "PMID 26542978 Fig 7 at 5 mM ATP. Borrow near-tenfold gamma1 "
        "activation ceiling and l05_gamma1 eEF2K scale 0.4/(U² T). "
        "Assume rapid exchange without appreciable sequestration. "
        "One effective mark per complex. No measured trimer preference."
    )


parts: tuple[Component, ...] = (
    GammaOnePriming(trimer=active, kinase=resting, marked=pre_loop, atp=atp_c,
                    adp=adp_c, signal=amp, boost=9).named("ampk_gamma1_ulk1"),
)
start: dict[Stock, Quantity] = {}
