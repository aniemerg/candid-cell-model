"""OPM-Q9UGJ0-Q13393. PMID 20231899 supports AMPK-dependent
PLD1 activation in muscle models. Transfer the assignment to
alpha1-beta1-gamma2 as an isoform comparison only. Alpha1 catalyzes,
gamma2 senses AMP. Compare phosphatidic acid production at matched
surface PLD1 and active trimer totals. Existing PLD1 turnover counts
both forms and the basal pool is shared across phosphorylation routes.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l09_pld1 import PLD1Activation, basal, marked, amp, atp_c, adp_c
from runs.contributions.l10_ampk import active


# Borrow 0.4/T at unit trimer and ATP and the gamma2 tenfold ceiling
# from the eEF2K input. No second PLD1 source or additional site.
parts: tuple[Component, ...] = (
    PLD1Activation(trimer=active, kinase=basal, marked=marked, signal=amp, boost=9,
                   atp=atp_c, adp=adp_c).named("ampk_a1b1g2_pld1"),
)
start: dict[Stock, Quantity] = {}
