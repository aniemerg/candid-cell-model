"""OmniPath O43741 to P13807. Compare gamma3 with gamma1
at matched beta2 and AMP. Both routes draw on the same alpha2
and beta2 assembly pools and feed glucose 6-P responsive GYS1.
One bound phosphate per modified synthase, one ATP charged.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_prkaa2_acc2 import active
from runs.contributions.l06_gamma1_gys1 import GammaOneBrake, complex_gys1, inhibited, amp, atp_c, adp_c


class MuscleGammaThreeBrake(GammaOneBrake):
    source = (
        "PMIDs 17038425, 15561936 and 22233421. Conditional "
        "muscle alpha2-beta2-gamma3 assignment, with beta2 as "
        "scaffold. Borrow 0.4/(U² T) kinase rate from gamma1 "
        "but omit direct AMP stimulation for gamma3 under the "
        "high ATP comparison in PMID 26542978. Keep l12_ampk_assembly "
        "supply. Liver totals cannot assign muscle stoichiometry."
    )


parts: tuple[Component, ...] = (
    MuscleGammaThreeBrake(trimer=active, kinase=complex_gys1, marked=inhibited,
                          atp=atp_c, adp=adp_c, signal=amp, boost=0),
)
start: dict[Stock, Quantity] = {}
