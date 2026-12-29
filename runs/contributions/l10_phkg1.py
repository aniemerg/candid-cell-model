"""In a muscle-like pulse preload b and the existing active PHKG1
holoenzyme sites without tau. More kinase opposes PP1, promoting
glycogen breakdown into PGM1 substrate. Use l05_ppp1r3e's low-AMP
subunit convention. One ATP per b subunit gives two per complete
dimer (Q16816). Conserve a+b and ATP+ADP, with phosphate released
on PP1 reversal. Ignore cooperativity of mixed dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_phkg1_tau import active
from runs.contributions.l05_ppp1r3e import form_a, form_b
from runs.contributions.l10_exchange import atp_c, adp_c


class MusclePhosphorylaseActivation(Component):
    source = (
        "Q16816 PMID 12825073. Borrow apparent ATP Km 0.20 mM at pH 8.2 "
        "from chicken skeletal kinase with rabbit substrate (PMID 4074775). "
        "Illustrative local 0.1 mM/U, buffered Mg. Assume dilute b "
        "and unit hazard per T at 1 U kinase and saturating ATP, "
        "matching PP1 reversal. Calcium included in active holoenzyme."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    km_atp = parameter(2 * U, within=(0.001, 1000))
    activate = cycle(
        rate=activity * kinase * resting * atp / (km_atp + atp),
        per_cycle=[move(1, resting, activated), move(1, atp, adp)], publish_extent=True,
    )


route = MusclePhosphorylaseActivation(kinase=active, resting=form_b, activated=form_a,
                                      atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
