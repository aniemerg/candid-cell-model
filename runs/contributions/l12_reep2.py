"""Optional ER engagement of a cortical microtubule cohort.

R03 Q9BRK0 rows 648538 (ER network organization, IMP), 648541
(cytoplasmic microtubule, IDA), 852680 (binding, IBA). Park et al.,
doi:10.1172/JCI40979 Supplemental Fig 5: REEP2 overexpression redistributed
ER along bundled microtubules. Borrow the association only. A limitation
on access to cortical tracks is a hypothesis, not a measured effect.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l08_kank1 import tethered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalERContact(Component):
    source = (
        "Assume ER-bound REEP2 encounters a segment of an already captured "
        "microtubule. One occupied track remains attached to KANK1, but "
        "cannot guide the generic vesicle cohort until release. No direct "
        "KANK1 binding or microtubule end specificity inferred. Count both "
        "accessible and ER-associated tracks in the cortical site balance."
    )
    tracks: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    # Match the 0.5/T KANK1 release hazard for ER departure and for
    # encounters at 1 U of REEP2. Limit simultaneous demands to 2/T.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(tracks, capacity=ceiling * tracks, grant=proportional)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    associate = cycle(rate=encounter * er * tracks,
                      per_cycle=[spend(1, er), spend(1, tracks), form(1, occupied)])
    separate = cycle(rate=release * occupied,
                     per_cycle=[spend(1, occupied), form(1, er), form(1, tracks)])


er = cell.stock(cytosol, "er_reep2_available", U)
occupied = cell.stock(cytosol, "reep2_engaged_kank1_tracks", U)
contact = CorticalERContact(tracks=tethered, er=er, occupied=occupied)
parts: tuple[Component, ...] = (contact,)
# Closed structural cohort. Supply er to explore extra REEP2 engagement
# without assigning an endogenous concentration to the reference cell.
start: dict[Stock, Quantity] = {er: 0 * U, occupied: 0 * U}
