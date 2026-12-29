"""Alternative delivery of the generic MYO1A vesicle cohort, no cargo identity.

Q9NQX4 GO:0051650 IEA 706086, GO:0000146. PMC5491783, reconstituted
myosin Vc teams on bundled actin. Count assembled teams rather than
independent heads. Treat FHOD1-bundled ACTB as a proxy for accessible
parallel tracks in an optional comparison. The experiments do not
identify FHOD1 as the track organizer or establish shared cargo.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_fhod1 import bundled
from runs.contributions.l12_vesicles import dispersed, peripheral
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BundleDelivery(Component):
    source = (
        "Borrow MYO1A enhancement at 1 U each of ATP and bundles. Assume "
        "one pooled ATP budget per vesicle equivalent, like l08_dynein2. "
        "Assume rapid motor reuse, implicit phosphate, proportional access "
        "to one dispersed cohort per T. No fusion or membrane consumption."
    )
    teams: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(waiting, capacity=ceiling * waiting, grant=proportional)
    activity = parameter(0.6 / (U * U * U * T), nonnegative=True)
    carry = cycle(
        rate=activity * teams * tracks * waiting * atp,
        per_cycle=[move(1, waiting, delivered), move(1, atp, adp)], publish_extent=True,
    )


teams = cell.stock(cytosol, "myo5c_active_teams", U)
delivery = BundleDelivery(teams=teams, tracks=bundled, waiting=dispersed, delivered=peripheral,
                          atp=atp_c, adp=adp_c)
supply = synthesis(teams, 0.01 * U / T, source="Assume replacement at 1 U as for mobile kinesin-1.")
loss = degradation(teams, 0.01 / T, source="Borrow 100 T effective motor lifetime from l01_syne4.")
parts: tuple[Component, ...] = (delivery, supply, loss)
# Compare carry extent and MYO1A localize.total with FHOD1 capacity supplied.
# Both routes conserve dispersed + peripheral and converge on the same return.
start: dict[Stock, Quantity] = {teams: 1 * U}
