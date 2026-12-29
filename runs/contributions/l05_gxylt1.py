"""R03 Q4G148 GO:0140563 and Sethi et al. PMID 19940119 support
first xylose addition to EGF O-glucose. Supply the very same
intermediate to XXYLT1 as GXYLT2. Retain l12_gxylt2's effective
secretory donor pool and low-occupancy scale of 1 U/T at unit stocks.
Match the isoform coefficients absent client-specific evidence. Limit
the two requests together to two acceptor turnovers per T. One client
site and one xylose move per transfer, with one UDP returned."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l03_dystroglycan import xylose, udp
from runs.contributions.l12_gxylt2 import glucose, single


class GXYLT1Transfer(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(glucose, capacity=ceiling * glucose, grant=proportional)
    transfer = cycle(
        rate=activity * active * glucose * donor,
        per_cycle=[spend(1, glucose), spend(1, donor), form(1, single), form(1, udp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "luminal_active_gxylt1", U)
reaction = GXYLT1Transfer(
    active=active,
    glucose=glucose,
    single=single,
    donor=xylose,
    udp=udp,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
}
