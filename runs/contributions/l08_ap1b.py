"""Polarized sorting branch for the existing ER-to-surface cargo pulse.

CPX-5050 Description, roster and GO:0110010 (ECO:0005547). PMC2195989
reports AP-1B-dependent basolateral distribution in LLC-PK1 kidney cells.
Borrow cargo selectivity from that context, not sigma-specific kinetics.
Treat the pooled Golgi as including the trans-Golgi sorting opportunity.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l11_copii import golgi
from runs.contributions.l11_cargo import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PolarizedSorting(Component):
    source = (
        "Assume one preassembled AP1B sigma1a tetramer and one coat equivalent "
        "per cargo U. Clathrin here excludes spindle-bound scaffolds. Pool "
        "uncoating, endosomal transit and delivery, returning both capacities. "
        "Count basolateral arrivals before pooling with the common surface."
    )
    donor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    # Unit pools initially match direct dispatch at 0.5/T. Limit total
    # Golgi departure to 1/T, including optional COPI retrieval.
    recognition = parameter(0.5 / (U * U * T), nonnegative=True)
    throughput = parameter(1 / T, nonnegative=True)
    delivery = parameter(0.8 / T, nonnegative=True)  # l11_copi transit estimate
    allocation = share(donor, capacity=throughput * donor, grant=proportional)
    sort = cycle(
        rate=recognition * donor * adaptor * lattice,
        per_cycle=[spend(1, donor), spend(1, adaptor), spend(1, lattice), form(1, loaded)],
        publish_extent=True,
    )
    deliver = cycle(
        rate=delivery * loaded,
        per_cycle=[spend(1, loaded), form(1, adaptor), form(1, lattice), form(1, exposed)],
        publish_extent=True,
    )


adaptor = cell.stock(cytosol, "ap1b_sigma1a", U)
lattice = cell.stock(cytosol, "golgi_clathrin_capacity", U)
loaded = cell.stock(cytosol, "basolateral_coated_cargo", U)
route = PolarizedSorting(donor=golgi, adaptor=adaptor, lattice=lattice, loaded=loaded, exposed=surface)
parts: tuple[Component, ...] = (route,)
# Closed coat cohorts over one short pulse. For a nonempty pulse, divide
# sort extent by total departures (sort, COPI packaging and direct dispatch).
start: dict[Stock, Quantity] = {adaptor: 1 * U, lattice: 1 * U, loaded: 0 * U}
