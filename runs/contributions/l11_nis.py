"""Optional basolateral NIS pulse supplies iodide to CLN7 and Na to the pump."""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l08_ap1b import adaptor, lattice
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasolateralNis(Component):
    source = (
        "PMC9618391 polarized epithelia: AP-1-dependent NIS localization. "
        "Assume dilute tracer senses AP-1B and clathrin without reserving "
        "them. Borrow l08_ap1b recognition and assume a 4 T surface stay. "
        "Q92911 row 590983 IDA. Eskandari et al. thyroid NIS in Xenopus "
        "oocytes, PII S0021925818680354, and PMC5739519 support 2 Na:1 I "
        "over the generic GO equation. Assume inward sodium drive, low "
        "occupancy and SMCT1 illustrative 0.45/T uptake at 3 U outside "
        "sodium and unit transporter. Voltage unresolved."
    )
    adaptor: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    delivery = parameter(0.5 / (U * U * T), nonnegative=True)
    recycling = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    recruit = flow(source=mobile, target=surface, rate=delivery * adaptor * lattice * mobile)
    retrieve = flow(source=surface, target=mobile, rate=recycling * surface)
    activity = parameter(0.05 / (U * U * U * T), nonnegative=True)
    uptake = cycle(
        rate=activity * surface * na_o * na_o * outside,
        per_cycle=[move(2, na_o, na_i), move(1, outside, inside)], publish_extent=True,
    )


mobile = cell.stock(cytosol, "intracellular_slc5a5", U)
surface = cell.stock(cytosol, "basolateral_slc5a5", U)
outside = cell.stock(cytosol, "iodide_outside", U)
entry = BasolateralNis(
    adaptor=adaptor, lattice=lattice, mobile=mobile, surface=surface,
    na_o=sodium_out, na_i=sodium_in, outside=outside, inside=iodide,
)
supply = synthesis(mobile, 0 * U / T, source="Pulse of presynthesized NIS.")
loss = degradation(mobile, 0.05 / T, source="Assume 20 T retirement time while internal.")
parts: tuple[Component, ...] = (entry, supply, loss)
start: dict[Stock, Quantity] = {mobile: 0 * U, surface: 0 * U, outside: 0 * U}
