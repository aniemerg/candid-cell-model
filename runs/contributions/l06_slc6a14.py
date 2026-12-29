"""Compare chloride partitions during the same finite SNAT1 glutamine pulse.

Both carriers supply existing QARS1. Sum outside, inside and tRNA-bound
glutamine. Chloride moves one per added uptake and sodium shares the pump
budget with SNAT1. Outside denotes the bath as in l10_nak.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions import l05_snat1 as gln, l10_nak as pump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeutralUptake(Component):
    source = (
        "Q9UN76 GO:0015374. doi:10.1021/acs.biochem.5c00118 reversal "
        "potentials support substrate-dependent coupling. Use the neutral "
        "3 Na, 1 Cl mode for glutamine. Approximate early inward transport "
        "with permissive membrane potential. Assume independent Na sites "
        "and synthetic half-occupancy at 1 U each ion and 0.3 U glutamine "
        "(borrow the SNAT1 substrate scale for comparison only)."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    cl_out: Stock = reads_amount(U)
    cl_in: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(outside, capacity=ceiling * outside, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    uptake = cycle(
        rate=turnover * carrier * outside / (outside + 0.3 * U)
        * cl_out / (cl_out + 1 * U) * na_out / (na_out + 1 * U)
        * na_out / (na_out + 1 * U) * na_out / (na_out + 1 * U),
        per_cycle=[move(1, outside, inside), move(3, na_out, na_in), move(1, cl_out, cl_in)],
        publish_extent=True,
    )


carrier = cell.stock(cytosol, "surface_slc6a14", U)
chloride_out = cell.stock(cytosol, "chloride_outside", U)
chloride_in = cell.stock(cytosol, "chloride", U)
transport = NeutralUptake(
    carrier=carrier, outside=gln.outside, inside=gln.glutamine,
    na_out=pump.sodium_out, na_in=pump.sodium_in, cl_out=chloride_out, cl_in=chloride_in,
)
parts: tuple[Component, ...] = (
    transport,
    synthesis(carrier, 0.1 * U / T, source="Illustrative surface delivery as for SNAT1."),
    degradation(carrier, 0.1 / T, source="Assume same residence as SNAT1."),
    pump.IonAccess(ion=chloride_out).named("access_chloride_outside"),
    pump.IonAccess(ion=chloride_in).named("access_chloride"),
)
# Synthetic high external chloride stock and initially balanced surface supply.
start: dict[Stock, Quantity] = {carrier: 1 * U, chloride_out: 3 * U, chloride_in: 1 * U}
