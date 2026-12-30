"""Optional absorptive surface pulse.

Supply active SVCT1 and external reduced ascorbate. Compare sodium pump
turnover and inside ascorbate at uptake zero. Each entry transfers two
sodium equivalents and one reduced vitamin equivalent between finite
pools. No oxidation or inferred change to other redox couples.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AscorbateEntry(Component):
    source = (
        "R03 Q9UHI7 743749-55, exclude inactive Q9UHI7-2 per 743702-3. "
        "PMID 10556483 human SVCT1 expressed in HRPE cells showed "
        "sigmoidal sodium dependence and 2 Na per ascorbate. Assume a "
        "Hill exponent of two, half response at the synthetic 3 U sodium "
        "bath, 1 U vitamin midpoint and 1/T maximal turnover. Restrict "
        "to initial uptake under favorable voltage and chemical gradients."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    uptake = cycle(
        rate=turnover * carrier * outside / (outside + 1 * U)
             * na_o * na_o / (na_o * na_o + 9 * U * U),
        per_cycle=[move(1, outside, inside), move(2, na_o, na_i)],
        publish_extent=True,
    )


carrier = cell.stock(cytosol, "surface_svct1", U)
outside = cell.stock(cytosol, "ascorbate_outside", U)
inside = cell.stock(cytosol, "ascorbate", U)
route = AscorbateEntry(carrier=carrier, outside=outside, inside=inside,
                       na_o=sodium_out, na_i=sodium_in)
supply = synthesis(carrier, 0 * U / T, source="Optional surface pulse without new delivery.")
loss = degradation(carrier, 0.1 / T, source="Illustrative 10 T active surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U, outside: 0 * U, inside: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l11_svct1_carrier_access"),
)
