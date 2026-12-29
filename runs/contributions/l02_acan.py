"""R-HSA-2318623. Human recombinant G1 and link domains
(PMID 15590670) bind hyaluronan, with ten sugars effective in
competition. Reserve two such footprints per unit, ten disaccharides
total, assuming contiguous polymer and an adjacent site for HAPLN1.
This is a coarse occupancy estimate, not a minimum ternary length.
The first contact shields the whole footprint from STAB2 clearance.

Choose HA-first assembly and one link protein per aggrecan. Assume
1/(U T) capture per available footprint and per protein, 2 T binary
residence and 10 T link retention. Require link loss before dissociation.
Count ten repeats in each binary and ternary unit. HAPLN1 input is
extracellular cartilage protein, unrelated to total hepatocyte copies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_has1 import repeats
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AggrecanRetention(Component):
    source = __doc__
    ha: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    link: Stock = reads_amount(U)
    binary: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    unlink = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ha, capacity=limit * ha, grant=proportional)
    availability = share(binary, capacity=limit * binary, grant=proportional)
    bind = cycle(rate=capture * core * ha / 10,
                 per_cycle=[move(1, core, binary), spend(10, ha)], publish_extent=True)
    detach = cycle(rate=release * binary, per_cycle=[move(1, binary, core), form(10, ha)])
    stabilize = cycle(rate=capture * binary * link,
                      per_cycle=[move(1, binary, ternary), spend(1, link)], publish_extent=True)
    loosen = cycle(rate=unlink * ternary, per_cycle=[move(1, ternary, binary), form(1, link)])


acan, hapln1, bound, retained = states = tuple(
    cell.stock(cytosol, "matrix_" + label, U)
    for label in ("acan", "hapln1", "acan_ha", "acan_ha_hapln1")
)
route = AggrecanRetention(ha=repeats, core=acan, link=hapln1, binary=bound, ternary=retained)
# Aggrecan here and versican in l02_hapln1_vcan both draw on link protein.
parts: tuple[Component, ...] = (route, Access(pool=hapln1).named("matrix_hapln1_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
