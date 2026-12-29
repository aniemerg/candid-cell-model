"""Optional sinusoidal endothelial uptake into the shared LIPA route.

With a mildly oxidized tracer pulse, supply STAB1 sites in place of MSR1.
In a coexpression comparison include both occupied receptors in the tracer
balance and compare cumulative lysosomal delivery by each receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l11_msr1 import Scavenging, particle, ester
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StabilinUptake(Scavenging):
    source = (
        "R-HSA-2197770, PMID 21030611 liver sinusoidal endothelial cells "
        "and stabilin-expressing HEK cells, uptake of mildly oxidized LDL. "
        "Assume permissive endosomal sorting to lysosomal LIPA. Borrow "
        "MSR1 1/(U T) encounter and 0.5/T release and delivery rates "
        "as a matched-receptor comparison without assigning selectivity."
    )


class ParticleAccess(Component):
    source = "Assume exposure permits two unit receptor demands per T."
    outside: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(outside, capacity=ceiling * outside, grant=proportional)


free = cell.stock(cytosol, "surface_stab1", U)
bound = cell.stock(cytosol, "stab1_oxldl", U)
route = StabilinUptake(particle=particle, receptor=free, bound=bound, ester=ester)
parts: tuple[Component, ...] = (route, ParticleAccess(outside=particle))
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
