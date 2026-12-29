"""Q99928 RHEA:29823. PMID 10462548 recombinant alpha5-beta3
receptors gave 26.9 pS for gamma3 and 23.8 pS for pi. Compare
chloride load and KCC2 turnover at limiting paired precursor. Assume
a 2:2:1 ring, no mixed pi/gamma3 occupancy and no protein renewal.
Count two pairs and one gamma3 per delivered channel plus two GABA
per open state. Both chloride pools are shared with the pi receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.contributions.l08_gabra5 import pair
from runs.contributions.l08_gabrp import PiAssembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaThree(Alpha3Channel):
    source = (
        "Borrow pi receptor kinetics and approximate the passage "
        "coefficient ratio by the conductance ratio. Hold voltage "
        "at zero and ignore differential rectification."
    )
    coefficient = parameter((26.9 / 23.8) / (U * T), nonnegative=True)
    enter = flow(source=Alpha3Channel.outside, target=Alpha3Channel.inside,
                 rate=coefficient * Alpha3Channel.opened * Alpha3Channel.outside, publish_total=True)
    exit = flow(source=Alpha3Channel.inside, target=Alpha3Channel.outside,
                rate=coefficient * Alpha3Channel.opened * Alpha3Channel.inside, publish_total=True)


gamma3 = cell.stock(cytosol, "er_gabrg3", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba533_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
parts: tuple[Component, ...] = (
    # Reuse the single accessory-chain port of the competing pi pathway.
    PiAssembly(pairs=pair, pi=gamma3, assembled=er).named("gaba533_assembly"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gaba533_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gaba533_delivery"),
    GammaThree(shut=closed, opened=opened, ligand=g.outside,
               inside=g.chloride_in, outside=g.chloride_out),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (gamma3, er, loaded, outbound, golgi, closed, opened)
}
