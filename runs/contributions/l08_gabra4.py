"""P48169 RHEA:29823. Human recombinant alpha4-beta3-gamma2
PMID 35355020, PDB 7QNA, beta-beta-gamma-beta-alpha arrangement.
Use the one beta3+/alpha4- GABA pocket. Consider GABA alone with no
external histamine. Compare delivery of both alpha4 populations and
alpha1-beta3-gamma2 at matched beta3, delta and gamma2 as alpha4
varies. Count three beta3, one alpha4, one gamma2 in all pentamer
states and one GABA in each opening. Follow KCC2 after chloride entry.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_gabaa as gaba, l11_copii as coat
from runs.contributions.l08_gabrd import DeltaReceptor, alpha
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaFourGamma(DeltaReceptor):
    source = (
        "Use the delta port for the single gamma2 chain instead. "
        "Borrow 1 T assembly at one complete set, single-site "
        "activation 1/(U T), closure 1/T and symmetric chloride "
        "permeability 1/(U T) during a short assembly pulse."
    )


ring, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba_4333g_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
route = AlphaFourGamma(alpha=alpha, beta=gaba.beta3, delta=gaba.gamma2, ring=ring,
                       ligand=gaba.outside, closed=closed, opened=opened,
                       ci=gaba.chloride_in, co=gaba.chloride_out)
parts: tuple[Component, ...] = (
    route, Access(pool=alpha).named("gabra4_assembly_access"),
    coat.Budding(cargo=ring, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gaba4333g_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gaba4333g_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (ring, loaded, outbound, golgi, closed, opened)
}
