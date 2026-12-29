"""GABRP O00591 RHEA:29823. PMID 10462548 supports functional
alpha5-beta3-pi from coexpression. Its lower GABA EC50 relative to
binary alpha5-beta3 does not establish a difference from gamma2.
Borrow the existing alpha5-beta3-gamma2 two-GABA gating law and
equal-volume chloride flux at zero voltage.

Vary pi at limiting gamma2 and compare KCC2 recovery. Count two
shared pairs and one pi per pentamer including transit, plus two
GABA per open channel. No renewal over this assembly pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.contributions.l08_gabra5 import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PiAssembly(Component):
    source = (
        "Assume pi substitutes for gamma2 in 2:2:1 assembly "
        "with equal encounter efficiency and shared coat access."
    )
    pairs: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * pairs * pairs * pi,
                     per_cycle=[spend(2, pairs), spend(1, pi), form(1, assembled)], publish_extent=True)


pi = cell.stock(cytosol, "er_gabrp", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba53pi_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("gaba53_pair_access"),
    PiAssembly(pairs=pair, pi=pi, assembled=er),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gaba53pi_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gaba53pi_delivery"),
    Alpha3Channel(shut=closed, opened=opened, ligand=g.outside, inside=g.chloride_in,
                  outside=g.chloride_out).named("gaba53pi_gate"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pi, er, loaded, outbound, golgi, closed, opened)
}
