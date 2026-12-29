"""GABRG1 Q8N1C3. PMID 24425869 recombinant alpha2-beta2-gamma1
patches support slower deactivation than alpha1-containing receptors.
Transfer the approximate tenfold alpha-subunit effect to closing and
fourfold affinity difference to apparent midpoint. Omit spatial
clustering and synaptic delays.

At fixed alpha2 and beta2 vary gamma1 and follow GABA available to
TauT during recovery. Compare delivery of alpha2-beta3-gamma2 and
alpha1-beta2-gamma2. Count each pair once and every complete channel
as two pairs plus gamma1. Each open state retains two GABA. Pulse
assembly without renewal as for the parent populations.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.contributions.l08_gabra2 import alpha2
from runs.contributions.l08_gabrb2 import beta2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaOne(Alpha3Channel):
    source = (
        "Assume two-ligand opening. At release 0.1/T choose association "
        "1.6/(U² T) so sqrt(off/on) = 0.25 U before allocation. Borrow "
        "CPX-8721 chloride passage at zero voltage."
    )
    on_rate = parameter(1.6 / (U * U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    activate = cycle(
        rate=on_rate * Alpha3Channel.shut * Alpha3Channel.ligand * Alpha3Channel.ligand,
        per_cycle=[spend(1, Alpha3Channel.shut), spend(2, Alpha3Channel.ligand),
                   form(1, Alpha3Channel.opened)],
    )
    reset = cycle(
        rate=off_rate * Alpha3Channel.opened,
        per_cycle=[spend(1, Alpha3Channel.opened), form(2, Alpha3Channel.ligand),
                   form(1, Alpha3Channel.shut)],
    )


gamma1 = cell.stock(cytosol, "er_gabrg1", U)
pair = cell.stock(cytosol, "er_gabra2_gabrb2", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba221_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
parts: tuple[Component, ...] = (
    Access(pool=alpha2).named("gabra2_pair_access"),
    Access(pool=beta2).named("gabrb2_pair_access"),
    g.GabaAssembly(alpha=alpha2, beta=beta2, gamma=gamma1,
                   pair=pair, assembled=er).named("gaba221_assembly"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gaba221_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gaba221_delivery"),
    GammaOne(shut=closed, opened=opened, ligand=g.outside,
             inside=g.chloride_in, outside=g.chloride_out),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (gamma1, pair, er, loaded, outbound, golgi, closed, opened)
}
