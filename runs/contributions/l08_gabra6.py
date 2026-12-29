"""GABRA6 Q16445. PMC2857729 Table 1 recombinant receptor
currents, alpha6-beta3-gamma2 EC50 0.8 µM versus alpha1 2.2 µM,
Hill slopes 0.9 and 1.9. Transfer the ratio to the shared alpha1
1 U midpoint. Approximate alpha6 opening as first encounter limited
with two ligands retained per open pentamer, ignoring intermediates.

Compare KCC2 demand after low GABA pulses at equal alpha1 versus
alpha6 supply. Borrow CPX-2167 2:2:1 assembly and coat transit.
Each pair includes one beta3 and one alpha6, each completed ring
includes two pairs and one gamma2. Ignore renewal during delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, parameter, spend, form
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaSixChannel(Alpha3Channel):
    source = (
        "Assume unit Hill slope and borrow the 1/T reset and "
        "zero-voltage symmetric chloride flow of CPX-8721. "
        "Remaining bath GABA can limit two-ligand capture."
    )
    sensitivity = parameter((2.2 / 0.8) / (U * T), nonnegative=True)
    activate = cycle(
        rate=sensitivity * Alpha3Channel.shut * Alpha3Channel.ligand,
        per_cycle=[spend(1, Alpha3Channel.shut), spend(2, Alpha3Channel.ligand),
                   form(1, Alpha3Channel.opened)],
    )


alpha6 = cell.stock(cytosol, "er_gabra6", U)
pair = cell.stock(cytosol, "er_gabra6_gabrb3", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba632_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
assembly = g.GabaAssembly(alpha=alpha6, beta=g.beta3, gamma=g.gamma2,
                          pair=pair, assembled=er).named("gaba632_assembly")
gate = AlphaSixChannel(shut=closed, opened=opened, ligand=g.outside,
                       inside=g.chloride_in, outside=g.chloride_out)
parts: tuple[Component, ...] = (
    assembly, gate,
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gaba632_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gaba632_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha6, pair, er, loaded, outbound, golgi, closed, opened)
}
