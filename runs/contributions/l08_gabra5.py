"""P31644 RHEA:29823. Model the optional alpha5-beta3-gamma2
population with two pairs and one gamma2 as for CPX-2167. PMC373519
reported similar recombinant GABA EC50s (19.4 vs 17.0 µM, alpha5 vs
alpha1 with beta3-gamma2L). Thus match effective midpoint and use the
existing two-ligand gate for both, despite measured Hill slopes near
1.2. Assume well-mixed external GABA and equal-volume zero-voltage
exchange. No inference of synaptic localization or tonic current size.

At fixed beta3 vary alpha5 and compare delivery of alpha1 receptors
and KCC2 recovery. Count one alpha5 and beta3 per pair, two of each
plus one gamma2 after assembly and two GABA in open receptors. Track
closed subunit pulses with no turnover. Each Cl moves between pools.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


alpha5 = cell.stock(cytosol, "er_gabra5", U)
pair = cell.stock(cytosol, "er_gabra5_gabrb3", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba532_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
assembly = g.GabaAssembly(alpha=alpha5, beta=g.beta3, gamma=g.gamma2,
                          pair=pair, assembled=er).named("gaba532_assembly")
gate = Alpha3Channel(shut=closed, opened=opened, ligand=g.outside,
                     inside=g.chloride_in, outside=g.chloride_out).named("gaba532_gate")
parts: tuple[Component, ...] = (
    assembly, gate,
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gaba532_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gaba532_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha5, pair, er, loaded, outbound, golgi, closed, opened)
}
