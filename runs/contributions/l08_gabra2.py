"""P47869 RHEA:29823 and CPX-2174. Choose alpha2-beta3-gamma2
with 2:2:1 stoichiometry by analogy to CPX-2167. Borrow its pairing,
trafficking and two-ligand gating assumptions including equal-volume
chloride exchange at zero applied voltage. Track an optional folded
chain pulse without replacement or retirement.

At equal beta3 supply vary alpha2 and compare CPX-2167 and delta
receptor delivery. Each new pair holds one alpha2 and one beta3.
Count two pairs and one gamma2 per downstream particle and two GABA
per open receptor. KCC2 responds to the combined chloride transfer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


alpha2 = cell.stock(cytosol, "er_gabra2", U)
pair = cell.stock(cytosol, "er_gabra2_gabrb3", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "cpx2174_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
assembly = g.GabaAssembly(alpha=alpha2, beta=g.beta3, gamma=g.gamma2,
                          pair=pair, assembled=er).named("cpx2174_assembly")
gate = Alpha3Channel(shut=closed, opened=opened, ligand=g.outside,
                     inside=g.chloride_in, outside=g.chloride_out).named("cpx2174_gate")
parts: tuple[Component, ...] = (
    assembly, gate,
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("cpx2174_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("cpx2174_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha2, pair, er, loaded, outbound, golgi, closed, opened)
}
