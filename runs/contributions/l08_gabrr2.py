"""P28476 RHEA:29823. Human retinal rho2 homomers in oocytes
(PMC6577285) show similar GABA affinity and cooperativity to rho1
but smaller whole-cell currents. Transfer the three-of-five opening
rule and site kinetics from rho1. Keep per-pore permeability matched
because total current cannot identify single-channel conductance.

Compare KCC2 demand and GABA available to rho1 at equal ligand pulse
but varied rho2 chain delivery. Count five chains per receptor through
coat and surface states and j ligand units on each state j. No protein
renewal during delivery. Chloride exchange preserves the two-pool sum.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l08_gabrr1 import Homomer, RhoOnePassage, binding_step
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


chain, ring, loaded, outbound, golgi = (
    cell.stock(cytosol, "gabrr2_" + s, U) for s in ("chain", "er", "loaded", "outbound", "golgi")
)
states = tuple(cell.stock(cytosol, f"rho2_bound_{j}", U) for j in range(6))
parts: tuple[Component, ...] = (
    Homomer(subunit=chain, ring=ring).named("rho2_ring"),
    coat.Budding(cargo=ring, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("rho2_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=states[0]).named("rho2_delivery"),
    *(binding_step(j, states, "rho2") for j in range(5)),
    *(Access(pool=states[j]).named(f"rho2_access_{j}") for j in range(1, 5)),
    RhoOnePassage(three=states[3], four=states[4], five=states[5], ci=g.chloride_in, co=g.chloride_out).named("rho2_passage"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, ring, loaded, outbound, golgi, *states)}
