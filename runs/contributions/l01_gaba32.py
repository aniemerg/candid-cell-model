"""Optional alpha-free GABA-A assembly competing with CPX-2167 and CPX-8721.

CPX-8731 roster and PMID 35355020 Fig 1e, PDB 7QNB: three beta3 and two
nonadjacent gamma2 subunits. CPX-8731 Complex properties proposes two
beta3+/gamma2- sites. Treat two-ligand gating as a sensitivity hypothesis,
without assuming measured affinity. Borrow the l03_gaba312 two-ligand
gate only for its synthetic kinetics, symmetric chloride flux and 0 V
approximation. Use existing KCC2 and Na/K pump for ionic recovery.

At fixed beta3 and gamma2 vary alpha1. Count each of the six states below
as 3 beta3 plus 2 gamma2, and include two bath ligands per open receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BinaryAssembly(Component):
    source = (
        "CPX-8731. Pool intermediate assembly and quality control. "
        "Assume stable assembly with rate proportional to available "
        "sets of each subunit, giving 1 U/T at 3 U beta3 and 2 U gamma2. "
        "Borrow the gamma2 allocation scale for beta3."
    )
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(beta, capacity=ceiling * beta, grant=proportional)
    assemble = cycle(
        rate=pairing * beta * gamma / 6,
        per_cycle=[spend(3, beta), spend(2, gamma), form(1, assembled)],
        publish_extent=True,
    )


assembled, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "cpx8731_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
assembly = BinaryAssembly(beta=g.beta3, gamma=g.gamma2, assembled=assembled)
export = coat.Budding(
    cargo=assembled, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("cpx8731_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("cpx8731_delivery")
gate = Alpha3Channel(
    shut=closed, opened=opened, ligand=g.outside, inside=g.chloride_in, outside=g.chloride_out,
).named("cpx8731_gate")
parts: tuple[Component, ...] = (assembly, export, delivery, gate)
start: dict[Stock, Quantity] = {s: 0 * U for s in (assembled, loaded, outbound, golgi, closed, opened)}
