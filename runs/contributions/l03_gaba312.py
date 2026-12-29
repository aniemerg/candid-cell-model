"""CPX-8721 Identifiers and Complex properties (ECO:0005546).
Assume 2 alpha3, 2 beta1 and one shared gamma2. Borrow the two GABA
sites from a different human receptor (alpha1 beta2 gamma2, PDB study
doi:10.1038/s41586-018-0255-3). Compare two free chains of each type
with one available gamma2 unit, varying the competing CPX-2167 cohort.
Reuse its ER pairing, COPII capacity, GABA allocation and KCl restoration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gamma2Access(Component):
    source = "Assume proportional assembly above 2/T total gamma2 availability."
    gamma: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(gamma, capacity=ceiling * gamma, grant=proportional)


class Alpha3Channel(Component):
    source = (
        "CPX-8721 GO:0005254. Keep open occupancy distinct. Borrow CPX-2167 "
        "synthetic gate rates and zero voltage approximation. Ignore desensitization."
    )
    shut: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=binding * shut * ligand * ligand,
                     per_cycle=[spend(1, shut), spend(2, ligand), form(1, opened)])
    reset = cycle(rate=release * opened,
                  per_cycle=[spend(1, opened), form(2, ligand), form(1, shut)])
    enter = flow(source=outside, target=inside, rate=passage * opened * outside, publish_total=True)
    exit = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


alpha3 = cell.stock(cytosol, "er_gabra3", U)
beta1 = cell.stock(cytosol, "er_gabrb1", U)
pair = cell.stock(cytosol, "er_gabra3_gabrb1", U)
assembled, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "cpx8721_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
access = Gamma2Access(gamma=g.gamma2)
assembly = g.GabaAssembly(alpha=alpha3, beta=beta1, gamma=g.gamma2, pair=pair,
                          assembled=assembled).named("cpx8721_assembly")
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=golgi).named("cpx8721_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("cpx8721_delivery")
gate = Alpha3Channel(shut=closed, opened=opened, ligand=g.outside,
                     inside=g.chloride_in, outside=g.chloride_out)
parts: tuple[Component, ...] = (access, assembly, export, delivery, gate)
# Optional folded-chain pulse with no replacement during transit.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (alpha3, beta1, pair, assembled, loaded, outbound, golgi, closed, opened)
}
