"""Alternative beta1 occupancy of the alpha1 and gamma2 cohorts.

CPX-8636 Identifiers (ECO:0005546, paralogy), 2 alpha1 + 2 beta1 +
1 gamma2. Borrow the CPX-2167 assembly order, COPII export, symmetric
chloride passage and two-GABA gate. No selective affinity inferred.
See doi:10.1152/physrev.00025.2021 for the role of K-Cl transport.

At equal GABA and alpha1/gamma2, vary beta1 with fixed beta3 and follow
both open pools, l05_gabaa.restore flux and Na/K pump demand. Add pairs
and twice all beta1 pentamers to alpha1 accounting, all pentamers to
gamma2 accounting, loaded to coat occupancy and two ligands per open
channel. Closed folded protein cohorts as in l05_gabaa.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l05_gabaa as base, l11_copii as coat
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_taut import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SubunitAccess(Component):
    source = "Allocate shared folded subunits proportionally above a synthetic 2/T ceiling."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(pool, capacity=ceiling * pool, grant=proportional)


class SharedLigandGate(Component):
    source = "CPX-8636 Description. Borrow base gate rates and its single bath ligand allocation."
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    activate = cycle(
        rate=base.gate.binding * closed * ligand * ligand,
        per_cycle=[spend(1, closed), spend(2, ligand), form(1, opened)],
    )
    reset = cycle(
        rate=base.gate.release * opened,
        per_cycle=[spend(1, opened), form(2, ligand), form(1, closed)],
    )
    enter = flow(source=co, target=ci, rate=base.gate.passage * opened * co, publish_total=True)
    leave = flow(source=ci, target=co, rate=base.gate.passage * opened * ci, publish_total=True)


beta1 = cell.stock(cytosol, "er_gabrb1", U)
pair = cell.stock(cytosol, "er_gabra1_gabrb1", U)
assembled, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "cpx8636_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
assembly = base.GabaAssembly(alpha=base.alpha1, beta=beta1, gamma=base.gamma2,
                             pair=pair, assembled=assembled).named("cpx8636_assembly")
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("cpx8636_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("cpx8636_delivery")
gate = SharedLigandGate(closed=closed, opened=opened, ligand=outside,
                        ci=chloride_in, co=chloride_out).named("cpx8636_gate")
parts: tuple[Component, ...] = (
    assembly, export, delivery, gate,
    SubunitAccess(pool=base.alpha1).named("gabra1_access"),
    SubunitAccess(pool=base.gamma2).named("gabrg2_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (beta1, pair, assembled, loaded, outbound, golgi, closed, opened)
}
