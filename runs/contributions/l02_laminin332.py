"""Epithelial laminin-332 connects alpha3A availability to collagen VII.

Use the R-HSA-2396234 description and PMID 16272566 beta3 short-arm
binding study to resolve the title's 322 label as 332. Follow that
contact alone. Collagen IV chain specificity remains unresolved.
PMID 18603785 supports beta3:gamma2 preceding human alpha3 capture
in cell-free assembly. Assume beta3 remains intact after secretion.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l11_copii as coat
from runs.contributions.l01_laminin311 import LamininAssembly, alpha
from runs.contributions.l02_col7a1 import mature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Laminin332Assembly(LamininAssembly):
    source = (
        "PMID 18603785. Assume 1:1:1 alpha3A:beta3:gamma2. Borrow "
        "laminin-311A assembly and delivery rates for matched competition."
    )


class AnchoringContact(Component):
    source = (
        "PMID 16272566. Count one accessible collagen VII contact per "
        "processed dimer during the pulse. Assume l05_laminin211 matrix "
        "retention scale of 10 T and 1/T binding at unit partners. "
        "Permit two unit demands for alpha3A and free secreted laminin."
    )
    alpha: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    chain_access = share(alpha, capacity=limit * alpha, grant=proportional)
    matrix_access = share(ligand, capacity=limit * ligand, grant=proportional)
    bind = cycle(rate=association * ligand * dimer,
                 per_cycle=[move(1, ligand, anchored), spend(1, dimer)])
    detach = cycle(rate=dissociation * anchored,
                   per_cycle=[move(1, anchored, ligand), form(1, dimer)])


beta = cell.stock(cytosol, "er_lamb3", U)
gamma = cell.stock(cytosol, "er_lamc2", U)
pair = cell.stock(cytosol, "er_lamb3_lamc2", U)
trimer, loaded, outbound, golgi, secreted = (
    cell.stock(cytosol, "laminin332_" + stage, U)
    for stage in ("er", "copii", "outbound", "golgi", "secreted")
)
anchored = cell.stock(cytosol, "extracellular_laminin332_collagen_vii", U)
assembly = Laminin332Assembly(beta=beta, gamma=gamma, alpha=alpha, dimer=pair, trimer=trimer)
transport = coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=golgi).named("laminin332_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("laminin332_secretion")
binding = AnchoringContact(alpha=alpha, ligand=secreted, dimer=mature, anchored=anchored)
parts: tuple[Component, ...] = (assembly, transport, delivery, binding)
# At equal alpha3A and procollagen VII input compare 311A secretion and
# free processed dimers with and without beta3 plus gamma2. Anchored
# retains one trimer and one dimer, equivalent to six collagen chains.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (beta, gamma, pair, trimer, loaded, outbound, golgi, secreted, anchored)
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=gamma).named("bl_l02_laminin332_gamma_access"),
)
